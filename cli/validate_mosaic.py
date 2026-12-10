#!/usr/bin/env python
"""Phase D — Multi-Inventory Mosaic Validator & Domain Mass Budget Auditor.

Enforces programmatic physical, taxonomic, spatial, temporal, and chemical speciation
consistency before HERMESv3_GR dispatches an emission generation run:
  Check 1 (Taxonomic orthogonality): Parent aggregate `pro_fff` must NEVER emit CH4
      when child subsectors (`pro_coal`, `pro_gas`, `pro_oil`) are active; no
      duplicate active `(ei, sector)` rows.
  Check 2 (Cross-inventory deduplication & mode speciation):
      - `CAMS-GLOB-SHIP*` active => `EDGAR*` `tnr_ship` disabled.
      - `FIOLETOV_SO2_v2` (or `OMI-HTAPv2`) active => active `EDGARv81_AP` rows do not
        emit SO2 (excluded from `pollutants` or zeroed in `E3834..E3856`).
      - Unspeciated PM2.5 `(pm25-oc)->(E_ECJ+E_ECI)` must NOT coexist with separate
        `bc->E_ECJ/E_ECI` on the same EDGAR profile (prevents 2x elemental carbon).
      - Operational mode strictly rejects legacy AQABA 2017 calibration multipliers
        (`30*bc` in `E199`, `15*nh3` in `E833`); legacy AQABA mode requires them.
  Check 3 (Spatial complementarity, `--deep`): When `FIOLETOV_SO2_v2` is active,
      `edgar_bg_{power,ind_oil,surface}` NetCDF fluxes must equal 0.0 inside every
      30/50/90 km satellite plume fitting radius from `Catalogue_SO2_2025.xls`.
  Check 4 (Temporal alignment): Active `monthly` rows must NOT stack static `M0xx`
      `p_month` curves, and target NetCDF inputs (`<poll>_<ref_year><MM>.nc`) must
      exist on disk with plausible seasonal modulation under `--deep`.
  Check 5 (Vertical mass conservation): Vertical profile weights in `Vertical_profile.csv`
      must be non-negative and sum to `1.0 +- 1e-3`, and elevated point/power sectors
      should not collapse silently to surface-only under elevated configs.
  Check 6 (Domain mass budget audit, `--deep`): Integrates active NetCDFs over `--bbox`
      using exact `cell_area` (`kt/yr` and target-month `kt/mo`) to JSON + Markdown.
"""

from __future__ import annotations

import argparse
from calendar import monthrange
import configparser
import csv
from dataclasses import dataclass, field
from datetime import datetime
import json
import os
from pathlib import Path
import re
import sys

import netCDF4 as nc
import numpy as np

_REPO_ROOT = Path(__file__).resolve().parents[1]
_PREPROC_DIR = _REPO_ROOT / "preproc"
if str(_PREPROC_DIR) not in sys.path:
    sys.path.insert(0, str(_PREPROC_DIR))


@dataclass
class CheckResult:
    name: str
    passed: bool
    warnings: list[str] = field(default_factory=list)
    errors: list[str] = field(default_factory=list)
    details: dict[str, object] = field(default_factory=dict)


@dataclass
class MosaicReport:
    mode: str
    cross_table: str
    passed: bool
    checks: list[CheckResult]
    budget_rows: list[dict[str, object]] = field(default_factory=list)

    def to_dict(self) -> dict[str, object]:
        return {
            "mode": self.mode,
            "cross_table": self.cross_table,
            "passed": self.passed,
            "checks": [
                {
                    "name": c.name,
                    "passed": c.passed,
                    "warnings": c.warnings,
                    "errors": c.errors,
                    "details": c.details,
                }
                for c in self.checks
            ],
            "budget_rows": self.budget_rows,
        }


def _read_hermes_conf_loose(conf_path: Path) -> configparser.ConfigParser:
    cp = configparser.ConfigParser(inline_comment_prefixes=("#", ";"), interpolation=None)
    lines = [line.lstrip() for line in conf_path.read_text(encoding="utf-8").splitlines()]
    cp.read_string("\n".join(lines))
    return cp


def _read_cross_table(csv_path: Path) -> list[dict[str, str]]:
    with open(csv_path, "r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter=";")
        return [{k: (v or "").strip() for k, v in row.items() if k is not None} for row in reader if row.get("ei")]


def _read_speciation_table(spec_path: Path) -> dict[str, dict[str, str]]:
    out: dict[str, dict[str, str]] = {}
    with open(spec_path, "r", encoding="utf-8", newline="") as f:
        rows = list(csv.reader(f, delimiter=";"))
    if not rows:
        return out
    hdr = [h.strip() for h in rows[0]]
    id_col = 0
    for row in rows[1:]:
        if not row or not row[id_col].strip():
            continue
        pid = row[id_col].strip()
        if pid.startswith("#"):
            continue
        out[pid] = {hdr[i]: (row[i].strip() if i < len(row) else "") for i in range(1, len(hdr))}
    return out


def _read_vertical_profiles(vert_path: Path) -> dict[str, list[float]]:
    out: dict[str, list[float]] = {}
    with open(vert_path, "r", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f, delimiter=";"):
            vid = (row.get("ID") or "").strip()
            if not vid or vid.startswith("#"):
                continue
            weights_raw = (row.get("weights") or "").strip()
            out[vid] = [float(x) for x in weights_raw.split(",") if x.strip()]
    return out


def _resolve_mode(requested_mode: str, cross_table: Path, spec_path: Path | None) -> str:
    if requested_mode in ("operational", "legacy_aqaba_2017"):
        return requested_mode
    hint = f"{cross_table.name} {spec_path.name if spec_path else ''}".upper()
    if "AQABA" in hint:
        return "legacy_aqaba_2017"
    return "operational"


def _resolve_input_nc(
    row: dict[str, str], data_path: Path, target_dt: datetime
) -> list[tuple[str, Path]]:
    ei = row["ei"]
    sec = row["sector"]
    ref_year = row["ref_year"]
    freq = row["frequency"].lower()
    src_type = row["source_type"].lower()
    raw_path = Path(row["path"].replace("<data_path>", str(data_path)))
    pols = [p.strip() for p in row["pollutants"].split(",") if p.strip()]

    out: list[tuple[str, Path]] = []
    if ei.startswith("GFAS") and src_type == "point":
        out.append(("multivar", raw_path / "multivar" / f"ga_{target_dt.strftime('%Y%m%d')}.nc"))
        return out

    for pol in pols:
        sub = f"{pol}_{sec}" if sec else pol
        ext = ".csv" if src_type == "point" else ".nc"
        if freq == "yearly":
            fname = f"{pol}_{ref_year}{ext}"
        elif freq == "monthly":
            fname = f"{pol}_{ref_year}{target_dt.strftime('%m')}{ext}"
        elif freq == "daily":
            fname = f"{pol}_{ref_year}{target_dt.strftime('%m%d')}{ext}"
        else:
            fname = f"{pol}_{ref_year}{ext}"
        out.append((pol, raw_path / sub / fname))
    return out


def _check_taxonomic_orthogonality(rows: list[dict[str, str]]) -> CheckResult:
    res = CheckResult("1_taxonomic_orthogonality", passed=True)
    active_rows = [r for r in rows if r.get("active") == "1"]
    seen: set[tuple[str, str]] = set()
    active_by_key: dict[tuple[str, str], dict[str, str]] = {}

    for r in active_rows:
        key = (r["ei"], r["sector"])
        if key in seen:
            res.errors.append(f"Duplicate active row for (ei={r['ei']}, sector={r['sector']})")
        seen.add(key)
        active_by_key[key] = r

    ghg_children = [s for s in ("pro_coal", "pro_gas", "pro_oil") if ("EDGAR_2024_GHG", s) in active_by_key]
    pro_fff = active_by_key.get(("EDGAR_2024_GHG", "pro_fff"))
    if ghg_children and pro_fff is not None:
        pols = {p.strip().lower() for p in pro_fff["pollutants"].split(",") if p.strip()}
        if "ch4" in pols:
            res.errors.append(
                f"EDGAR_2024_GHG;pro_fff includes 'ch4' while child sectors {ghg_children} are active "
                "(causes 2x CH4 double-counting on fuel exploitation)."
            )

    res.details = {"active_rows": len(active_rows), "active_ghg_pro_children": ghg_children}
    res.passed = len(res.errors) == 0
    return res


def _check_dedup_and_speciation(
    rows: list[dict[str, str]], spec_table: dict[str, dict[str, str]], mode: str
) -> CheckResult:
    res = CheckResult("2_cross_inventory_dedup_and_speciation", passed=True)
    active_rows = [r for r in rows if r.get("active") == "1"]

    has_cams_ship = any(r["ei"].startswith("CAMS-GLOB-SHIP") for r in active_rows)
    if has_cams_ship:
        for r in active_rows:
            if r["ei"].startswith("EDGAR") and r["sector"] == "tnr_ship":
                res.errors.append(
                    f"Shipping double-count: {r['ei']};tnr_ship is active alongside CAMS-GLOB-SHIP"
                )

    has_fioletov = any(r["ei"].startswith("FIOLETOV_SO2") for r in active_rows)
    if has_fioletov:
        for r in active_rows:
            if r["ei"].startswith("EDGAR") and "_AP" in r["ei"]:
                pols = {p.strip().lower() for p in r["pollutants"].split(",") if p.strip()}
                if "so2" in pols:
                    sp = spec_table.get(r["p_speciation"], {})
                    so2_expr = sp.get("E_SO2", "") or sp.get("SO2", "") or sp.get("emi_so2", "")
                    if "so2" in so2_expr.lower():
                        res.errors.append(
                            f"SO2 double-count: {r['ei']};{r['sector']} emits so2 via {r['p_speciation']} "
                            "while FIOLETOV_SO2_v2 is active"
                        )

    # Check EC/BC double-counting and AQABA vs Operational mode rules
    if spec_table:
        for eid, mapping in spec_table.items():
            ec_exprs = " ".join(mapping.get(k, "") for k in ("E_ECJ", "E_ECI", "BC", "emi_bc")).lower()
            has_pm_residual = "pm25" in ec_exprs and "oc" in ec_exprs
            has_bc_term = bool(re.search(r"\bbc\b", ec_exprs))
            if has_pm_residual and has_bc_term:
                res.errors.append(
                    f"Speciation {eid} mixes unspeciated (pm25-oc) residual AND explicit bc in E_ECJ/E_ECI: {ec_exprs}"
                )

        # Caseiro/VIIRS E199 & EDGAR ags E833 multiplier check
        if "E199" in spec_table:
            e199 = spec_table["E199"]
            bc_terms = " ".join(e199.get(k, "") for k in ("E_ECJ", "E_ECI", "BC", "emi_bc")).replace(" ", "")
            has_30x = "30*bc" in bc_terms.lower()
            if mode == "operational" and has_30x:
                res.errors.append(f"Operational mode forbids 30*bc legacy AQABA scaling in E199 ({bc_terms})")
            elif mode == "legacy_aqaba_2017" and not has_30x:
                res.errors.append(f"Legacy AQABA 2017 mode requires 30*bc in E199 ({bc_terms})")

        if "E833" in spec_table:
            e833 = spec_table["E833"]
            nh3_expr = (e833.get("E_NH3", "") or e833.get("NH3", "") or e833.get("emi_nh3", "")).replace(" ", "").lower()
            if nh3_expr:
                has_15x = "15*nh3" in nh3_expr
                if mode == "operational" and has_15x:
                    res.errors.append(f"Operational mode forbids 15*nh3 legacy AQABA scaling in E833 ({nh3_expr})")
                elif mode == "legacy_aqaba_2017" and not has_15x:
                    res.errors.append(f"Legacy AQABA 2017 mode requires 15*nh3 in E833 ({nh3_expr})")

    res.details = {"mode": mode, "cams_ship_active": has_cams_ship, "fioletov_active": has_fioletov}

    # Flaring mutual exclusion: legacy Caseiro SLSTR vs updated VIIRS Nightfire
    flaring_active = [r["ei"] for r in active_rows if r["ei"] in ("caseiro", "viirs_flaring")]
    if len(set(flaring_active)) > 1:
        res.errors.append(
            f"Flaring double-count: simultaneous active flaring inventories {sorted(set(flaring_active))}"
        )

    # Shipping version mutual exclusion (e.g., CAMS-GLOB-SHIP_v32 vs CAMS-GLOB-SHIP_v33; allow *_voc companion row)
    ship_eis = sorted({re.sub(r"_voc$", "", r["ei"]) for r in active_rows if r["ei"].startswith("CAMS-GLOB-SHIP")})
    if len(ship_eis) > 1:
        res.errors.append(f"Shipping version double-count: simultaneous active {ship_eis}")

    # Ammonia catalog exclusion & EDGAR NH3 overlap prevention (legacy iasi vs IASI_NH3_v4)
    has_legacy_iasi = any(r["ei"] == "iasi" for r in active_rows)
    has_iasi_v4 = any(r["ei"] == "IASI_NH3_v4" for r in active_rows)
    if has_legacy_iasi and has_iasi_v4:
        res.errors.append("NH3 point-source double-count: both legacy 'iasi' and 'IASI_NH3_v4' are active")
    if has_iasi_v4:
        for r in active_rows:
            if r["ei"].startswith("EDGAR") and "_AP" in r["ei"] and r["sector"] in ("ags", "mnm", "che", "ind"):
                pols = {p.strip().lower() for p in r["pollutants"].split(",") if p.strip()}
                sp = spec_table.get(r["p_speciation"], {})
                nh3_expr = (sp.get("E_NH3", "") or sp.get("emi_nh3", "")).replace(" ", "").lower()
                if "nh3" in pols or (nh3_expr and nh3_expr != "0"):
                    res.errors.append(
                        f"NH3 double-count: {r['ei']};{r['sector']} still emits nh3 (pols/spec={r['p_speciation']}) "
                        "while IASI_NH3_v4 (point + masked EDGAR background) is active"
                    )

    res.details.update({
        "flaring_active": sorted(set(flaring_active)),
        "ship_active": ship_eis,
        "iasi_v4_active": has_iasi_v4,
    })
    res.passed = len(res.errors) == 0
    return res


def _check_temporal_alignment(
    rows: list[dict[str, str]],
    data_path: Path,
    target_dates: list[datetime],
    deep: bool,
) -> CheckResult:
    res = CheckResult("4_temporal_alignment_and_inputs", passed=True)
    active_rows = [r for r in rows if r.get("active") == "1"]
    checked_files = 0
    seasonal_outliers: list[str] = []

    for r in active_rows:
        freq = r["frequency"].lower()
        if freq == "monthly" and r["p_month"]:
            res.errors.append(
                f"{r['ei']};{r['sector']} uses frequency='monthly' WITH non-empty p_month={r['p_month']!r} "
                "(double-applies monthly modulation)."
            )
        for dt in target_dates:
            for pol, fp in _resolve_input_nc(r, data_path, dt):
                if not fp.is_file():
                    res.errors.append(f"Missing {freq} input for {dt.strftime('%Y-%m-%d')}: {fp}")
                    continue
                checked_files += 1
                if deep and freq == "monthly" and dt == target_dates[0] and pol in ("ch4", "co2", "nox_no2", "so2", "co", "nh3"):
                    # Representative seasonal ratio sanity (Jan, Apr, Jul, Oct + target month, strided 4x4)
                    sample_months = sorted({1, 4, 7, 10, dt.month})
                    samp_vals = {}
                    for mm in sample_months:
                        mfp = fp.with_name(f"{pol}_{r['ref_year']}{mm:02d}.nc")
                        if mfp.is_file():
                            with nc.Dataset(mfp, "r") as ds:
                                # Read contiguous slice first (HDF5 strided hyperslabs are slow on compressed NetCDF4)
                                samp_vals[mm] = float(np.nanmean(np.asarray(ds.variables[pol][0])))
                    if len(samp_vals) == len(sample_months) and dt.month in samp_vals:
                        ann_mean = float(np.mean(list(samp_vals.values())))
                        cur_mean = samp_vals[dt.month]
                        if ann_mean > 0.0:
                            ratio = cur_mean / ann_mean
                            if ratio < 0.05 or ratio > 5.0:
                                seasonal_outliers.append(f"{r['ei']};{r['sector']};{pol}={ratio:.2f}x")

    if seasonal_outliers:
        res.warnings.append(f"Extreme monthly seasonal ratios detected: {', '.join(seasonal_outliers[:10])}")
    res.details = {"checked_input_files": checked_files, "seasonal_outliers": seasonal_outliers}
    res.passed = len(res.errors) == 0
    return res


def _check_vertical_profiles(rows: list[dict[str, str]], vert_profiles: dict[str, list[float]]) -> CheckResult:
    res = CheckResult("5_vertical_mass_conservation", passed=True)
    for vid, weights in vert_profiles.items():
        if not weights:
            res.errors.append(f"Vertical profile {vid} has empty weights")
            continue
        w_arr = np.asarray(weights, dtype=np.float64)
        if np.any(w_arr < 0.0):
            res.errors.append(f"Vertical profile {vid} has negative weight(s)")
        s = float(w_arr.sum())
        if abs(s - 1.0) > 1e-3:
            res.errors.append(f"Vertical profile {vid} weights sum to {s:.6f} != 1.0")

    active_rows = [r for r in rows if r.get("active") == "1"]
    elevated_used = [r["p_vertical"] for r in active_rows if r.get("p_vertical")]
    for r in active_rows:
        pv = r.get("p_vertical", "")
        if pv.startswith("V") and vert_profiles and pv not in vert_profiles:
            res.errors.append(f"Row {r['ei']};{r['sector']} references missing vertical profile {pv}")

    # Warn only on 3D elevated configs if Fioletov power/oil_gas/smelter left p_vertical blank
    if any(v.startswith("V") for v in elevated_used):
        for r in active_rows:
            if r["ei"] == "FIOLETOV_SO2_v2" and r["sector"] in ("power", "oil_gas", "smelter") and not r["p_vertical"]:
                res.warnings.append(f"Elevated config has blank p_vertical for {r['ei']};{r['sector']}")

    res.details = {"profiles_checked": len(vert_profiles), "active_vertical_assignments": len(elevated_used)}
    res.passed = len(res.errors) == 0
    return res


def _spherical_cell_area_1d(lats_all: np.ndarray, lons_all: np.ndarray, j0: int, j1: int, i0: int, i1: int) -> np.ndarray:
    """Compute spherical lat-lon rectangle areas [m^2] from 1D grid vectors without reading giant 2D arrays."""
    dlat = abs(float(np.median(np.diff(lats_all))))
    dlon = abs(float(np.median(np.diff(lons_all))))
    r_earth = 6371000.0
    sub_lat = lats_all[j0:j1]
    lat_s = np.deg2rad(np.clip(sub_lat - 0.5 * dlat, -90.0, 90.0))
    lat_n = np.deg2rad(np.clip(sub_lat + 0.5 * dlat, -90.0, 90.0))
    area_row = (r_earth ** 2) * np.deg2rad(dlon) * np.abs(np.sin(lat_n) - np.sin(lat_s))
    return np.broadcast_to(area_row[:, None], (j1 - j0, i1 - i0)).copy()


def _check_spatial_and_budget_deep(
    rows: list[dict[str, str]],
    data_path: Path,
    target_dt: datetime,
    bbox: tuple[float, float, float, float],
    catalogue_xls: Path,
) -> tuple[CheckResult, list[dict[str, object]]]:
    res = CheckResult("3_spatial_complementarity_fioletov", passed=True)
    budget_rows: list[dict[str, object]] = []
    south, north, west, east = bbox
    active_rows = [r for r in rows if r.get("active") == "1"]

    # Build Fioletov fitting mask & IASI NH3 v4 25 km mask metadata if needed
    fit_mask: np.ndarray | None = None
    fioletov_bg_active = any(r["ei"] == "FIOLETOV_SO2_v2" and r["sector"].startswith("edgar_bg_") for r in active_rows)
    if fioletov_bg_active and catalogue_xls.is_file():
        import pandas as pd
        from fioletov_so2_v2_preproc import FIOLETOV_TYPE_TO_SECTOR, build_fitting_mask

        df_all = pd.read_excel(catalogue_xls, sheet_name="Catalogue")
        ycols = [c for c in df_all.columns if isinstance(c, str) and c.startswith("y") and c[1:].isdigit()]
        anthro_df = df_all[df_all["TYPE"].isin(FIOLETOV_TYPE_TO_SECTOR)].copy().reset_index(drop=True)
    else:
        anthro_df = None
        ycols = []

    iasi_mask_meta: dict | None = None
    iasi_bg_rows = [r for r in active_rows if r["ei"] == "IASI_NH3_v4" and r["sector"].startswith("edgar_bg_")]
    if iasi_bg_rows:
        import json
        ref_yr = iasi_bg_rows[0]["ref_year"]
        meta_path = Path(iasi_bg_rows[0]["path"].replace("<data_path>", str(data_path))).parent / f"iasi_mask_metadata_{ref_yr}.json"
        if meta_path.is_file():
            iasi_mask_meta = json.loads(meta_path.read_text(encoding="utf-8"))

    sec_yr = 365.0 * 86400.0
    m_days = monthrange(target_dt.year, target_dt.month)[1]
    sec_mo = float(m_days) * 86400.0

    leak_max = 0.0
    leaked_sectors: list[str] = []
    iasi_leak_max = 0.0
    iasi_leaked_sectors: list[str] = []
    cached_grid: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray] | None = None
    cached_iasi_masks: dict[str, np.ndarray] = {}

    for r in active_rows:
        for pol, fp in _resolve_input_nc(r, data_path, target_dt):
            if not fp.is_file() or pol == "multivar":
                continue
            if fp.suffix == ".csv":
                import pandas as pd
                pt_df = pd.read_csv(fp)
                if not pt_df.empty and {"Lat", "Lon", "Emis"}.issubset(pt_df.columns):
                    m_box = (
                        (pt_df["Lat"] >= south) & (pt_df["Lat"] <= north)
                        & (pt_df["Lon"] >= west) & (pt_df["Lon"] <= east)
                    )
                    flux_pt = float(pd.to_numeric(pt_df.loc[m_box, "Emis"], errors="coerce").fillna(0.0).sum())
                    budget_rows.append(
                        {
                            "ei": r["ei"],
                            "sector": r["sector"] or "-",
                            "frequency": r["frequency"],
                            "pollutant": pol,
                            "kt_month": round(flux_pt * sec_mo / 1.0e6, 4),
                            "kt_yr_eq": round(flux_pt * sec_yr / 1.0e6, 3),
                        }
                    )
                continue
            if fp.suffix != ".nc":
                continue
            need_full = (
                r["ei"] == "FIOLETOV_SO2_v2"
                and r["sector"].startswith("edgar_bg_")
                and anthro_df is not None
            )
            need_iasi_mask = (
                r["ei"] == "IASI_NH3_v4"
                and r["sector"] in ("edgar_bg_ind", "edgar_bg_agri")
                and iasi_mask_meta is not None
            )
            with nc.Dataset(fp, "r") as ds:
                if pol not in ds.variables or "lat" not in ds.variables or "lon" not in ds.variables:
                    continue
                lats = np.asarray(ds.variables["lat"][:], dtype=np.float64)
                lons = np.asarray(ds.variables["lon"][:], dtype=np.float64)
                if lats.ndim == 1 and lons.ndim == 1:
                    lat_idx = np.where((lats >= south) & (lats <= north))[0]
                    lon_idx = np.where((lons >= west) & (lons <= east))[0]
                    if len(lat_idx) == 0 or len(lon_idx) == 0:
                        continue
                    j0, j1 = int(lat_idx[0]), int(lat_idx[-1]) + 1
                    i0, i1 = int(lon_idx[0]), int(lon_idx[-1]) + 1
                    area_sub = _spherical_cell_area_1d(lats, lons, j0, j1, i0, i1)
                elif "cell_area" in ds.variables:
                    box2d = ((lats >= south) & (lats <= north)) & ((lons >= west) & (lons <= east))
                    jj, ii = np.where(box2d)
                    if len(jj) == 0:
                        continue
                    j0, j1 = int(jj.min()), int(jj.max()) + 1
                    i0, i1 = int(ii.min()), int(ii.max()) + 1
                    area_sub = np.asarray(ds.variables["cell_area"][j0:j1, i0:i1], dtype=np.float64)
                else:
                    continue

                if need_full:
                    arr_full = np.nan_to_num(np.asarray(ds.variables[pol][0], dtype=np.float64), nan=0.0)
                    if cached_grid is None or cached_grid[0].shape != lats.shape:
                        fit_mask, _ = build_fitting_mask(lats, lons, anthro_df, ycols)
                        cached_grid = (lats, lons, area_sub, fit_mask)
                    overlap = arr_full[fit_mask]
                    max_leak = float(np.max(np.abs(overlap))) if overlap.size else 0.0
                    leak_max = max(leak_max, max_leak)
                    if max_leak > 1e-18:
                        leaked_sectors.append(f"{r['sector']}:{max_leak:.2e}")
                    arr_sub = arr_full[j0:j1, i0:i1]
                elif need_iasi_mask:
                    from iasi_nh3_v4_preproc import haversine_mask_2d
                    arr_full = np.nan_to_num(np.asarray(ds.variables[pol][0], dtype=np.float64), nan=0.0)
                    group_key = "industrial" if r["sector"] == "edgar_bg_ind" else "agriculture"
                    if group_key not in cached_iasi_masks:
                        pts = iasi_mask_meta.get(group_key, [])
                        cached_iasi_masks[group_key] = haversine_mask_2d(
                            lats,
                            lons,
                            np.array([p["lat"] for p in pts], dtype=np.float64),
                            np.array([p["lon"] for p in pts], dtype=np.float64),
                            radius_km=float(iasi_mask_meta.get("mask_radius_km", 25.0)),
                        )
                    overlap_i = arr_full[cached_iasi_masks[group_key]]
                    max_leak_i = float(np.max(np.abs(overlap_i))) if overlap_i.size else 0.0
                    iasi_leak_max = max(iasi_leak_max, max_leak_i)
                    if max_leak_i > 1e-18:
                        iasi_leaked_sectors.append(f"{r['sector']}:{max_leak_i:.2e}")
                    arr_sub = arr_full[j0:j1, i0:i1]
                else:
                    arr_sub = np.nan_to_num(np.asarray(ds.variables[pol][0, j0:j1, i0:i1], dtype=np.float64), nan=0.0)
                if arr_sub.shape != area_sub.shape:
                    continue
                flux_area = float((arr_sub * area_sub).sum())
                kt_yr_eq = flux_area * sec_yr / 1.0e6
                kt_month = flux_area * sec_mo / 1.0e6
                budget_rows.append(
                    {
                        "ei": r["ei"],
                        "sector": r["sector"] or "-",
                        "frequency": r["frequency"],
                        "pollutant": pol,
                        "kt_month": round(kt_month, 4),
                        "kt_yr_eq": round(kt_yr_eq, 3),
                    }
                )

    if leaked_sectors:
        res.errors.append(
            f"FIOLETOV_SO2_v2 masked EDGAR backgrounds leaked into fitting radii: {leaked_sectors}"
        )
    if iasi_leaked_sectors:
        res.errors.append(
            f"IASI_NH3_v4 masked EDGAR backgrounds leaked into 25 km exclusion disks: {iasi_leaked_sectors}"
        )
    res.details = {
        "fioletov_bg_checked": fioletov_bg_active and anthro_df is not None,
        "max_fit_radius_leak_kg_m2_s": leak_max,
        "iasi_bg_checked": bool(iasi_bg_rows and iasi_mask_meta is not None),
        "max_iasi_fit_radius_leak_kg_m2_s": iasi_leak_max,
        "budget_entries": len(budget_rows),
    }
    res.passed = len(res.errors) == 0
    return res, budget_rows


def validate_mosaic(
    cross_table: Path,
    conf_path: Path | None = None,
    data_path: Path | None = None,
    spec_path: Path | None = None,
    vertical_profile_path: Path | None = None,
    mosaic_mode: str = "auto",
    target_date: str = "2023-06-02",
    deep: bool = False,
    bbox: tuple[float, float, float, float] = (22.75, 34.45, 44.42, 56.85),
    catalogue_xls: Path | None = None,
) -> MosaicReport:
    """Validate an emissions mosaic configuration and return a structured MosaicReport."""
    cp = _read_hermes_conf_loose(conf_path) if conf_path and conf_path.is_file() else None
    resolved_data = data_path
    if resolved_data is None:
        if cp and cp.has_option("DOMAIN", "data_path"):
            resolved_data = Path(cp.get("DOMAIN", "data_path"))
        else:
            resolved_data = Path("/HDD1/Data/emissions/hermes/datasets")

    resolved_spec = spec_path
    if resolved_spec is None:
        raw_spec = None
        if cp:
            for sec_name in ("EMISSION_INVENTORY_PROFILES", "EMISSION_INVENTORY_CONFIGURATION", "SHAPES"):
                if cp.has_option(sec_name, "p_speciation"):
                    raw_spec = cp.get(sec_name, "p_speciation")
                    break
        if raw_spec:
            p_raw = raw_spec.replace("<input_dir>", str(_REPO_ROOT))
            if "<" in p_raw or not Path(p_raw).is_file():
                cand_repo = _REPO_ROOT / "data" / "profiles" / "speciation" / Path(p_raw).name
                p_raw = str(cand_repo if cand_repo.is_file() else (_REPO_ROOT / "models" / "hermesv3_gr" / "data" / "profiles" / "speciation" / Path(p_raw).name))
            resolved_spec = Path(p_raw)
        else:
            resolved_spec = (
                _REPO_ROOT / "data" / "profiles" / "speciation" / "Speciation_profile_radm2_madesorgam_WRF_CHEM_OPER.csv"
            )
    if resolved_spec is not None and not resolved_spec.is_file():
        alt = _REPO_ROOT / "data" / "profiles" / "speciation" / resolved_spec.name
        if alt.is_file():
            resolved_spec = alt

    resolved_vert = vertical_profile_path or (_REPO_ROOT / "data" / "profiles" / "vertical" / "Vertical_profile.csv")
    resolved_cat = catalogue_xls or Path(
        os.environ.get("FIOLETOV_SO2_V2_XLS", "/HDD1/Data/emissions/Fioletov_SO2_v2/Catalogue_SO2_2025.xls")
    )

    mode = _resolve_mode(mosaic_mode, cross_table, resolved_spec)
    rows = _read_cross_table(cross_table)
    spec_table = _read_speciation_table(resolved_spec) if resolved_spec and resolved_spec.is_file() else {}
    vert_table = _read_vertical_profiles(resolved_vert) if resolved_vert.is_file() else {}
    dt = datetime.strptime(target_date, "%Y-%m-%d")

    checks = [
        _check_taxonomic_orthogonality(rows),
        _check_dedup_and_speciation(rows, spec_table, mode),
        _check_temporal_alignment(rows, resolved_data, [dt], deep=deep),
        _check_vertical_profiles(rows, vert_table),
    ]
    budget_rows: list[dict[str, object]] = []
    if deep:
        c_spatial, budget_rows = _check_spatial_and_budget_deep(rows, resolved_data, dt, bbox, resolved_cat)
        checks.insert(2, c_spatial)

    overall_pass = all(c.passed for c in checks)
    return MosaicReport(
        mode=mode,
        cross_table=str(cross_table),
        passed=overall_pass,
        checks=checks,
        budget_rows=budget_rows,
    )


def _format_markdown(report: MosaicReport, bbox: tuple[float, float, float, float], target_date: str) -> str:
    lines = [
        f"# Phase D Multi-Inventory Mosaic Audit ({target_date})",
        "",
        f"- **Cross-table**: `{report.cross_table}`",
        f"- **Mode**: `{report.mode}`",
        f"- **Overall status**: **{'PASS' if report.passed else 'FAIL'}**",
        f"- **Budget bbox (S,N,W,E)**: `{bbox}`",
        "",
        "## Checks",
    ]
    for c in report.checks:
        lines.append(f"- **{'PASS' if c.passed else 'FAIL'}** `{c.name}` — `{c.details}`")
        for w in c.warnings:
            lines.append(f"  - WARNING: {w}")
        for e in c.errors:
            lines.append(f"  - ERROR: {e}")

    if report.budget_rows:
        # Aggregate by pollutant total & top sectors
        by_pol: dict[str, float] = {}
        for row in report.budget_rows:
            p = str(row["pollutant"])
            by_pol[p] = by_pol.get(p, 0.0) + float(row["kt_yr_eq"])
        lines.extend(["", "## Domain Totals by Inventory Pollutant (Annualized Eq. kt/yr)", "", "| Pollutant | kt/yr |", "|---|---:|"])
        for p, v in sorted(by_pol.items()):
            lines.append(f"| {p} | {v:,.2f} |")

        lines.extend(["", "## Top Contributing Inventory Sectors (> 5 kt/yr eq.)", "", "| EI | Sector | Freq | Pollutant | kt/month | kt/yr eq. |", "|---|---|---|---|---:|---:|"])
        top = sorted(report.budget_rows, key=lambda r: float(r["kt_yr_eq"]), reverse=True)
        for row in top:
            if float(row["kt_yr_eq"]) >= 5.0:
                lines.append(
                    f"| {row['ei']} | {row['sector']} | {row['frequency']} | {row['pollutant']} | "
                    f"{row['kt_month']:.2f} | {row['kt_yr_eq']:.1f} |"
                )
    return "\n".join(lines) + "\n"


def main() -> int:
    ap = argparse.ArgumentParser(description="Validate HERMES multi-inventory emissions mosaic consistency")
    ap.add_argument("--cross-table", type=Path, required=True, help="EI_configuration CSV path")
    ap.add_argument("--conf", type=Path, default=None, help="Optional HERMES .conf file")
    ap.add_argument("--data-path", type=Path, default=None, help="Override <data_path>")
    ap.add_argument("--speciation", type=Path, default=None, help="Override speciation profile CSV")
    ap.add_argument("--vertical-profile", type=Path, default=None, help="Override Vertical_profile.csv")
    ap.add_argument(
        "--mosaic-mode",
        choices=["auto", "operational", "legacy_aqaba_2017"],
        default="auto",
        help="Operational forbids AQABA 30*bc/15*nh3 scaling; legacy requires it (default: auto)",
    )
    ap.add_argument("--date", default="2023-06-02", help="Target simulation date YYYY-MM-DD (default: 2023-06-02)")
    ap.add_argument("--deep", action="store_true", help="Run deep NetCDF mask complementarity & domain budget audit")
    ap.add_argument("--bbox", default="22.75,34.45,44.42,56.85", help="south,north,west,east for --deep budget")
    ap.add_argument("--out-json", type=Path, default=None, help="Optional JSON report output path")
    ap.add_argument("--out-md", type=Path, default=None, help="Optional Markdown summary output path")
    args = ap.parse_args()

    bbox_tuple = tuple(float(x) for x in args.bbox.split(","))
    if len(bbox_tuple) != 4:
        ap.error("--bbox must have 4 comma-separated floats: south,north,west,east")

    report = validate_mosaic(
        cross_table=args.cross_table,
        conf_path=args.conf,
        data_path=args.data_path,
        spec_path=args.speciation,
        vertical_profile_path=args.vertical_profile,
        mosaic_mode=args.mosaic_mode,
        target_date=args.date,
        deep=args.deep,
        bbox=bbox_tuple,  # type: ignore[arg-type]
    )

    for c in report.checks:
        tag = "PASS" if c.passed else "FAIL"
        print(f"[MOSAIC {tag}] {c.name}: {c.details}", flush=True)
        for w in c.warnings:
            print(f"  WARN: {w}", flush=True)
        for e in c.errors:
            print(f"  ERR : {e}", flush=True)

    if args.out_json is not None:
        args.out_json.parent.mkdir(parents=True, exist_ok=True)
        args.out_json.write_text(json.dumps(report.to_dict(), indent=2), encoding="utf-8")
    if args.out_md is not None:
        args.out_md.parent.mkdir(parents=True, exist_ok=True)
        args.out_md.write_text(_format_markdown(report, bbox_tuple, args.date), encoding="utf-8")  # type: ignore[arg-type]

    return 0 if report.passed else 1


if __name__ == "__main__":
    sys.exit(main())
