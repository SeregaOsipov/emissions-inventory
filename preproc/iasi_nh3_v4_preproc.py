#!/usr/bin/env python
"""Preprocess ULB/World-Emission IASI NH3 v4 point sources + 25 km radius-masked EDGARv81_AP background.

Scientific rationale & mass-conservation invariants:
1. Point-source sector split (native HERMES `source_type = point` CSVs, `[kg s^-1]`):
   - `industrial` (`emission_category` in FI/CI/SAI/STI/NI/EI/NDI/GI: fertilizer, coking, soda ash, steel,
     explosive, and non-determined industrial complexes): written with fallback `Alt_Injection = 120.0 m AGL`
     and mapped in elevated cross-tables via `p_vertical = V002` (industrial plume profile).
   - `agriculture` (`emission_category` in A/U/ND: intensive livestock/poultry/dairy/agricultural clusters):
     written with `Alt_Injection = 0.0 m AGL` and surface allocation.
   - Natural category `'N'` (e.g. volcanic/salt-pan anomaly) is excluded from anthropogenic emissions.
2. Why radius-masking `EDGARv81_AP` `nh3` (`che+ind` and `ags+mnm`) is mandatory (parallel to `Fioletov_SO2_v2`):
   - Without spatial masking, large industrial fertilizer facilities (e.g., Al Jubayl, Mesaieed, Ruwais,
     Asaluyeh, Khor Al Zubair, Marvdasht) and megadairies (e.g., At Tawdihiyah / Al Qitar) would be emitted
     TWICE — once from bottom-up `EDGARv81_AP` and once from satellite `IASI_NH3_v4`.
   - Zeroing `0.1 deg` EDGAR background cells within `mask_radius_km = 25.0 km` (haversine distance <= 25 km,
     matching the Clarisse et al. 2019 super-resolution IASI integration box/EMG footprint) ensures strict
     spatial complementarity while preserving rural/urban non-point `EDGARv81_AP` `nh3` outside the disks.
"""

from __future__ import annotations

import argparse
import calendar
import datetime as dt
import json
import os
from pathlib import Path
import sys

import netCDF4 as nc
import numpy as np
import pandas as pd

from hermesv3_gr.tools.netcdf_tools import create_bounds, write_netcdf

INDUSTRIAL_CATEGORIES = frozenset({"FI", "CI", "SAI", "STI", "NI", "EI", "NDI", "GI"})
AGRICULTURE_CATEGORIES = frozenset({"A", "U", "ND"})
EARTH_RADIUS_KM = 6371.0

DEFAULT_INPUT_CSV = (
    Path(os.environ.get("IASI_V4_INPUT_PATH", "/HDD1/Data/emissions/IASI_v4"))
    / "raw"
    / "world_emission_nh3_2008_2023.csv"
)
DEFAULT_OUTPUT_ROOT = (
    Path(os.environ.get("IASI_V4_INPUT_PATH", "/HDD1/Data/emissions/IASI_v4"))
    / "hermes_pp"
)
DEFAULT_EDGAR_AP_MONTHLY = Path("/HDD1/Data/emissions/EDGAR/v81_FT2022_AP/hermes_pp/monthly_mean")
DEFAULT_HERMES_LINK = Path("/HDD1/Data/emissions/hermes/datasets/IASI_NH3_v4")
THOFA_BBOX = (22.75, 34.45, 44.42, 56.85)


def haversine_mask_2d(
    grid_lat: np.ndarray,
    grid_lon: np.ndarray,
    src_lats: np.ndarray,
    src_lons: np.ndarray,
    radius_km: float,
) -> np.ndarray:
    """Return boolean 2D mask `(n_lat, n_lon)` True wherever a grid cell center lies within `radius_km` of any source."""
    mask = np.zeros((len(grid_lat), len(grid_lon)), dtype=bool)
    if len(src_lats) == 0 or radius_km <= 0.0:
        return mask

    lat_rad = np.deg2rad(grid_lat)[:, None]
    lon_rad = np.deg2rad(grid_lon)[None, :]
    dlat_deg = radius_km / 110.574
    for s_lat, s_lon in zip(src_lats, src_lons):
        j_mask = np.abs(grid_lat - s_lat) <= dlat_deg
        if not np.any(j_mask):
            continue
        cos_lat = max(float(np.cos(np.deg2rad(s_lat))), 0.1)
        dlon_deg = min(180.0, radius_km / (111.320 * cos_lat))
        dlon = np.abs(((grid_lon - s_lon + 180.0) % 360.0) - 180.0)
        i_mask = dlon <= dlon_deg
        if not np.any(i_mask):
            continue

        jj = np.where(j_mask)[0]
        ii = np.where(i_mask)[0]
        d_phi = lat_rad[jj, :] - np.deg2rad(s_lat)
        d_lam = lon_rad[:, ii] - np.deg2rad(s_lon)
        a = np.sin(0.5 * d_phi) ** 2 + np.cos(np.deg2rad(s_lat)) * np.cos(lat_rad[jj, :]) * (np.sin(0.5 * d_lam) ** 2)
        dist_km = 2.0 * EARTH_RADIUS_KM * np.arcsin(np.minimum(1.0, np.sqrt(a)))
        sub_mask = mask[np.ix_(jj, ii)]
        sub_mask |= dist_km <= radius_km
        mask[np.ix_(jj, ii)] = sub_mask
    return mask


def _load_edgar_monthly_nh3(edgar_monthly_root: Path, sector: str, month: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    fp = edgar_monthly_root / f"nh3_{sector}" / f"nh3_2022{month:02d}.nc"
    if not fp.is_file():
        raise FileNotFoundError(f"Missing monthly EDGARv81_AP file required for NH3 background: {fp}")
    with nc.Dataset(fp, "r") as ds:
        lats = np.asarray(ds.variables["lat"][:], dtype=np.float64)
        lons = np.asarray(ds.variables["lon"][:], dtype=np.float64)
        arr = np.nan_to_num(np.asarray(ds.variables["nh3"][0], dtype=np.float64), nan=0.0)
    return lats, lons, arr


def _write_cf_monthly_nc(out_nc: Path, lats: np.ndarray, lons: np.ndarray, data_2d: np.ndarray, year: int, month: int, attrs: dict[str, str]) -> None:
    out_nc.parent.mkdir(parents=True, exist_ok=True)
    tmp_nc = out_nc.parent / f".{out_nc.name}.tmp.{os.getpid()}"
    b_lats = create_bounds(lats)
    b_lons = create_bounds(lons)
    emission = {"name": "nh3", "units": "kg.m-2.s-1", "data": data_2d.reshape((1, len(lats), len(lons)))}
    write_netcdf(
        str(tmp_nc),
        lats,
        lons,
        [emission],
        date=dt.datetime(year, month, 1),
        boundary_latitudes=b_lats,
        boundary_longitudes=b_lons,
        global_attributes=attrs,
    )
    os.replace(tmp_nc, out_nc)


def preprocess_iasi_nh3_v4(
    input_csv: Path = DEFAULT_INPUT_CSV,
    output_root: Path = DEFAULT_OUTPUT_ROOT,
    edgar_monthly_root: Path = DEFAULT_EDGAR_AP_MONTHLY,
    years: tuple[int, ...] = (2022, 2023),
    mask_radius_km: float = 25.0,
    hermes_link: Path | None = DEFAULT_HERMES_LINK,
) -> dict[str, object]:
    if not input_csv.is_file():
        raise FileNotFoundError(f"IASI NH3 v4 CSV not found: {input_csv}")

    df_raw = pd.read_csv(input_csv)
    df_raw["year"] = pd.to_numeric(df_raw["date"], errors="coerce")
    df_raw["emission_rate"] = pd.to_numeric(df_raw["emission_rate"], errors="coerce")

    lat_s, lat_n, lon_w, lon_e = THOFA_BBOX
    summary: dict[str, object] = {}

    for yr in years:
        sub = df_raw.loc[(df_raw["year"] == yr) & (df_raw["emission_rate"] > 0.0)].copy()
        if sub.empty:
            raise ValueError(f"No positive IASI NH3 records found for year={yr} in {input_csv}")

        sub["cat"] = sub["emission_category"].astype(str).str.strip().str.upper()
        sub = sub.loc[sub["cat"] != "N"].copy()

        ind_df = sub.loc[sub["cat"].isin(INDUSTRIAL_CATEGORIES)].copy()
        agri_df = sub.loc[~sub["cat"].isin(INDUSTRIAL_CATEGORIES)].copy()

        pts_meta: dict[str, list[dict[str, float]]] = {}
        sec_yr = float((366 if calendar.isleap(yr) else 365) * 86400)

        for sector_name, sdf, alt_m in [
            ("industrial", ind_df, 120.0),
            ("agriculture", agri_df, 0.0),
        ]:
            pt_out_dir = output_root / "yearly_mean" / f"nh3_{sector_name}"
            pt_out_dir.mkdir(parents=True, exist_ok=True)
            pt_csv = pt_out_dir / f"nh3_{yr}.csv"
            tmp_csv = pt_out_dir / f".nh3_{yr}.csv.tmp"
            out_pt = pd.DataFrame(
                {
                    "Source": sdf["name"].astype(str).to_numpy(),
                    "Lat": sdf["latitude"].to_numpy(dtype=np.float64),
                    "Lon": sdf["longitude"].to_numpy(dtype=np.float64),
                    "Alt_Injection": np.full(len(sdf), float(alt_m), dtype=np.float64),
                    "Emis": sdf["emission_rate"].to_numpy(dtype=np.float64),
                    "Units": "kg.s-1",
                }
            )
            out_pt.to_csv(tmp_csv, index=False)
            tmp_csv.replace(pt_csv)

            th_m = (out_pt["Lat"] >= lat_s) & (out_pt["Lat"] <= lat_n) & (out_pt["Lon"] >= lon_w) & (out_pt["Lon"] <= lon_e)
            print(
                f"[IASI_NH3_v4 {yr} {sector_name}] global_pts={len(out_pt)}, global={out_pt['Emis'].sum()*sec_yr/1e6:.2f} kt/yr | "
                f"THOFA_pts={int(th_m.sum())}, THOFA={out_pt.loc[th_m, 'Emis'].sum()*sec_yr/1e6:.2f} kt/yr -> {pt_csv}"
            )
            pts_meta[sector_name] = [
                {"name": str(r.Source), "lat": float(r.Lat), "lon": float(r.Lon), "radius_km": float(mask_radius_km)}
                for r in out_pt.itertuples(index=False)
            ]

        # Build radius-masked monthly EDGARv81_AP NH3 backgrounds (edgar_bg_ind = che+ind, edgar_bg_agri = ags+mnm)
        lats0, lons0, _ = _load_edgar_monthly_nh3(edgar_monthly_root, "che", 1)
        mask_ind = haversine_mask_2d(
            lats0, lons0,
            ind_df["latitude"].to_numpy(dtype=np.float64),
            ind_df["longitude"].to_numpy(dtype=np.float64),
            radius_km=mask_radius_km,
        )
        mask_agri = haversine_mask_2d(
            lats0, lons0,
            agri_df["latitude"].to_numpy(dtype=np.float64),
            agri_df["longitude"].to_numpy(dtype=np.float64),
            radius_km=mask_radius_km,
        )

        for mm in range(1, 13):
            _, _, che = _load_edgar_monthly_nh3(edgar_monthly_root, "che", mm)
            _, _, ind = _load_edgar_monthly_nh3(edgar_monthly_root, "ind", mm)
            bg_ind = np.where(mask_ind, 0.0, che + ind)
            _write_cf_monthly_nc(
                output_root / "monthly_mean" / "nh3_edgar_bg_ind" / f"nh3_{yr}{mm:02d}.nc",
                lats0,
                lons0,
                bg_ind,
                yr,
                mm,
                {
                    "title": f"EDGARv81_AP che+ind NH3 masked within {mask_radius_km} km of IASI_NH3_v4 industrial sources ({yr})",
                    "source": "EDGARv81_AP masked by IASI_NH3_v4",
                },
            )

            _, _, ags = _load_edgar_monthly_nh3(edgar_monthly_root, "ags", mm)
            _, _, mnm = _load_edgar_monthly_nh3(edgar_monthly_root, "mnm", mm)
            bg_agri = np.where(mask_agri, 0.0, ags + mnm)
            _write_cf_monthly_nc(
                output_root / "monthly_mean" / "nh3_edgar_bg_agri" / f"nh3_{yr}{mm:02d}.nc",
                lats0,
                lons0,
                bg_agri,
                yr,
                mm,
                {
                    "title": f"EDGARv81_AP ags+mnm NH3 masked within {mask_radius_km} km of IASI_NH3_v4 agricultural sources ({yr})",
                    "source": "EDGARv81_AP masked by IASI_NH3_v4",
                },
            )

        meta_path = output_root / f"iasi_mask_metadata_{yr}.json"
        meta_payload = {
            "year": yr,
            "mask_radius_km": float(mask_radius_km),
            "edgar_bg_ind_cells_masked": int(mask_ind.sum()),
            "edgar_bg_agri_cells_masked": int(mask_agri.sum()),
            "industrial": pts_meta["industrial"],
            "agriculture": pts_meta["agriculture"],
        }
        meta_path.write_text(json.dumps(meta_payload, indent=2), encoding="utf-8")
        print(
            f"[IASI_NH3_v4 {yr} Masked EDGAR BG] ind_masked_cells={int(mask_ind.sum())}, "
            f"agri_masked_cells={int(mask_agri.sum())}, metadata={meta_path}"
        )
        summary[str(yr)] = meta_path

    if hermes_link is not None:
        hermes_link.parent.mkdir(parents=True, exist_ok=True)
        if hermes_link.is_symlink():
            if hermes_link.resolve() != output_root.resolve():
                hermes_link.unlink()
                hermes_link.symlink_to(output_root)
        elif not hermes_link.exists():
            hermes_link.symlink_to(output_root)
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Preprocess IASI NH3 v4 point sources (industrial/agriculture) + 25 km radius-masked EDGARv81_AP NH3 background."
    )
    parser.add_argument("--input_csv", type=Path, default=DEFAULT_INPUT_CSV)
    parser.add_argument("--output_root", type=Path, default=DEFAULT_OUTPUT_ROOT)
    parser.add_argument("--edgar_monthly_root", type=Path, default=DEFAULT_EDGAR_AP_MONTHLY)
    parser.add_argument("--years", type=int, nargs="+", default=[2022, 2023])
    parser.add_argument(
        "--mask-radius-km",
        type=float,
        default=25.0,
        help=(
            "Haversine exclusion radius [km] for zeroing EDGARv81_AP NH3 around IASI point sources "
            "(default 25.0 km matches Clarisse et al. 2019 super-resolution footprint to prevent double counting)."
        ),
    )
    args = parser.parse_args()
    preprocess_iasi_nh3_v4(
        input_csv=args.input_csv,
        output_root=args.output_root,
        edgar_monthly_root=args.edgar_monthly_root,
        years=tuple(args.years),
        mask_radius_km=args.mask_radius_km,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
