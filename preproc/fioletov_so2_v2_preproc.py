#!/usr/bin/env python
"""Preprocess Fioletov et al. (2023, ESSD) MS-SO2 v2 point-source catalogue + masked EDGARv81_AP background.

Scientific rationale:
1. Fioletov et al. (2023, ESSD 15:75-93) / NASA Catalogue_SO2_2025.xls derives annual top-down SO2
   emissions (yYYYY in kt SO2 yr-1) for global non-volcanic point sources (Power Plant, Oil and Gas,
   Smelter) from merged OMI + OMPS + TROPOMI observations.
2. Unlike legacy OMI-HTAPv2 (which stopped at 2017 and lacked sector separation), keeping Power Plant,
   Oil and Gas, and Smelter in separate HERMES sectors lets elevated 3D configs assign distinct stack
   plume injection profiles (V001 power, V006 flaring/O&G, V002 smelters).
3. Fitting-domain radius masking (Fioletov et al. 2016 ACP 16:11497; 2023 ESSD Sec. 2.2):
   Satellite EMG/EMG-EMG fitting integrates all SO2 within a source-specific domain L_i:
     - E_i < 100 kt/yr      -> L_i = 30 km
     - 100 <= E_i <= 1000   -> L_i = 50 km
     - E_i > 1000 kt/yr     -> L_i = 90 km
   Note: rYYYY columns in Catalogue_SO2_2025.xls are signal-to-noise ratio (yYYYY/sYYYY), NOT km radii.
   To prevent double-counting overlapping EDGARv81_AP point plumes (including facilities scrubbed or
   retired by target year where EDGAR retains legacy inventory spikes), we compute E_i = max(y_all)
   across 2005..2025 for each non-volcanic source and zero out ALL EDGARv81_AP SO2 sectors inside L_i.
4. Outside the fitting footprints, EDGARv81_AP diffuse/background SO2 is preserved in three vertically
   consistent background sectors: edgar_bg_power (ene), edgar_bg_ind_oil (ind/che/iro/nfe/foo_pap/
   ref_trf/pro_fff), and edgar_bg_surface (awb/rco/swd_inc/tnr_aviation_lto/tnr_other/tro).
"""

from __future__ import annotations

import argparse
from calendar import isleap
import os
from pathlib import Path
import sys

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
HERMES_PKG = REPO_ROOT / "models" / "hermesv3_gr"
if str(HERMES_PKG) not in sys.path:
    sys.path.insert(0, str(HERMES_PKG))

from hermesv3_gr.tools.coordinates_tools import create_bounds  # noqa: E402
from hermesv3_gr.tools.netcdf_tools import extract_vars, write_netcdf  # noqa: E402

DEFAULT_CATALOGUE = Path(
    os.environ.get("FIOLETOV_SO2_V2_XLS", "/HDD1/Data/emissions/Fioletov_SO2_v2/Catalogue_SO2_2025.xls")
)
DEFAULT_EDGAR_AP_DIR = Path(
    os.environ.get(
        "EDGAR_V81_AP_HERMES_PP",
        "/HDD1/Data/emissions/hermes/datasets/EDGAR/v81_AP/hermes_pp/yearly_mean",
    )
)
DEFAULT_OUTPUT_ROOT = Path(
    os.environ.get("FIOLETOV_SO2_V2_OUTPUT_PATH", "/HDD1/Data/emissions/Fioletov_SO2_v2/hermes_pp")
)

EARTH_RADIUS_KM = 6371.0088

FIOLETOV_TYPE_TO_SECTOR = {
    "Power Plant": "power",
    "Oil and Gas": "oil_gas",
    "Smelter": "smelter",
}

EDGAR_BG_GROUPS = {
    "edgar_bg_power": ["ene"],
    "edgar_bg_ind_oil": ["ind", "che", "iro", "nfe", "foo_pap", "ref_trf", "pro_fff"],
    "edgar_bg_surface": ["awb", "rco", "swd_inc", "tnr_aviation_lto", "tnr_other", "tro"],
}


def fitting_radius_km(max_emis_kt: float) -> float:
    """Return Fioletov et al. (2016, 2023 Sec. 2.2) fitting-domain radius L_i in km."""
    if max_emis_kt > 1000.0:
        return 90.0
    if max_emis_kt >= 100.0:
        return 50.0
    return 30.0


def build_fitting_mask(
    lats: np.ndarray,
    lons: np.ndarray,
    sources_df: pd.DataFrame,
    year_cols: list[str],
) -> tuple[np.ndarray, np.ndarray]:
    """Return boolean mask (True inside >=1 non-volcanic source fitting radius) and source radii [km]."""
    nlat, nlon = len(lats), len(lons)
    mask = np.zeros((nlat, nlon), dtype=bool)
    lat_rad = np.deg2rad(lats)
    radii_km = np.zeros(len(sources_df), dtype=float)

    hist_vals = sources_df[year_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0).to_numpy()
    max_hist = np.maximum(0.0, hist_vals.max(axis=1))

    for i, row in enumerate(sources_df.itertuples(index=False)):
        slat = float(row.LATITUDE)
        slon = float(row.LONGITUDE)
        rad_km = fitting_radius_km(float(max_hist[i]))
        radii_km[i] = rad_km

        dlat_deg = rad_km / 111.0 + 0.15
        cos_lat = max(0.1, float(np.cos(np.deg2rad(slat))))
        dlon_deg = rad_km / (111.0 * cos_lat) + 0.15

        lat_idx = np.where((lats >= slat - dlat_deg) & (lats <= slat + dlat_deg))[0]
        if len(lat_idx) == 0:
            continue

        # Handle dateline wrap safely even though Middle East sources are well away from +-180.
        lon_diff = (lons - slon + 180.0) % 360.0 - 180.0
        lon_idx = np.where(np.abs(lon_diff) <= dlon_deg)[0]
        if len(lon_idx) == 0:
            continue

        slat_r = np.deg2rad(slat)
        sub_lat_r = lat_rad[lat_idx][:, None]
        sub_dlon_r = np.deg2rad(lon_diff[lon_idx])[None, :]
        dlat_r = sub_lat_r - slat_r
        a = np.sin(dlat_r / 2.0) ** 2 + np.cos(slat_r) * np.cos(sub_lat_r) * np.sin(sub_dlon_r / 2.0) ** 2
        dist_km = 2.0 * EARTH_RADIUS_KM * np.arcsin(np.minimum(1.0, np.sqrt(a)))
        local_hit = dist_km <= rad_km
        mask[np.ix_(lat_idx, lon_idx)] |= local_hit

    return mask, radii_km


def _write_so2_sector_nc(
    out_file: Path,
    lats: np.ndarray,
    lons: np.ndarray,
    cell_area: np.ndarray,
    flux_2d: np.ndarray,
    sector: str,
    title: str,
    comment: str,
    year: int | None = None,
    month: int | None = None,
) -> None:
    out_file.parent.mkdir(parents=True, exist_ok=True)
    if month is not None and year is not None:
        # HERMES monthly inputs only require (time=1) variable + `months since` units via preproc write or Dataset
        from datetime import datetime as _dt
        date_val = _dt(year, month, 1)
        hours_val = [0.0]
    else:
        date_val = None
        hours_val = None
    data = {
        "name": "so2",
        "units": "kg.m-2.s-1",
        "long_name": f"so2 ({sector})",
        "data": flux_2d.astype(np.float64).reshape((1,) + flux_2d.shape),
    }
    global_attributes = {
        "title": title,
        "Conventions": "CF-1.6",
        "source": "Fioletov et al. (2023) MS-SO2 v2 + EDGARv81_AP masked background",
        "comment": comment,
    }
    write_netcdf(
        str(out_file),
        lats,
        lons,
        [data],
        date=date_val,
        hours=hours_val,
        boundary_latitudes=create_bounds(lats),
        boundary_longitudes=create_bounds(lons),
        cell_area=cell_area,
        global_attributes=global_attributes,
    )


def preprocess_year(
    catalogue_xls: Path,
    edgar_ap_dir: Path,
    output_root: Path,
    year: int,
    edgar_year: int,
    monthly: bool = False,
    months: list[int] | None = None,
) -> dict[str, dict[str, float]]:
    if monthly:
        ref_nc = edgar_ap_dir / "so2_ene" / f"so2_{edgar_year}01.nc"
    else:
        ref_nc = edgar_ap_dir / "so2_ene" / f"so2_{edgar_year}.nc"
    if not ref_nc.exists():
        raise FileNotFoundError(f"Reference EDGAR grid file not found: {ref_nc}")

    [c_lats, c_lons, c_area] = extract_vars(str(ref_nc), ["lat", "lon", "cell_area"])
    lats = np.asarray(c_lats["data"], dtype=np.float64)
    lons = np.asarray(c_lons["data"], dtype=np.float64)
    cell_area = np.asarray(c_area["data"], dtype=np.float64)

    sec_per_yr = (366.0 if isleap(year) else 365.0) * 86400.0
    edgar_sec_per_yr = (366.0 if isleap(edgar_year) else 365.0) * 86400.0

    df_all = pd.read_excel(catalogue_xls, sheet_name="Catalogue")
    year_col = f"y{year}"
    if year_col not in df_all.columns:
        raise KeyError(f"Column {year_col!r} not in {catalogue_xls}")
    year_cols = [c for c in df_all.columns if isinstance(c, str) and c.startswith("y") and c[1:].isdigit()]

    anthro_df = df_all[df_all["TYPE"].isin(FIOLETOV_TYPE_TO_SECTOR)].copy().reset_index(drop=True)
    anthro_df[year_col] = np.maximum(0.0, pd.to_numeric(anthro_df[year_col], errors="coerce").fillna(0.0))

    fit_mask, radii_km = build_fitting_mask(lats, lons, anthro_df, year_cols)
    keep_bg_mask = ~fit_mask

    # THOFA_d02 mass-check window for diagnostic reporting
    thofa_mask = (
        ((lats >= 22.75) & (lats <= 34.45))[:, None]
        & ((lons >= 44.42) & (lons <= 56.85))[None, :]
    )

    yearly_dir = output_root / "yearly_mean"
    summary: dict[str, dict[str, float]] = {}

    # 1) Point-source grids split by sector (Power Plant, Oil and Gas, Smelter)
    for raw_type, sector_name in FIOLETOV_TYPE_TO_SECTOR.items():
        sub = anthro_df[anthro_df["TYPE"] == raw_type]
        grid_kg_s = np.zeros((len(lats), len(lons)), dtype=np.float64)
        for row in sub.itertuples(index=False):
            kt_yr = float(getattr(row, year_col))
            if kt_yr <= 0.0:
                continue
            lat_i = int(np.argmin(np.abs(lats - float(row.LATITUDE))))
            lon_diff = np.abs((lons - float(row.LONGITUDE) + 180.0) % 360.0 - 180.0)
            lon_i = int(np.argmin(lon_diff))
            grid_kg_s[lat_i, lon_i] += (kt_yr * 1.0e6) / sec_per_yr

        flux = grid_kg_s / cell_area
        out_nc = yearly_dir / f"so2_{sector_name}" / f"so2_{year}.nc"
        _write_so2_sector_nc(
            out_nc,
            lats,
            lons,
            cell_area,
            flux,
            sector_name,
            title=f"Fioletov SO2 v2 {raw_type} ({year})",
            comment=f"Non-volcanic {raw_type} point sources from Catalogue_SO2_2025.xls column {year_col}",
        )
        glob_kt = float((flux * cell_area).sum() * sec_per_yr / 1.0e6)
        thofa_kt = float(((flux * cell_area)[thofa_mask]).sum() * sec_per_yr / 1.0e6)
        summary[f"fioletov_{sector_name}"] = {"global_kt": glob_kt, "thofa_kt": thofa_kt}

    # 2) Fitting-radius masked EDGARv81_AP background sectors (yearly or monthly)
    monthly_dir = output_root / "monthly_mean"
    target_months = months if months is not None else list(range(1, 13))
    if monthly:
        for bg_sector, edgar_subs in EDGAR_BG_GROUPS.items():
            unm_thofa_sum = 0.0
            msk_thofa_sum = 0.0
            unm_glob_sum = 0.0
            msk_glob_sum = 0.0
            for m in target_months:
                unmasked_flux = np.zeros((len(lats), len(lons)), dtype=np.float64)
                for esec in edgar_subs:
                    inc = edgar_ap_dir / f"so2_{esec}" / f"so2_{edgar_year}{m:02d}.nc"
                    if not inc.exists():
                        raise FileNotFoundError(f"Missing monthly EDGARv81_AP sector file: {inc}")
                    [ev] = extract_vars(str(inc), ["so2"])
                    arr = np.asarray(ev["data"], dtype=np.float64)
                    if arr.ndim == 3:
                        arr = arr[0]
                    unmasked_flux += np.nan_to_num(arr, nan=0.0)

                masked_flux = np.where(keep_bg_mask, unmasked_flux, 0.0)
                out_nc = monthly_dir / f"so2_{bg_sector}" / f"so2_{year}{m:02d}.nc"
                _write_so2_sector_nc(
                    out_nc,
                    lats,
                    lons,
                    cell_area,
                    masked_flux,
                    bg_sector,
                    title=f"EDGARv81_AP ({edgar_year}-{m:02d}) SO2 {bg_sector} masked outside Fioletov v2 fitting radii",
                    comment=(
                        f"Monthly sum of EDGARv81_AP sectors {','.join(edgar_subs)} zeroed within 30/50/90 km "
                        f"fitting radii of {len(anthro_df)} non-volcanic Fioletov v2 sources ({int(fit_mask.sum())} cells masked)"
                    ),
                    year=year,
                    month=m,
                )
                w_m = 1.0 / len(target_months)
                unm_glob_sum += w_m * float((unmasked_flux * cell_area).sum() * edgar_sec_per_yr / 1.0e6)
                msk_glob_sum += w_m * float((masked_flux * cell_area).sum() * edgar_sec_per_yr / 1.0e6)
                unm_thofa_sum += w_m * float(((unmasked_flux * cell_area)[thofa_mask]).sum() * edgar_sec_per_yr / 1.0e6)
                msk_thofa_sum += w_m * float(((masked_flux * cell_area)[thofa_mask]).sum() * edgar_sec_per_yr / 1.0e6)
            summary[bg_sector] = {
                "global_unmasked_kt": unm_glob_sum,
                "global_masked_kt": msk_glob_sum,
                "thofa_unmasked_kt": unm_thofa_sum,
                "thofa_masked_kt": msk_thofa_sum,
            }
    else:
        for bg_sector, edgar_subs in EDGAR_BG_GROUPS.items():
            unmasked_flux = np.zeros((len(lats), len(lons)), dtype=np.float64)
            for esec in edgar_subs:
                inc = edgar_ap_dir / f"so2_{esec}" / f"so2_{edgar_year}.nc"
                if not inc.exists():
                    raise FileNotFoundError(f"Missing EDGARv81_AP sector file: {inc}")
                [ev] = extract_vars(str(inc), ["so2"])
                arr = np.asarray(ev["data"], dtype=np.float64)
                if arr.ndim == 3:
                    arr = arr[0]
                unmasked_flux += np.nan_to_num(arr, nan=0.0)

            masked_flux = np.where(keep_bg_mask, unmasked_flux, 0.0)
            out_nc = yearly_dir / f"so2_{bg_sector}" / f"so2_{year}.nc"
            _write_so2_sector_nc(
                out_nc,
                lats,
                lons,
                cell_area,
                masked_flux,
                bg_sector,
                title=f"EDGARv81_AP ({edgar_year}) SO2 {bg_sector} masked outside Fioletov v2 fitting radii",
                comment=(
                    f"Sum of EDGARv81_AP sectors {','.join(edgar_subs)} zeroed within 30/50/90 km "
                    f"fitting radii of {len(anthro_df)} non-volcanic Fioletov v2 sources ({int(fit_mask.sum())} cells masked)"
                ),
            )
            unm_glob = float((unmasked_flux * cell_area).sum() * edgar_sec_per_yr / 1.0e6)
            msk_glob = float((masked_flux * cell_area).sum() * edgar_sec_per_yr / 1.0e6)
            unm_thofa = float(((unmasked_flux * cell_area)[thofa_mask]).sum() * edgar_sec_per_yr / 1.0e6)
            msk_thofa = float(((masked_flux * cell_area)[thofa_mask]).sum() * edgar_sec_per_yr / 1.0e6)
            summary[bg_sector] = {
                "global_unmasked_kt": unm_glob,
                "global_masked_kt": msk_glob,
                "thofa_unmasked_kt": unm_thofa,
                "thofa_masked_kt": msk_thofa,
            }

    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--catalogue", type=Path, default=DEFAULT_CATALOGUE)
    parser.add_argument("--edgar-ap-dir", type=Path, default=DEFAULT_EDGAR_AP_DIR)
    parser.add_argument("--output-root", type=Path, default=DEFAULT_OUTPUT_ROOT)
    parser.add_argument("--years", type=int, nargs="+", default=[2023])
    parser.add_argument("--edgar-year", type=int, default=2022)
    parser.add_argument(
        "--monthly",
        action="store_true",
        help="Read monthly EDGARv81_AP background (hermes_pp/monthly_mean) and write Fioletov_SO2_v2/monthly_mean",
    )
    parser.add_argument("--months", type=int, nargs="+", default=list(range(1, 13)))
    args = parser.parse_args()

    edgar_dir = args.edgar_ap_dir
    if args.monthly and edgar_dir == DEFAULT_EDGAR_AP_DIR:
        edgar_dir = edgar_dir.parent / "monthly_mean"

    for yr in args.years:
        print(
            f"=== Preprocessing Fioletov SO2 v2 + EDGARv81_AP background for year={yr} "
            f"(edgar={args.edgar_year}, monthly={args.monthly}) ==="
        )
        summary = preprocess_year(
            args.catalogue,
            edgar_dir,
            args.output_root,
            yr,
            args.edgar_year,
            monthly=args.monthly,
            months=args.months,
        )
        for k, v in summary.items():
            print(f"  {k}: {v}")

        f_glob = sum(summary[f"fioletov_{s}"]["global_kt"] for s in ("power", "oil_gas", "smelter"))
        f_thofa = sum(summary[f"fioletov_{s}"]["thofa_kt"] for s in ("power", "oil_gas", "smelter"))
        bg_glob = sum(summary[g]["global_masked_kt"] for g in EDGAR_BG_GROUPS)
        bg_thofa = sum(summary[g]["thofa_masked_kt"] for g in EDGAR_BG_GROUPS)
        edg_glob = sum(summary[g]["global_unmasked_kt"] for g in EDGAR_BG_GROUPS)
        edg_thofa = sum(summary[g]["thofa_unmasked_kt"] for g in EDGAR_BG_GROUPS)
        print(
            f"  TOTAL global: EDGAR_unmasked={edg_glob:.1f} kt/yr -> "
            f"Fioletov({f_glob:.1f}) + MaskedEDGAR({bg_glob:.1f}) = {f_glob + bg_glob:.1f} kt/yr"
        )
        print(
            f"  TOTAL THOFA_d02: EDGAR_unmasked={edg_thofa:.1f} kt/yr -> "
            f"Fioletov({f_thofa:.1f}) + MaskedEDGAR({bg_thofa:.1f}) = {f_thofa + bg_thofa:.1f} kt/yr"
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
