#!/usr/bin/env python
"""Preprocess CAMS-GLOB-SHIP v3.3 (2023-2024) daily shipping NetCDFs for HERMESv3_GR.

Scientific Rationale & Coordinate Audit Notes
--------------------------------------------
1. Variable Mapping & CF-1.6 Units:
   Copernicus ADS (`cams-global-emission-inventories`, `version='v3.3'`, STEAM 4.3.1b)
   renames `SOx` -> `sulphur-dioxide` (`so2`) and `VOC_SUM` -> `vocs-all` (`voc1..voc25`).
   Core species preserve native fluxes in `kg m-2 s-1`, while `vocs-all` is disaggregated
   into `voc1..voc25` using the `International shipping` mass-fraction profile from
   `NMVOC_speciation_HTAP_v3.xls` (conservation: sum of 25 VOC fractions = 0.999998).

2. Critical Raw ECCAD `v3.3` Latitude Header Correction (+0.10 deg Off-by-One Bug):
   Inspection of raw `CAMS-GLOB-SHIP_v3.3_*_{2023,2024}.nc` (`1800 x 3600`) revealed
   `lat = [-89.85, -89.75, ..., +89.95, +90.05]` — every 1D latitude entry is shifted
   northward by +0.10 deg (+1 grid row) relative to standard 0.1-deg cell centers
   `[-89.95, -89.85, ..., +89.95]`. Left uncorrected, `lat[-1] = +90.05` yields cell
   boundary `+90.10 deg > +90.0 deg` (invalid on WGS84/ESMF spherical grids) and shifts
   shipping lanes 11.1 km northward onto coastal land (verified at Strait of Gibraltar
   `lon=-5.65 E`, where the `9.26e-11 kg m-2 s-1` waterway peak at index `j=1259`
   belongs to cell `[35.90..36.00 N]`, center `35.95 N`, whereas raw `lat[1259]=36.05 N`
   falls onshore at Tarifa, Spain; confirmed equivalently along the Suez Canal `30-31 N`).
   `resolve_corrected_lat_lon()` restores exact float64 centers `[-89.95..+89.95]` and
   `[-179.95..+179.95]`, keeping `lat_bnds` strictly within `[-90, 90]` and matching the
   exact `0.1 deg` EDGAR grid for ESMF weight-matrix cache reuse.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import os
from pathlib import Path

import netCDF4 as nc
import numpy as np
import pandas as pd
from hermesv3_gr.tools.netcdf_tools import create_bounds, write_netcdf

DEFAULT_INPUT_PATH = os.environ.get(
    "CAMS_SHIP_V33_INPUT_PATH", "/HDD1/Data/emissions/ECCAD/CAMS-GLOB-SHIP/v3.3"
)
DEFAULT_SPECIATION_PATH = os.environ.get(
    "HTAP_VOC_SPECIATION_PATH",
    os.path.join(os.path.dirname(os.path.abspath(__file__)), "nmvoc", "NMVOC_speciation_HTAP_v3.xls"),
)

# Maps raw ADS file stem -> HERMES EI_configuration pollutant name (`E190` / `E959`)
RAW_TO_HERMES_CORE: dict[str, str] = {
    "ash": "ash",
    "carbon-dioxide": "co2",
    "carbon-monoxide": "co",
    "elemental-carbon": "ec",
    "methane": "ch4",
    "nitrogen-oxides": "nox_no",
    "organic-carbon": "oc",
    "sulphate": "so4",
    "sulphur-dioxide": "so2",
}


def resolve_corrected_lat_lon(raw_lat: np.ndarray, raw_lon: np.ndarray) -> tuple[np.ndarray, np.ndarray, bool]:
    """Return exact 0.1-deg cell centers, fixing ECCAD v3.3's +0.10-deg latitude header shift."""
    lat = np.asarray(raw_lat, dtype=np.float64)
    lon = np.asarray(raw_lon, dtype=np.float64)
    lat_shifted = False

    if lat.shape == (1800,) and lat[-1] > 90.0 and lat[0] > -89.90:
        # Restore true [-89.95, ..., +89.95] cell centers matching [-90.0, +90.0] bounds
        lat = np.linspace(-89.95, 89.95, 1800, dtype=np.float64)
        lat_shifted = True
    elif lat.shape == (1800,) and np.allclose(lat[0], -89.95, atol=2e-3) and np.allclose(lat[-1], 89.95, atol=2e-3):
        lat = np.linspace(-89.95, 89.95, 1800, dtype=np.float64)

    if lon.shape == (3600,) and np.allclose(lon[0], -179.95, atol=2e-3) and np.allclose(lon[-1], 179.95, atol=2e-3):
        lon = np.linspace(-179.95, 179.95, 3600, dtype=np.float64)

    if float(lat.min()) < -90.0 or float(lat.max()) > 90.0:
        raise ValueError(f"Invalid latitude range after correction: [{lat.min()}, {lat.max()}]")
    return lat, lon, lat_shifted


def load_shipping_voc_weights(speciation_path: Path | str) -> dict[str, float]:
    """Load HTAPv3 NMVOC speciation fractions (`voc1..voc25`) for International shipping."""
    df = pd.read_excel(speciation_path, skiprows=2)
    voc_cols = df.filter(regex=r"^voc\d+$").columns.tolist()
    if len(voc_cols) != 25:
        raise ValueError(f"Expected 25 voc columns in {speciation_path}, found {len(voc_cols)}: {voc_cols}")
    row = df.loc[df["SECTOR NAME"].isin(["International shipping"])]
    if row.empty:
        raise ValueError(f"'International shipping' row not found in {speciation_path}")
    weights = {col: float(row.iloc[0][col]) for col in voc_cols}
    total = sum(weights.values())
    if not np.isclose(total, 1.0, atol=1e-3):
        raise ValueError(f"HTAPv3 shipping VOC speciation sum = {total:.6f} != 1.0")
    return weights


def _atomic_write_daily_nc(
    out_nc: Path,
    c_lats: np.ndarray,
    c_lons: np.ndarray,
    b_lats: np.ndarray,
    b_lons: np.ndarray,
    pollutant_name: str,
    data_2d: np.ndarray,
    date_ts: pd.Timestamp,
    global_attributes: dict,
) -> None:
    tmp_nc = out_nc.with_name(f"{out_nc.name}.tmp.{os.getpid()}")
    emission = {
        "name": pollutant_name,
        "units": "kg.m-2.s-1",
        "data": np.asarray(data_2d, dtype=np.float32).reshape((1, data_2d.shape[-2], data_2d.shape[-1])),
    }
    try:
        write_netcdf(
            str(tmp_nc),
            c_lats,
            c_lons,
            [emission],
            date=date_ts,
            boundary_latitudes=b_lats,
            boundary_longitudes=b_lons,
            global_attributes=global_attributes,
        )
        os.replace(tmp_nc, out_nc)
    finally:
        if tmp_nc.exists():
            tmp_nc.unlink()


def _extract_selected_dates(ds: nc.Dataset, start_ts: pd.Timestamp, end_ts: pd.Timestamp) -> list[tuple[int, pd.Timestamp]]:
    t_var = ds.variables["time"]
    t_units = str(getattr(t_var, "units"))
    t_cal = str(getattr(t_var, "calendar", "standard"))
    cftime_vals = nc.num2date(t_var[:], units=t_units, calendar=t_cal)
    selected: list[tuple[int, pd.Timestamp]] = []
    for idx, dt in enumerate(cftime_vals):
        ts = pd.Timestamp(dt.year, dt.month, dt.day)
        if start_ts <= ts <= end_ts:
            selected.append((idx, ts))
    return selected


def _process_core_species_task(task: tuple[str, str, str, str, str, str, bool]) -> tuple[str, int]:
    raw_stem, pol_name, input_path, output_path, start_date, end_date, overwrite = task
    in_dir = Path(input_path)
    out_dir = Path(output_path) / "daily_mean" / pol_name
    out_dir.mkdir(parents=True, exist_ok=True)

    start_ts = pd.Timestamp(start_date)
    end_ts = pd.Timestamp(end_date)
    years = sorted({start_ts.year, end_ts.year} | set(range(start_ts.year, end_ts.year + 1)))

    written = 0
    for yr in years:
        src_nc = in_dir / f"CAMS-GLOB-SHIP_v3.3_{raw_stem}_{yr}.nc"
        if not src_nc.is_file():
            continue
        with nc.Dataset(src_nc, "r") as ds:
            c_lats, c_lons, lat_fixed = resolve_corrected_lat_lon(ds.variables["lat"][:], ds.variables["lon"][:])
            b_lats = create_bounds(c_lats)
            b_lons = create_bounds(c_lons)
            gattrs = {k: ds.getncattr(k) for k in ds.ncattrs()}
            if lat_fixed:
                gattrs["hermes_coord_fix"] = "Corrected raw ECCAD v3.3 +0.10 deg latitude shift to [-89.95..+89.95]"
            selected = _extract_selected_dates(ds, start_ts, end_ts)
            if not selected:
                continue
            print(f"[{pol_name}] {src_nc.name}: {len(selected)} date(s), lat_fixed={lat_fixed}", flush=True)
            v_ship = ds.variables["shipping"]
            for idx, ts in selected:
                out_nc = out_dir / f"{pol_name}_{ts.strftime('%Y%m%d')}.nc"
                if not overwrite and out_nc.is_file() and out_nc.stat().st_size > 0:
                    continue
                arr = np.asarray(v_ship[idx, :, :], dtype=np.float32)
                np.nan_to_num(arr, copy=False, nan=0.0)
                _atomic_write_daily_nc(out_nc, c_lats, c_lons, b_lats, b_lons, pol_name, arr, ts, gattrs)
                written += 1

    print(f"Finished {pol_name} (wrote {written} files)", flush=True)
    return pol_name, written


def _process_voc_day_chunk(
    task: tuple[str, int, list[tuple[int, str]], str, dict[str, float], bool]
) -> int:
    src_nc_str, _yr, idx_dates, output_path, weights, overwrite = task
    out_root = Path(output_path) / "daily_mean"
    for voc in weights:
        (out_root / voc).mkdir(parents=True, exist_ok=True)

    written = 0
    zero_cache: np.ndarray | None = None
    with nc.Dataset(src_nc_str, "r") as ds:
        c_lats, c_lons, lat_fixed = resolve_corrected_lat_lon(ds.variables["lat"][:], ds.variables["lon"][:])
        b_lats = create_bounds(c_lats)
        b_lons = create_bounds(c_lons)
        gattrs = {
            "title": "CAMS-GLOB-SHIP v3.3 inventory, NMVOC speciated using HTAPv3 International shipping profile",
            "Conventions": "CF-1.6",
            "source": "CAMS-GLOB-SHIP v3.3 (STEAM 4.3.1b)",
            "product_version": "v3.3",
        }
        if lat_fixed:
            gattrs["hermes_coord_fix"] = "Corrected raw ECCAD v3.3 +0.10 deg latitude shift to [-89.95..+89.95]"

        v_ship = ds.variables["shipping"]
        for idx, date_str in idx_dates:
            ts = pd.Timestamp(date_str)
            compact = ts.strftime("%Y%m%d")
            pending = []
            for voc, w in weights.items():
                out_nc = out_root / voc / f"{voc}_{compact}.nc"
                if overwrite or not (out_nc.is_file() and out_nc.stat().st_size > 0):
                    pending.append((voc, w, out_nc))
            if not pending:
                continue

            base = np.asarray(v_ship[idx, :, :], dtype=np.float32)
            np.nan_to_num(base, copy=False, nan=0.0)
            for voc, w, out_nc in pending:
                if w == 0.0:
                    if zero_cache is None:
                        zero_cache = np.zeros_like(base, dtype=np.float32)
                    arr = zero_cache
                else:
                    arr = (base * np.float32(w)).astype(np.float32, copy=False)
                _atomic_write_daily_nc(out_nc, c_lats, c_lons, b_lats, b_lons, voc, arr, ts, gattrs)
                written += 1
    return written


def preprocess_cams_glob_ship_v33(
    input_path: Path | str = DEFAULT_INPUT_PATH,
    output_path: Path | str | None = None,
    speciation_path: Path | str = DEFAULT_SPECIATION_PATH,
    start_date: str = "2023-05-14",
    end_date: str = "2023-07-02",
    mode: str = "all",
    workers: int = 4,
    overwrite: bool = False,
) -> dict[str, int]:
    """Run CAMS-GLOB-SHIP v3.3 preprocessing for core species and/or speciated VOCs."""
    in_dir = Path(input_path)
    out_dir = Path(output_path) if output_path else (in_dir / "hermes_pp")
    summary: dict[str, int] = {}

    if mode in ("all", "core"):
        core_tasks = [
            (raw_stem, pol_name, str(in_dir), str(out_dir), start_date, end_date, overwrite)
            for raw_stem, pol_name in sorted(RAW_TO_HERMES_CORE.items())
        ]
        if workers <= 1:
            for t in core_tasks:
                pol, n_wr = _process_core_species_task(t)
                summary[pol] = n_wr
        else:
            with concurrent.futures.ProcessPoolExecutor(max_workers=min(workers, len(core_tasks))) as ex:
                for pol, n_wr in ex.map(_process_core_species_task, core_tasks):
                    summary[pol] = n_wr

    if mode in ("all", "voc"):
        weights = load_shipping_voc_weights(speciation_path)
        start_ts = pd.Timestamp(start_date)
        end_ts = pd.Timestamp(end_date)
        years = list(range(start_ts.year, end_ts.year + 1))
        chunk_tasks = []
        for yr in years:
            src_nc = in_dir / f"CAMS-GLOB-SHIP_v3.3_vocs-all_{yr}.nc"
            if not src_nc.is_file():
                continue
            with nc.Dataset(src_nc, "r") as ds:
                selected = _extract_selected_dates(ds, start_ts, end_ts)
            if not selected:
                continue
            # Split indices across workers so each worker handles disjoint calendar dates
            n_w = max(1, workers)
            idx_date_strs = [(idx, ts.strftime("%Y-%m-%d")) for idx, ts in selected]
            for wi in range(n_w):
                sub = idx_date_strs[wi::n_w]
                if sub:
                    chunk_tasks.append((str(src_nc), yr, sub, str(out_dir), weights, overwrite))

        total_voc_written = 0
        if chunk_tasks:
            if workers <= 1 or len(chunk_tasks) <= 1:
                for t in chunk_tasks:
                    total_voc_written += _process_voc_day_chunk(t)
            else:
                with concurrent.futures.ProcessPoolExecutor(max_workers=min(workers, len(chunk_tasks))) as ex:
                    for n_wr in ex.map(_process_voc_day_chunk, chunk_tasks):
                        total_voc_written += n_wr
        summary["voc1_25_files"] = total_voc_written
        print(f"Finished VOC speciation (wrote {total_voc_written} files across 25 VOC species)", flush=True)

    return summary


def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(
        description="Preprocess CAMS-GLOB-SHIP v3.3 daily 0.1-deg shipping emissions for HERMESv3_GR."
    )
    ap.add_argument("--input_path", default=DEFAULT_INPUT_PATH, help="Raw v3.3 NetCDF directory.")
    ap.add_argument("--output_path", default=None, help="Output directory (default: <input_path>/hermes_pp).")
    ap.add_argument("--speciation_path", default=DEFAULT_SPECIATION_PATH, help="HTAPv3 NMVOC Excel table.")
    ap.add_argument("--start_date", default="2023-05-14", help="Inclusive start date YYYY-MM-DD.")
    ap.add_argument("--end_date", default="2023-07-02", help="Inclusive end date YYYY-MM-DD.")
    ap.add_argument("--mode", choices=["all", "core", "voc"], default="all", help="Which species group to process.")
    ap.add_argument("--workers", type=int, default=4, help="Parallel worker processes.")
    ap.add_argument("--overwrite", action="store_true", help="Overwrite existing output NetCDFs.")
    return ap.parse_args()


if __name__ == "__main__":
    args = parse_args()
    res = preprocess_cams_glob_ship_v33(
        input_path=args.input_path,
        output_path=args.output_path,
        speciation_path=args.speciation_path,
        start_date=args.start_date,
        end_date=args.end_date,
        mode=args.mode,
        workers=args.workers,
        overwrite=args.overwrite,
    )
    print("DONE:", res, flush=True)
