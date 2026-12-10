#!/usr/bin/env python
"""Disaggregate annual EDGAR IPCC subsector fluxes using gridded 2D monthly JRC bkl_* shapes.

Scientific rationale:
1. JRC EDGAR publishes monthly NetCDF fluxes (`*_flx.nc`, 12 steps, `kg m-2 s-1`) only
   at the 8 aggregate `bkl_*` sector buckets (`AGRICULTURE`, `BUILDINGS`,
   `FUEL_EXPLOITATION`, `IND_COMBUSTION`, `IND_PROCESSES`, `POWER_INDUSTRY`,
   `TRANSPORT`, `WASTE`), whereas HERMESv3_GR requires sector-resolved IPCC subsectors
   to preserve vertical injection heights (`ene` vs `ind` vs `tro`) and speciation
   profiles (`pro_coal` vs `pro_gas` vs `pro_oil`, `swd_inc` vs `swd_ldf`, `E3834..E3856`).
2. Static HERMES monthly scalars (`M0xx`) apply only 1D uniform regional curves.
   Disaggregating each annual IPCC subsector map `F_{s,yr}(y, x)` by its exact parent
   2D monthly JRC weight field `w_{B,m}(y, x)` injects satellite- and activity-informed
   2D seasonality (heating vs power AC peaks, shipping/agricultural seasons, grid-cell shifts):
       w_{B,m}(y, x) = F_{B,m}(y, x) / F_bar_{B,yr}(y, x),
       F_bar_{B,yr}(y, x) = sum_{k=1..12} (F_{B,k}(y, x) * d_k) / sum_{k=1..12} d_k
   where `d_k` is days in calendar month `k` (28/29 for Feb, conserving annual mass:
       sum_{m=1..12} F_{s,m}(y, x) * d_m = F_{s,yr}(y, x) * sum_{m=1..12} d_m
   at every grid cell `(y, x)`; where `F_bar_{B,yr}(y, x) <= 0`, `w_{B,m} = 1.0`).
3. For speciated NMVOC (`v81_FT2022_VOC_spec`, which provides only annual 8-bucket
   `bkl_*` NetCDFs `voc1..voc25`), each annual `voc{i}_{bkl}` file is modulated by
   `v81_FT2022_AP/monthly/NMVOC/bkl_{BKL}` monthly weights so total VOC seasonality
   matches gridded monthly NMVOC while preserving annual chemical species splits.
"""

from __future__ import annotations

import argparse
from calendar import isleap, monthrange
from concurrent.futures import ProcessPoolExecutor, as_completed
import os
from pathlib import Path
import sys

import netCDF4 as nc
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
HERMES_PKG = REPO_ROOT / "models" / "hermesv3_gr"
if str(HERMES_PKG) not in sys.path:
    sys.path.insert(0, str(HERMES_PKG))

from hermesv3_gr.tools.coordinates_tools import create_bounds  # noqa: E402

# Verified JRC subsector -> bkl_* aggregate bucket taxonomy
SUBSECTOR_TO_BKL: dict[str, str] = {
    "ags": "AGRICULTURE",
    "awb": "AGRICULTURE",
    "enf": "AGRICULTURE",
    "mnm": "AGRICULTURE",
    "rco": "BUILDINGS",
    "pro_fff": "FUEL_EXPLOITATION",
    "pro_coal": "FUEL_EXPLOITATION",
    "pro_gas": "FUEL_EXPLOITATION",
    "pro_oil": "FUEL_EXPLOITATION",
    "ref_trf": "FUEL_EXPLOITATION",
    "ind": "IND_COMBUSTION",
    "che": "IND_PROCESSES",
    "iro": "IND_PROCESSES",
    "nmm": "IND_PROCESSES",
    "nfe": "IND_PROCESSES",
    "foo_pap": "IND_PROCESSES",
    "pru_sol": "IND_PROCESSES",
    "ene": "POWER_INDUSTRY",
    "tro": "TRANSPORT",
    "tnr_other": "TRANSPORT",
    "tnr_ship": "TRANSPORT",
    "tnr_aviation_lto": "TRANSPORT",
    "tnr_aviation_cds": "TRANSPORT",
    "tnr_aviation_crs": "TRANSPORT",
    "swd_inc": "WASTE",
    "swd_ldf": "WASTE",
    "wwt": "WASTE",
}

BKL_ORDER = (
    "AGRICULTURE",
    "BUILDINGS",
    "FUEL_EXPLOITATION",
    "IND_COMBUSTION",
    "IND_PROCESSES",
    "POWER_INDUSTRY",
    "TRANSPORT",
    "WASTE",
)

STREAM_CONFIGS: dict[str, dict[str, object]] = {
    "ghg_2024": {
        "root": Path("/HDD1/Data/emissions/EDGAR/EDGAR_2024_GHG"),
        "default_year": 2023,
        "monthly_template": "{poll_raw}/{bkl_dir}/EDGAR_2024_GHG_{poll_raw}_{year}_{bkl_dir}_flx.nc",
        "poll_map": {"CH4": "ch4", "CO2": "co2"},
    },
    "ap_v81": {
        "root": Path("/HDD1/Data/emissions/EDGAR/v81_FT2022_AP"),
        "default_year": 2022,
        "monthly_template": "{poll_raw}/{bkl_dir}/v8.1_FT2022_AP_{poll_raw}_{year}_{bkl_dir}_flx.nc",
        "poll_map": {
            "BC": "bc",
            "CO": "co",
            "NH3": "nh3",
            "NMVOC": "nmvoc",
            "NOx": "nox_no2",
            "OC": "oc",
            "PM10": "pm10",
            "PM2.5": "pm25",
            "SO2": "so2",
        },
    },
}


def _month_days(year: int) -> np.ndarray:
    return np.array([monthrange(year, m)[1] for m in range(1, 13)], dtype=np.float64)


def _compute_monthly_weights(monthly_flux: np.ndarray, days: np.ndarray) -> np.ndarray:
    """Return dimensionless 12-month shape weights w[12, lat, lon] conserving annual calendar mean."""
    if monthly_flux.shape[0] != 12:
        raise ValueError(f"Expected 12 monthly slices, got shape {monthly_flux.shape}")
    clean = np.maximum(0.0, np.nan_to_num(monthly_flux.astype(np.float64), nan=0.0))
    total_days = float(days.sum())
    ann_mean = np.tensordot(days / total_days, clean, axes=([0], [0]))
    weights = np.ones_like(clean, dtype=np.float64)
    pos = ann_mean > 0.0
    weights[:, pos] = clean[:, pos] / ann_mean[None, pos]
    return weights.astype(np.float32)


def _write_hermes_monthly_nc(
    out_file: Path,
    var_name: str,
    flux_2d: np.ndarray,
    lats: np.ndarray,
    lons: np.ndarray,
    lat_bnds: np.ndarray,
    lon_bnds: np.ndarray,
    cell_area: np.ndarray,
    year: int,
    month: int,
    sector: str,
    source_tag: str,
    skip_existing: bool,
) -> bool:
    if skip_existing and out_file.is_file() and out_file.stat().st_size > 10000:
        return False
    out_file.parent.mkdir(parents=True, exist_ok=True)
    tmp_file = out_file.with_name(f".{out_file.name}.tmp")
    try:
        with nc.Dataset(tmp_file, mode="w", format="NETCDF4") as ds:
            ds.createDimension("nv", 2)
            ds.createDimension("lon", len(lons))
            ds.createDimension("lat", len(lats))
            ds.createDimension("time", None)

            vt = ds.createVariable("time", "d", ("time",), zlib=True)
            vt.units = f"months since {year}-{month:02d}-01 00:00:00"
            vt.standard_name = "time"
            vt.calendar = "gregorian"
            vt.long_name = "time"
            vt[:] = [0.0]

            vlat = ds.createVariable("lat", "f4", ("lat",), zlib=True)
            vlat.bounds = "lat_bnds"
            vlat.units = "degrees_north"
            vlat.axis = "Y"
            vlat.long_name = "latitude"
            vlat.standard_name = "latitude"
            vlat[:] = lats

            vlb = ds.createVariable("lat_bnds", "f4", ("lat", "nv"), zlib=True)
            vlb[:] = lat_bnds

            vlon = ds.createVariable("lon", "f4", ("lon",), zlib=True)
            vlon.bounds = "lon_bnds"
            vlon.units = "degrees_east"
            vlon.axis = "X"
            vlon.long_name = "longitude"
            vlon.standard_name = "longitude"
            vlon[:] = lons

            vlob = ds.createVariable("lon_bnds", "f4", ("lon", "nv"), zlib=True)
            vlob[:] = lon_bnds

            vflux = ds.createVariable(var_name, "f4", ("time", "lat", "lon"), zlib=True, complevel=4)
            vflux.units = "kg.m-2.s-1"
            vflux.long_name = var_name
            vflux.coordinates = "lat lon"
            vflux.grid_mapping = "crs"
            vflux.cell_measures = "area: cell_area"
            vflux[0, :, :] = flux_2d.astype(np.float32)

            vca = ds.createVariable("cell_area", "f4", ("lat", "lon"), zlib=True, complevel=4)
            vca.long_name = "area of the grid cell"
            vca.standard_name = "area"
            vca.units = "m2"
            vca[:] = cell_area.astype(np.float32)

            vcrs = ds.createVariable("crs", "i4")
            vcrs.grid_mapping_name = "latitude_longitude"
            vcrs.semi_major_axis = 6371000.0
            vcrs.inverse_flattening = 0

            ds.setncattr("title", f"{source_tag} monthly inventory for sector {sector}, pollutant {var_name}")
            ds.setncattr("Conventions", "CF-1.6")
            ds.setncattr("institution", "JRC / HERMESv3_GR preproc")
            ds.setncattr("source", source_tag)
            ds.setncattr(
                "comment",
                "Disaggregated from JRC annual IPCC subsector by 2D monthly bkl_* shape conserving annual cell mass",
            )
        tmp_file.replace(out_file)
        return True
    except Exception:
        if tmp_file.exists():
            tmp_file.unlink()
        raise


def _load_grid_reference(ref_yearly_nc: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    with nc.Dataset(ref_yearly_nc, "r") as ds:
        lats = np.asarray(ds.variables["lat"][:], dtype=np.float32)
        lons = np.asarray(ds.variables["lon"][:], dtype=np.float32)
        cell_area = np.asarray(ds.variables["cell_area"][:], dtype=np.float64)
    lat_bnds = create_bounds(lats).astype(np.float32)
    lon_bnds = create_bounds(lons).astype(np.float32)
    return lats, lons, lat_bnds, lon_bnds, cell_area


def _process_pollutant_job(args_tuple: tuple) -> tuple[str, int, int, list[str]]:
    (
        stream_key,
        poll_raw,
        out_poll,
        year,
        root_str,
        monthly_tpl,
        months,
        skip_existing,
    ) = args_tuple
    root = Path(root_str)
    yearly_root = root / "hermes_pp" / "yearly_mean"
    monthly_in_root = root / "monthly"
    monthly_out_root = root / "hermes_pp" / "monthly_mean"

    # Discover all yearly subsector folders for this pollutant
    prefix = f"{out_poll}_"
    sub_dirs = sorted(d for d in yearly_root.iterdir() if d.is_dir() and d.name.startswith(prefix))
    if not sub_dirs:
        return f"{stream_key}/{out_poll}", 0, 0, [f"No yearly dirs found under {yearly_root} for {out_poll}"]

    sample_file = yearly_root / sub_dirs[0].name / f"{out_poll}_{year}.nc"
    lats, lons, lat_bnds, lon_bnds, cell_area = _load_grid_reference(sample_file)
    days = _month_days(year)
    sec_yr = float(days.sum()) * 86400.0

    # Group yearly subsectors by bkl_* parent
    by_bkl: dict[str, list[tuple[str, Path]]] = {b: [] for b in BKL_ORDER}
    notes: list[str] = []
    for sd in sub_dirs:
        sector = sd.name[len(prefix) :]
        bkl = SUBSECTOR_TO_BKL.get(sector)
        if bkl is None:
            raise KeyError(f"Unmapped EDGAR subsector {sector!r} in {sd}")
        by_bkl[bkl].append((sector, sd / f"{out_poll}_{year}.nc"))

    # Load bkl_* monthly files and compute weights
    written = 0
    skipped = 0
    for bkl, items in by_bkl.items():
        if not items:
            continue
        bkl_dir = f"bkl_{bkl}"
        m_nc = monthly_in_root / monthly_tpl.format(poll_raw=poll_raw, bkl_dir=bkl_dir, year=year)
        if not m_nc.is_file():
            raise FileNotFoundError(f"Missing JRC monthly bucket NetCDF: {m_nc}")
        with nc.Dataset(m_nc, "r") as ds:
            m_flux = np.asarray(ds.variables["fluxes"][:], dtype=np.float32)

        bkl_weights = _compute_monthly_weights(m_flux, days)
        bkl_ann_mean = np.tensordot(days / float(days.sum()), np.maximum(0.0, m_flux.astype(np.float64)), axes=([0], [0]))
        bkl_kt = float((bkl_ann_mean * cell_area).sum() * sec_yr / 1.0e6)

        # Verify mathematical identity: sum of non-overlapping subsectors <= bkl (and ~100% when complete)
        # Note: for CH4 FUEL_EXPLOITATION, pro_coal+pro_gas+pro_oil are sub-splits of pro_fff so exclude aggregate pro_fff when both present.
        sec_names = {sec for sec, _ in items}
        sub_kt_sum = 0.0
        for sec, yfile in items:
            with nc.Dataset(yfile, "r") as ds:
                yarr = np.asarray(ds.variables[out_poll][0], dtype=np.float32)
            sub_kt = float((np.maximum(0.0, yarr.astype(np.float64)) * cell_area).sum() * sec_yr / 1.0e6)
            if not (sec == "pro_fff" and {"pro_coal", "pro_gas", "pro_oil"}.issubset(sec_names)):
                sub_kt_sum += sub_kt

            for m in months:
                out_file = monthly_out_root / f"{out_poll}_{sec}" / f"{out_poll}_{year}{m:02d}.nc"
                did_write = _write_hermes_monthly_nc(
                    out_file=out_file,
                    var_name=out_poll,
                    flux_2d=(yarr * bkl_weights[m - 1]),
                    lats=lats,
                    lons=lons,
                    lat_bnds=lat_bnds,
                    lon_bnds=lon_bnds,
                    cell_area=cell_area,
                    year=year,
                    month=m,
                    sector=sec,
                    source_tag=f"{stream_key}_{year}",
                    skip_existing=skip_existing,
                )
                if did_write:
                    written += 1
                else:
                    skipped += 1

        rel_diff_pct = 100.0 * (sub_kt_sum - bkl_kt) / max(bkl_kt, 1e-6)
        notes.append(f"{out_poll}/{bkl}: bkl={bkl_kt:.1f} kt vs subs={sub_kt_sum:.1f} kt ({rel_diff_pct:+.2f}%)")

    return f"{stream_key}/{out_poll}", written, skipped, notes


def _process_voc_bucket_job(args_tuple: tuple) -> tuple[str, int, int, list[str]]:
    bkl, year, voc_root_str, ap_root_str, months, skip_existing = args_tuple
    voc_root = Path(voc_root_str)
    ap_root = Path(ap_root_str)
    bkl_dir = f"bkl_{bkl}"
    bkl_lower = bkl.lower()

    nmvoc_nc = ap_root / "monthly" / "NMVOC" / bkl_dir / f"v8.1_FT2022_AP_NMVOC_{year}_{bkl_dir}_flx.nc"
    if not nmvoc_nc.is_file():
        raise FileNotFoundError(f"Missing AP monthly NMVOC weights file for VOC disagg: {nmvoc_nc}")
    with nc.Dataset(nmvoc_nc, "r") as ds:
        m_flux = np.asarray(ds.variables["fluxes"][:], dtype=np.float32)

    days = _month_days(year)
    weights = _compute_monthly_weights(m_flux, days)

    yearly_root = voc_root / "hermes_pp" / "yearly_mean"
    monthly_out_root = voc_root / "hermes_pp" / "monthly_mean"

    voc_dirs = sorted(d for d in yearly_root.iterdir() if d.is_dir() and d.name.endswith(f"_{bkl_lower}"))
    if not voc_dirs:
        return f"voc_v81/{bkl_lower}", 0, 0, [f"No yearly VOC dirs for {bkl_lower}"]

    first_voc = voc_dirs[0].name.split("_", 1)[0]
    lats, lons, lat_bnds, lon_bnds, cell_area = _load_grid_reference(yearly_root / voc_dirs[0].name / f"{first_voc}_{year}.nc")

    written = 0
    skipped = 0
    for vd in voc_dirs:
        voc_name = vd.name.split("_", 1)[0]
        yfile = vd / f"{voc_name}_{year}.nc"
        if not yfile.is_file():
            continue
        with nc.Dataset(yfile, "r") as ds:
            yarr = np.asarray(ds.variables[voc_name][0], dtype=np.float32)
        for m in months:
            out_file = monthly_out_root / vd.name / f"{voc_name}_{year}{m:02d}.nc"
            did_write = _write_hermes_monthly_nc(
                out_file=out_file,
                var_name=voc_name,
                flux_2d=(yarr * weights[m - 1]),
                lats=lats,
                lons=lons,
                lat_bnds=lat_bnds,
                lon_bnds=lon_bnds,
                cell_area=cell_area,
                year=year,
                month=m,
                sector=bkl_lower,
                source_tag=f"v81_FT2022_VOC_spec_{year}",
                skip_existing=skip_existing,
            )
            if did_write:
                written += 1
            else:
                skipped += 1

    return f"voc_v81/{bkl_lower}", written, skipped, [f"{len(voc_dirs)} species processed across {len(months)} month(s)"]


def main() -> None:
    ap = argparse.ArgumentParser(description="Disaggregate annual EDGAR subsectors into 2D monthly HERMES inputs")
    ap.add_argument(
        "--stream",
        choices=["all", "ghg_2024", "ap_v81", "voc_v81"],
        default="all",
        help="Which EDGAR dataset stream to disaggregate (default: all)",
    )
    ap.add_argument("--year", type=int, default=None, help="Override target year (default: 2023 GHG, 2022 AP/VOC)")
    ap.add_argument("--months", type=int, nargs="+", default=list(range(1, 13)), help="Target months 1..12")
    ap.add_argument("--workers", type=int, default=6, help="Parallel worker processes (default: 6)")
    ap.add_argument("--overwrite", action="store_true", help="Overwrite existing monthly output NetCDFs")
    args = ap.parse_args()

    streams = ["ghg_2024", "ap_v81", "voc_v81"] if args.stream == "all" else [args.stream]
    skip_existing = not args.overwrite
    months = sorted(set(args.months))

    jobs_poll: list[tuple] = []
    jobs_voc: list[tuple] = []
    for st in streams:
        if st in ("ghg_2024", "ap_v81"):
            cfg = STREAM_CONFIGS[st]
            yr = int(args.year if args.year is not None else cfg["default_year"])
            poll_map: dict[str, str] = cfg["poll_map"]  # type: ignore[assignment]
            for p_raw, p_out in poll_map.items():
                jobs_poll.append(
                    (st, p_raw, p_out, yr, str(cfg["root"]), str(cfg["monthly_template"]), months, skip_existing)
                )
        elif st == "voc_v81":
            yr = int(args.year if args.year is not None else 2022)
            voc_root = "/HDD1/Data/emissions/EDGAR/v81_FT2022_VOC_spec"
            ap_root = "/HDD1/Data/emissions/EDGAR/v81_FT2022_AP"
            for bkl in BKL_ORDER:
                jobs_voc.append((bkl, yr, voc_root, ap_root, months, skip_existing))

    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futs = [pool.submit(_process_pollutant_job, j) for j in jobs_poll] + [
            pool.submit(_process_voc_bucket_job, j) for j in jobs_voc
        ]
        for fut in as_completed(futs):
            label, written, skipped, notes = fut.result()
            print(f"[DISAGG {label}] written={written} skipped={skipped}", flush=True)
            for n in notes:
                print(f"    {n}", flush=True)


if __name__ == "__main__":
    main()
