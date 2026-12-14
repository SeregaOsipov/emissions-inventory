#!/usr/bin/env python
"""
Generate hourly multi-species ICON-ART emissions natively via HERMESv3_GR.

For each configured ICON domain (`DOM01`, `DOM02`, ...), derives an enclosing regular
lat-lon source grid, runs HERMESv3_GR per calendar day (preserving daily CAMS-GLOB-SHIP,
GFASv12, and monthly OMI-HTAPv2 updates), conservatively regrids fluxes onto ICON
triangular cells, creates ICON-ART bracket symlinks, and validates output files and
domain mass conservation.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import configparser
from datetime import datetime, timedelta
import fcntl
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import netCDF4 as nc
import numpy as np

_CLI_DIR = Path(__file__).resolve().parent
if str(_CLI_DIR) not in sys.path:
    sys.path.insert(0, str(_CLI_DIR))

from generate_wrfchemi import (  # noqa: E402
    _WEIGHT_BUILD_LOCK_PATH,
    _load_runtime_config,
    _load_runtime_paths,
    _prepare_cross_table,
    _repo_root,
    _resolve_ntasks,
    _write_cold_start_csv,
    build_isolated_mpi_env,
    resolve_memory_aware_concurrency,
)

ICON_SPECIES_VARS: dict[str, str] = {
    "SO2": "emi_so2",
    "NO2": "emi_nox",
    "CO": "emi_co",
    "CO2": "emi_co2",
    "CH4": "emi_ch4",
    "NH3": "emi_nh3",
    "BC": "emi_bc",
    "OC": "emi_oc",
    "SO4": "emi_so4",
    "PM25": "emi_pm25",
    "PM10": "emi_pm10",
}
_ACTIVE_POSITIVE_SPECIES = ("SO2", "NO2", "CO", "CO2", "CH4")

ICON_CB05_SPECIES_VARS: dict[str, str] = {
    "SO2": "emi_so2",
    "NO": "emi_no",
    "NO2": "emi_nox",
    "CO": "emi_co",
    "CO2": "emi_co2",
    "CH4": "emi_ch4",
    "NH3": "emi_nh3",
    "DMS": "emi_dms",
    "HCHO": "emi_hcho",
    "CH3CHO": "emi_ch3cho",
    "C2H4": "emi_c2h4",
    "C2H6": "emi_c2h6",
    "C3H6": "emi_c3h6",
    "C3H8": "emi_c3h8",
    "C5H8": "emi_c5h8",
    "LTERP": "emi_lterp",
    "OLE": "emi_ole",
    "PAR": "emi_par",
    "CH3COCH3": "emi_ch3coch3",
    "CH3OH": "emi_ch3oh",
    "C2H5OH": "emi_c2h5oh",
    "HCOOH": "emi_hcooh",
    "BC": "emi_bc",
    "OC": "emi_oc",
    "SO4": "emi_so4",
    "PM25": "emi_pm25",
    "PM10": "emi_pm10",
}
_CB05_ACTIVE_POSITIVE_SPECIES = (
    "SO2",
    "NO",
    "NO2",
    "CO",
    "CO2",
    "CH4",
    "HCHO",
    "PAR",
    "OLE",
    "C2H4",
    "C2H6",
    "C3H6",
    "C3H8",
)


def _resolve_mechanism_spec(
    mechanism: str,
) -> tuple[dict[str, str], tuple[str, ...], str, str, str]:
    """Return `(species_vars, active_positive, conf_name, csv_name, speciation_name)`."""
    mech = str(mechanism or "tracer").strip().lower()
    if mech == "tracer":
        return (
            ICON_SPECIES_VARS,
            _ACTIVE_POSITIVE_SPECIES,
            "hermes_ICON_ART_2023.conf",
            "EI_configuration_ICON_ART_2023.csv",
            "Speciation_profile_ICON_ART.csv",
        )
    if mech == "cb05":
        return (
            ICON_CB05_SPECIES_VARS,
            _CB05_ACTIVE_POSITIVE_SPECIES,
            "hermes_ICON_ART_CB05_2023.conf",
            "EI_configuration_ICON_ART_CB05_2023.csv",
            "Speciation_profile_ICON_ART_CB05.csv",
        )
    raise ValueError(f"Unsupported ICON emissions mechanism {mechanism!r}; expected 'tracer' or 'cb05'.")


def _resolve_vertical_spec(
    base_csv_name: str,
    vertical_mode: str = "surface",
) -> tuple[str, str]:
    """Resolve `(cross_table_csv_name, vertical_description_csv_name)` for the requested vertical mode."""
    vmode = str(vertical_mode or "surface").strip().lower()
    if vmode not in ("surface", "elevated"):
        raise ValueError(f"Unsupported vertical_mode {vertical_mode!r}; expected 'surface' or 'elevated'.")
    if vmode == "elevated":
        stem = base_csv_name[:-4] if base_csv_name.endswith(".csv") else base_csv_name
        return f"{stem}_elevated.csv", "WRF_50lev_kemit8_vertical_description.csv"
    return base_csv_name, "Surface_1layers_vertical_description.csv"


def _wrap_lon_deg(lon_deg: np.ndarray) -> np.ndarray:
    return ((lon_deg + 180.0) % 360.0) - 180.0


def parse_domain_spec(spec: str) -> tuple[str, str, Path]:
    """Parse `<res_str>:<cart_io_suffix>:<grid_path>` specification."""
    parts = spec.split(":", 2)
    if len(parts) != 3 or not all(p.strip() for p in parts):
        raise ValueError(
            f"Invalid --domain spec {spec!r}; expected '<res_str>:<cart_io_suffix>:<grid_path>'."
        )
    return parts[0].strip(), parts[1].strip(), Path(parts[2].strip())


def derive_regular_grid_from_icon(
    grid_path: Path,
    reg_res_deg: float | None = None,
) -> dict[str, float | int | str]:
    """Derive a bounding regular lat-lon HERMES domain covering `grid_path`."""
    with nc.Dataset(grid_path, "r") as ds:
        ds.set_auto_mask(False)
        vlon = _wrap_lon_deg(np.degrees(np.asarray(ds.variables["clon_vertices"][:], dtype=np.float64)))
        vlat = np.degrees(np.asarray(ds.variables["clat_vertices"][:], dtype=np.float64))
        cell_area = np.asarray(ds.variables["cell_area"][:], dtype=np.float64)
        uuid = str(getattr(ds, "uuidOfHGrid", ""))
        n_cells = int(ds.dimensions["cell"].size)

    if reg_res_deg is None:
        mean_dx_deg = math.sqrt(float(np.mean(cell_area))) / 111000.0
        if mean_dx_deg >= 0.032:
            inc = 0.04
        elif mean_dx_deg >= 0.015:
            inc = 0.02
        else:
            inc = round(max(0.005, mean_dx_deg), 3)
    else:
        inc = float(reg_res_deg)

    pad = max(0.2, 3.0 * inc)
    lon_min = math.floor((float(vlon.min()) - pad) / inc) * inc
    lon_max = math.ceil((float(vlon.max()) + pad) / inc) * inc
    lat_min = math.floor((float(vlat.min()) - pad) / inc) * inc
    lat_max = math.ceil((float(vlat.max()) + pad) / inc) * inc

    n_lon = max(8, int(round((lon_max - lon_min) / inc)))
    n_lat = max(8, int(round((lat_max - lat_min) / inc)))
    return {
        "domain_type": "regular",
        "lat_orig": round(lat_min, 6),
        "lon_orig": round(lon_min, 6),
        "inc_lat": inc,
        "inc_lon": inc,
        "n_lat": n_lat,
        "n_lon": n_lon,
        "uuid": uuid,
        "n_cells": n_cells,
    }


def _write_icon_hermes_conf(
    base_conf: Path,
    tmp_dir: Path,
    paths: dict[str, Path],
    repo_root: Path,
    cross_table: Path,
    start_dt: datetime,
    step_count: int,
    reg_params: dict[str, float | int | str],
    grid_path: Path,
    res_str: str,
    cart_suffix: str,
    inventory_tag: str,
    out_dir: Path,
    aux_dir: Path,
    *,
    conf_name: str = "hermes_icon.conf",
    first_time: bool = False,
    speciation_filename: str = "Speciation_profile_ICON_ART.csv",
    vertical_description_filename: str = "Surface_1layers_vertical_description.csv",
) -> Path:
    cp = configparser.ConfigParser(inline_comment_prefixes=("#", ";"), interpolation=None)
    cp.optionxform = str
    cp.read(base_conf, encoding="utf-8")

    speciation_path = repo_root / "data" / "profiles" / "speciation" / speciation_filename
    if not speciation_path.is_file():
        speciation_path = paths["input_dir"] / "data" / "profiles" / "speciation" / speciation_filename

    (out_dir / "logs").mkdir(parents=True, exist_ok=True)
    cp["GENERAL"]["input_dir"] = str(paths["input_dir"])
    cp["GENERAL"]["data_path"] = str(paths["data_path"])
    cp["GENERAL"]["output_dir"] = str(out_dir)
    cp["GENERAL"]["output_name"] = f"hermes_manifest_{res_str}_<date>.json"
    cp["GENERAL"]["start_date"] = start_dt.strftime("%Y/%m/%d %H:%M:%S")
    if "end_date" in cp["GENERAL"]:
        del cp["GENERAL"]["end_date"]
    cp["GENERAL"]["output_timestep_type"] = "hourly"
    cp["GENERAL"]["output_timestep_num"] = str(step_count)
    cp["GENERAL"]["output_timestep_freq"] = "1"
    cp["GENERAL"]["first_time"] = "1" if first_time else "0"
    cp["GENERAL"]["erase_auxiliary_files"] = "0"
    cp["GENERAL"]["compression_level"] = "1"

    cp["DOMAIN"]["output_model"] = "ICON_ART"
    cp["DOMAIN"]["domain_type"] = "regular"
    vert_desc_path = repo_root / "data" / "profiles" / "vertical" / vertical_description_filename
    if not vert_desc_path.is_file():
        vert_desc_path = paths["input_dir"] / "data" / "profiles" / "vertical" / vertical_description_filename
    cp["DOMAIN"]["vertical_description"] = str(vert_desc_path)
    cp["DOMAIN"]["auxiliary_files_path"] = str(aux_dir)
    cp["DOMAIN"]["lat_orig"] = str(reg_params["lat_orig"])
    cp["DOMAIN"]["lon_orig"] = str(reg_params["lon_orig"])
    cp["DOMAIN"]["inc_lat"] = str(reg_params["inc_lat"])
    cp["DOMAIN"]["inc_lon"] = str(reg_params["inc_lon"])
    cp["DOMAIN"]["n_lat"] = str(reg_params["n_lat"])
    cp["DOMAIN"]["n_lon"] = str(reg_params["n_lon"])
    cp["DOMAIN"]["icon_grid_path"] = str(grid_path)
    cp["DOMAIN"]["icon_res_str"] = res_str
    cp["DOMAIN"]["icon_cart_io_suffix"] = cart_suffix
    cp["DOMAIN"]["icon_inventory_tag"] = inventory_tag

    cp["EMISSION_INVENTORY_CONFIGURATION"]["cross_table"] = str(cross_table)
    cp["EMISSION_INVENTORY_PROFILES"]["p_speciation"] = str(speciation_path)

    conf_path = tmp_dir / conf_name
    with open(conf_path, "w", encoding="utf-8") as f:
        cp.write(f)
    return conf_path


def _create_bracket_symlinks(
    out_dir: Path,
    res_str: str,
    cart_suffix: str,
    inventory_tag: str,
    start_dt: datetime,
    end_dt: datetime,
    *,
    species_map: dict[str, str] | None = None,
) -> int:
    """Create ICON-ART boundary/bracket symlinks around `[start_dt, end_dt]`."""
    target_species = species_map or ICON_SPECIES_VARS
    pre_brackets = [
        datetime(2020, 1, 1, 0, 0),
        start_dt - timedelta(hours=3),
        start_dt - timedelta(hours=1),
    ]
    post_brackets = [
        end_dt + timedelta(hours=1),
        end_dt + timedelta(hours=3),
        datetime(2030, 12, 31, 0, 0),
    ]

    created = 0
    for species in target_species:
        sub = out_dir / "emissions" / species / "ANT" / inventory_tag / f"{res_str}_{cart_suffix}"
        start_anchor = sub / f"ART_ANT_icon{res_str}-grid-{start_dt.strftime('%Y-%m-%d-%H')}_{cart_suffix}.nc"
        end_anchor = sub / f"ART_ANT_icon{res_str}-grid-{end_dt.strftime('%Y-%m-%d-%H')}_{cart_suffix}.nc"
        if not start_anchor.is_file() or not end_anchor.is_file():
            raise FileNotFoundError(
                f"Missing hourly anchor files for {species} ({res_str}): {start_anchor}, {end_anchor}"
            )
        for anchor, targets in ((start_anchor, pre_brackets), (end_anchor, post_brackets)):
            for b_dt in targets:
                b_path = sub / f"ART_ANT_icon{res_str}-grid-{b_dt.strftime('%Y-%m-%d-%H')}_{cart_suffix}.nc"
                if b_path == anchor:
                    continue
                if b_path.is_symlink() or b_path.exists():
                    b_path.unlink()
                b_path.symlink_to(anchor.name)
                created += 1
    return created


def validate_icon_emissions(
    out_dir: Path,
    res_str: str,
    cart_suffix: str,
    inventory_tag: str,
    start_dt: datetime,
    hours: int,
    expected_uuid: str,
    expected_n_cells: int,
    manifest_paths: list[Path],
    *,
    max_rel_diff: float = 0.005,
    species_map: dict[str, str] | None = None,
    active_positive_species: tuple[str, ...] | None = None,
    vertical_mode: str = "surface",
) -> dict[str, dict]:
    """Validate hourly + bracket files, NetCDF schema, finite fluxes, and mass conservation."""
    target_species = species_map or ICON_SPECIES_VARS
    positive_req = set(active_positive_species or _ACTIVE_POSITIVE_SPECIES)
    n_frames = hours + 1
    end_dt = start_dt + timedelta(hours=hours)
    sample_dts = sorted({start_dt, start_dt + timedelta(hours=hours // 2), end_dt})
    bracket_dts = [
        datetime(2020, 1, 1, 0, 0),
        start_dt - timedelta(hours=3),
        start_dt - timedelta(hours=1),
        end_dt + timedelta(hours=1),
        end_dt + timedelta(hours=3),
        datetime(2030, 12, 31, 0, 0),
    ]

    for species, varname in target_species.items():
        sub = out_dir / "emissions" / species / "ANT" / inventory_tag / f"{res_str}_{cart_suffix}"
        for h in range(n_frames):
            dt = start_dt + timedelta(hours=h)
            fpath = sub / f"ART_ANT_icon{res_str}-grid-{dt.strftime('%Y-%m-%d-%H')}_{cart_suffix}.nc"
            if not fpath.exists():
                raise FileNotFoundError(f"Missing ICON-ART hourly emission file: {fpath}")
        for b_dt in bracket_dts:
            bpath = sub / f"ART_ANT_icon{res_str}-grid-{b_dt.strftime('%Y-%m-%d-%H')}_{cart_suffix}.nc"
            if not bpath.exists():
                raise FileNotFoundError(f"Missing ICON-ART bracket file: {bpath}")

        for s_dt in sample_dts:
            spath = sub / f"ART_ANT_icon{res_str}-grid-{s_dt.strftime('%Y-%m-%d-%H')}_{cart_suffix}.nc"
            with nc.Dataset(spath, "r") as ds:
                if expected_uuid and str(getattr(ds, "uuidOfHGrid", "")) != expected_uuid:
                    raise ValueError(
                        f"{spath}: uuidOfHGrid mismatch ({getattr(ds, 'uuidOfHGrid', '')} != {expected_uuid})"
                    )
                ncells = int(ds.dimensions["cell"].size)
                if ncells != expected_n_cells:
                    raise ValueError(f"{spath}: cell dim {ncells} != {expected_n_cells}")
                if varname not in ds.variables:
                    raise ValueError(f"{spath}: missing emission variable {varname}")
                var_obj = ds.variables[varname]
                if str(vertical_mode).strip().lower() == "elevated":
                    if "lev" not in ds.dimensions or int(ds.dimensions["lev"].size) < 2:
                        raise ValueError(f"{spath}: elevated vertical_mode requires lev dim >= 2")
                    if "height_magl" not in ds.variables:
                        raise ValueError(f"{spath}: elevated vertical_mode requires height_magl coordinate")
                    if var_obj.ndim != 3 or var_obj.dimensions[:2] != ("time", "lev"):
                        raise ValueError(f"{spath}: {varname} must have dims ('time', 'lev', 'cell'), got {var_obj.dimensions}")
                arr = np.asarray(var_obj[:], dtype=np.float64)
                if not np.all(np.isfinite(arr)):
                    raise ValueError(f"{spath}: non-finite values in {varname}")
                if np.any(arr < -1e-20):
                    raise ValueError(f"{spath}: negative emission values in {varname} (min={arr.min()})")
                if species in positive_req and float(arr.max()) <= 0.0:
                    raise ValueError(f"{spath}: active species {species} ({varname}) is all zeros")

    # Aggregate mass conservation across day manifests
    totals: dict[str, dict[str, float]] = {
        v: {"reg": 0.0, "icon": 0.0} for v in target_species.values()
    }
    for mp in manifest_paths:
        with open(mp, "r", encoding="utf-8") as f:
            mdata = json.load(f)
        for vname, vinfo in (mdata.get("species") or {}).items():
            if vname in totals:
                totals[vname]["reg"] += float(vinfo.get("reg_mass_rate_sum_kg_s", 0.0))
                totals[vname]["icon"] += float(vinfo.get("icon_mass_rate_sum_kg_s", 0.0))

    summary: dict[str, dict] = {}
    for vname, pair in totals.items():
        reg_s, icon_s = pair["reg"], pair["icon"]
        rel_diff = abs(icon_s - reg_s) / reg_s if reg_s > 0.0 else 0.0
        if reg_s > 0.0 and rel_diff > max_rel_diff:
            raise ValueError(
                f"ICON mass conservation error for {vname} ({res_str}): "
                f"rel_diff={rel_diff:.5f} > {max_rel_diff:.5f} (reg={reg_s:.4e}, icon={icon_s:.4e})"
            )
        summary[vname] = {"reg_kg_s_sum": reg_s, "icon_kg_s_sum": icon_s, "rel_diff": rel_diff}
    return summary


def generate_icon_emissions(
    start_date: str,
    domains: list[tuple[str, str, Path]],
    out_dir: Path,
    *,
    hours: int = 120,
    inventory_tag: str = "HERMES",
    reg_res_deg: float | None = None,
    exclude_sectors: list[str] | tuple[str, ...] | None = None,
    gfas_mode: str = "nrt_persist",
    gfas_lookback_days: int = 5,
    ntasks: int | None = None,
    cluster: str | None = None,
    conf: Path | None = None,
    cross_table: Path | None = None,
    work_dir: Path | None = None,
    day_workers: int | str = 1,
    mechanism: str = "tracer",
    vertical_mode: str = "surface",
    validate_mosaic_flag: bool = True,
    mosaic_mode: str = "auto",
) -> dict[str, dict]:
    """Generate hourly ICON-ART HERMESv3_GR emissions for one or more unstructured ICON domains."""
    if not domains:
        raise ValueError("At least one --domain '<res>:<suffix>:<grid_path>' is required.")
    if hours < 1:
        raise ValueError(f"Invalid hours={hours}; must be >= 1.")

    species_vars, positive_species, default_conf_name, base_csv_name, spec_filename = (
        _resolve_mechanism_spec(mechanism)
    )
    default_csv_name, vert_desc_filename = _resolve_vertical_spec(
        base_csv_name,
        vertical_mode=vertical_mode,
    )
    repo_root = _repo_root()
    paths = _load_runtime_paths(repo_root, work_dir_override=work_dir)
    runtime_cfg = _load_runtime_config(repo_root)
    hermes_python = Path(os.environ.get("HERMES_PYTHON") or sys.executable)
    hermes_entry = repo_root / "models" / "hermesv3_gr" / "hermesv3_gr" / "hermes.py"
    base_conf = Path(conf) if conf else (repo_root / "conf" / default_conf_name)
    base_csv = Path(cross_table) if cross_table else (repo_root / "conf" / default_csv_name)

    if validate_mosaic_flag:
        from validate_mosaic import validate_mosaic

        m_report = validate_mosaic(
            cross_table=base_csv,
            conf_path=base_conf,
            data_path=paths["data_path"],
            spec_path=repo_root / "data" / "profiles" / "speciation" / spec_filename,
            mosaic_mode=mosaic_mode,
            target_date=start_date,
        )
        if not m_report.passed:
            errs = "; ".join(e for c in m_report.checks for e in c.errors)
            raise RuntimeError(f"Mosaic validation failed for {base_csv} ({m_report.mode}): {errs}")

    start_dt = datetime.strptime(start_date, "%Y-%m-%d")
    end_dt = start_dt + timedelta(hours=hours)
    total_frames = hours + 1

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    sub_env = build_isolated_mpi_env(hermes_python, repo_root)
    mpirun_bin = str(hermes_python.resolve().parent / "mpirun")
    gfas_raw_dir = paths["data_root"] / "CAMS-GFAS"
    gfas_pp_dir = Path(os.path.realpath(paths["data_path"] / "ecmwf" / "gfas"))
    excl_set = {s.strip().lower() for s in (exclude_sectors or []) if s.strip()}

    domain_results: dict[str, dict] = {}
    for res_str, cart_suffix, grid_path in domains:
        if not grid_path.is_file():
            raise FileNotFoundError(f"ICON grid file missing: {grid_path}")
        reg_params = derive_regular_grid_from_icon(grid_path, reg_res_deg=reg_res_deg)
        eff_tasks, eff_cluster = _resolve_ntasks(ntasks, cluster, int(reg_params["n_lon"]), runtime_cfg)

        aux_dir = paths["output_dir"] / "auxiliary_files" / (
            f"ICON_ART_regular_{reg_params['inc_lat']}_{reg_params['inc_lon']}"
            f"_{reg_params['n_lat']}_{reg_params['n_lon']}_{res_str}"
        )
        aux_dir.mkdir(parents=True, exist_ok=True)
        eff_tasks, eff_day_workers, mem_info = resolve_memory_aware_concurrency(
            eff_tasks, day_workers, aux_dir, int(reg_params["n_lon"])
        )
        mpi_prefix = (
            ["srun", "-n", str(eff_tasks), "--hint=nomultithread", "--cpu_bind=core"]
            if os.environ.get("SLURM_JOB_ID")
            else [mpirun_bin, "-np", str(eff_tasks)]
        )
        lock_path = aux_dir / ".hermes_aux.lock"
        manifest_paths: list[Path] = []

        with tempfile.TemporaryDirectory(prefix=f"hermes_icon_{res_str}_") as tmp:
            tmp_dir = Path(tmp)
            print(f"[HERMES-ICON] Acquiring auxiliary lock {lock_path}...", flush=True)
            with open(lock_path, "w", encoding="utf-8") as lock_f:
                fcntl.flock(lock_f.fileno(), fcntl.LOCK_EX)
                (aux_dir / "shapefile").mkdir(parents=True, exist_ok=True)
                (aux_dir / f"shapefiles_n{eff_tasks}").mkdir(parents=True, exist_ok=True)

                if not (aux_dir / "temporal_coords.nc").is_file() or not (aux_dir / "timezones.nc").is_file():
                    init_csv = tmp_dir / "init_cross_table.csv"
                    _write_cold_start_csv(base_csv, init_csv)
                    init_conf = _write_icon_hermes_conf(
                        base_conf,
                        tmp_dir,
                        paths,
                        repo_root,
                        init_csv,
                        start_dt,
                        1,
                        reg_params,
                        grid_path,
                        res_str,
                        cart_suffix,
                        inventory_tag,
                        out_dir,
                        aux_dir,
                        conf_name="hermes_init.conf",
                        first_time=True,
                        speciation_filename=spec_filename,
                        vertical_description_filename=vert_desc_filename,
                    )
                    print(f"[HERMES-ICON] Cold-start auxiliary init in {aux_dir} (1 rank)...", flush=True)
                    subprocess.run(
                        [mpirun_bin, "-np", "1", str(hermes_python), str(hermes_entry), "-c", str(init_conf)],
                        env=sub_env,
                        check=True,
                    )

                print(
                    f"[HERMES-ICON] Running {res_str} ({eff_tasks} ranks, day_workers={eff_day_workers}, "
                    f"cluster={eff_cluster}): start={start_date}, frames={total_frames} (0..{hours}h), "
                    f"reg={reg_params['n_lat']}x{reg_params['n_lon']}@{reg_params['inc_lat']}°, gfas={gfas_mode}",
                    flush=True,
                )

                chunks: list[tuple[int, datetime, int]] = []
                remaining = total_frames
                cursor_dt = start_dt
                day_idx = 0
                while remaining > 0:
                    day_hours = min(24 - cursor_dt.hour, remaining)
                    chunks.append((day_idx, cursor_dt, day_hours))
                    remaining -= day_hours
                    cursor_dt += timedelta(hours=day_hours)
                    day_idx += 1

                # Pre-stage CSVs and configs sequentially to avoid concurrent GFAS download races
                prepared_jobs: list[tuple[int, datetime, int, Path, Path]] = []
                for d_idx, c_dt, d_hours in chunks:
                    day_tmp = tmp_dir / f"day_{d_idx:03d}"
                    day_tmp.mkdir(parents=True, exist_ok=True)
                    ephemeral_csv = _prepare_cross_table(
                        base_csv,
                        day_tmp,
                        c_dt,
                        paths["data_path"],
                        gfas_raw_dir,
                        gfas_pp_dir,
                        gfas_mode,
                        gfas_lookback_days,
                        repo_root,
                        hermes_python,
                        sub_env,
                        exclude_sectors=excl_set,
                    )
                    run_conf = _write_icon_hermes_conf(
                        base_conf,
                        day_tmp,
                        paths,
                        repo_root,
                        ephemeral_csv,
                        c_dt,
                        d_hours,
                        reg_params,
                        grid_path,
                        res_str,
                        cart_suffix,
                        inventory_tag,
                        out_dir,
                        aux_dir,
                        conf_name=f"hermes_day_{d_idx:03d}.conf",
                        first_time=False,
                        speciation_filename=spec_filename,
                        vertical_description_filename=vert_desc_filename,
                    )
                    mpath = out_dir / f"hermes_manifest_{res_str}_{c_dt.strftime('%Y%m%d%H')}.json"
                    prepared_jobs.append((d_idx, c_dt, d_hours, run_conf, mpath))

                def _run_icon_day(job: tuple[int, datetime, int, Path, Path]) -> Path:
                    d_idx, c_dt, d_hours, r_conf, mpath = job
                    print(
                        f"[HERMES-ICON]  - {res_str} chunk {d_idx + 1}/{len(prepared_jobs)}: "
                        f"{c_dt.strftime('%Y-%m-%d %HZ')} ({d_hours}h)...",
                        flush=True,
                    )
                    subprocess.run(
                        mpi_prefix + [str(hermes_python), str(hermes_entry), "-c", str(r_conf)],
                        env=sub_env,
                        check=True,
                    )
                    if not mpath.is_file():
                        raise FileNotFoundError(f"Expected HERMES ICON manifest missing at {mpath}")
                    return mpath

                # Warm up ESMF Weight_Matrix_*_<ntasks>.nc & Weight_Matrix_ICON_*.npz on chunk 0 first
                if mem_info["cold"]:
                    print(f"[HERMES-MemGuard] Acquiring cold weight-build lock {_WEIGHT_BUILD_LOCK_PATH}...", flush=True)
                    with open(_WEIGHT_BUILD_LOCK_PATH, "w", encoding="utf-8") as wb_f:
                        fcntl.flock(wb_f.fileno(), fcntl.LOCK_EX)
                        manifest_paths.append(_run_icon_day(prepared_jobs[0]))
                else:
                    manifest_paths.append(_run_icon_day(prepared_jobs[0]))
                if len(prepared_jobs) > 1:
                    run_workers = min(eff_day_workers, len(prepared_jobs) - 1)
                    if run_workers > 1:
                        with ThreadPoolExecutor(max_workers=run_workers) as pool:
                            manifest_paths.extend(list(pool.map(_run_icon_day, prepared_jobs[1:])))
                    else:
                        for job in prepared_jobs[1:]:
                            manifest_paths.append(_run_icon_day(job))

        symlinks_created = _create_bracket_symlinks(
            out_dir, res_str, cart_suffix, inventory_tag, start_dt, end_dt,
            species_map=species_vars,
        )
        species_summary = validate_icon_emissions(
            out_dir,
            res_str,
            cart_suffix,
            inventory_tag,
            start_dt,
            hours,
            str(reg_params["uuid"]),
            int(reg_params["n_cells"]),
            manifest_paths,
            species_map=species_vars,
            active_positive_species=positive_species,
            vertical_mode=vertical_mode,
        )
        # Consolidate per-day manifests into a single domain summary file
        consolidated = out_dir / f"hermes_emissions_manifest_{res_str}.json"
        with open(consolidated, "w", encoding="utf-8") as cf:
            json.dump(
                {
                    "mechanism": str(mechanism).strip().lower(),
                    "start_date": start_dt.strftime("%Y-%m-%d %H:%M:%S"),
                    "hours": hours,
                    "frames": total_frames,
                    "res_str": res_str,
                    "cart_io_suffix": cart_suffix,
                    "inventory_tag": inventory_tag,
                    "uuid": reg_params["uuid"],
                    "n_cells": reg_params["n_cells"],
                    "symlinks_created": symlinks_created,
                    "species": species_summary,
                },
                cf,
                indent=2,
            )
        for mp in manifest_paths:
            if mp.is_file():
                mp.unlink()

        domain_results[res_str] = {
            "manifest": str(consolidated),
            "n_cells": reg_params["n_cells"],
            "frames": total_frames,
            "symlinks": symlinks_created,
            "species": species_summary,
        }
        print(
            f"[HERMES-ICON] Verified {res_str} ({reg_params['n_cells']} cells, {total_frames}h + {symlinks_created} symlinks)",
            flush=True,
        )
    return domain_results


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate hourly ICON-ART emissions natively via HERMESv3_GR.")
    parser.add_argument("--start-date", required=True, help="Start date YYYY-MM-DD")
    parser.add_argument("--hours", type=int, default=120, help="Forecast horizon in hours (writes hours+1 frames)")
    parser.add_argument(
        "--domain",
        dest="domains",
        action="append",
        required=True,
        help="ICON domain spec '<res_str>:<cart_io_suffix>:<grid_path>' (repeatable)",
    )
    parser.add_argument("--out-dir", type=Path, required=True, help="ICON run directory receiving emissions/<SPEC>/...")
    parser.add_argument("--inventory-tag", default="HERMES", help="Inventory folder/XML tag (default HERMES)")
    parser.add_argument("--reg-res-deg", type=float, default=None, help="Optional regular HERMES source grid spacing [deg]")
    parser.add_argument("--exclude-sectors", default="", help="Comma-separated sectors to deactivate")
    parser.add_argument("--gfas-mode", choices=["nrt_persist", "historical", "off"], default="nrt_persist")
    parser.add_argument("--gfas-lookback-days", type=int, default=5)
    parser.add_argument("--ntasks", type=int, default=4, help="MPI ranks for HERMESv3_GR (default 4)")
    parser.add_argument("--day-workers", default="1", help="Concurrent calendar days ('auto' or int) after chunk-0 warm-up")
    parser.add_argument("--cluster", default=None, help="Cluster profile name in config.yaml")
    parser.add_argument("--conf", type=Path, default=None, help="Base HERMES ICON .conf file")
    parser.add_argument("--cross-table", type=Path, default=None, help="ICON EI configuration CSV")
    parser.add_argument("--work-dir", type=Path, default=None, help="HERMES work dir root override")
    parser.add_argument(
        "--mechanism",
        choices=["tracer", "cb05"],
        default="tracer",
        help="ICON-ART chemical emission mechanism ('tracer'=11 species, 'cb05'=27 species)",
    )
    parser.add_argument(
        "--vertical-mode",
        choices=["surface", "elevated"],
        default="surface",
        help="Vertical emission allocation: 'surface' (1 layer, 2D) or 'elevated' (kemit=8 0-725 m AGL, 3D)",
    )
    parser.add_argument(
        "--no-validate-mosaic",
        dest="validate_mosaic",
        action="store_false",
        default=True,
        help="Skip Phase D multi-inventory mosaic validation before HERMES dispatch",
    )
    parser.add_argument(
        "--mosaic-mode",
        choices=["auto", "operational", "legacy_aqaba_2017"],
        default="auto",
        help="Speciation multiplier enforcement mode for Phase D mosaic validation (default: auto)",
    )
    args = parser.parse_args()

    domains = [parse_domain_spec(s) for s in args.domains]
    excl = [s.strip() for s in args.exclude_sectors.split(",") if s.strip()]
    generate_icon_emissions(
        start_date=args.start_date,
        domains=domains,
        out_dir=args.out_dir,
        hours=args.hours,
        inventory_tag=args.inventory_tag,
        reg_res_deg=args.reg_res_deg,
        exclude_sectors=excl,
        gfas_mode=args.gfas_mode,
        gfas_lookback_days=args.gfas_lookback_days,
        ntasks=args.ntasks,
        cluster=args.cluster,
        conf=args.conf,
        cross_table=args.cross_table,
        work_dir=args.work_dir,
        day_workers=args.day_workers,
        mechanism=args.mechanism,
        vertical_mode=args.vertical_mode,
        validate_mosaic_flag=args.validate_mosaic,
        mosaic_mode=args.mosaic_mode,
    )


if __name__ == "__main__":
    main()
