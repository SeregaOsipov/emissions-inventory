#!/usr/bin/env python
"""
Domain-agnostic CLI wrapper around HERMESv3_GR for WRF-Chem wrfchemi generation.

Derives Lambert Conformal Conic (LCC) grid parameters directly from a WRF geo_em
file, guards cold-start auxiliary initialization, handles NRT CAMS-GFAS fallback
and shipping Feb-29 mapping inside an ephemeral staging workspace, and validates
the output NetCDF before writing atomically to --out-file.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import configparser
import csv
from datetime import date, datetime, timedelta, timezone
import fcntl
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import netCDF4 as nc
import numpy as np
from pyproj import Proj
import yaml


def _repo_root() -> Path:
    return Path(__file__).resolve().parent.parent


def _load_runtime_paths(repo_root: Path, work_dir_override: Path | None = None) -> dict[str, Path]:
    cfg_path = repo_root / "config.yaml"
    cfg = {}
    if cfg_path.is_file():
        with open(cfg_path, "r", encoding="utf-8") as f:
            cfg = yaml.safe_load(f) or {}
    paths_cfg = cfg.get("paths", {})

    work_dir = Path(
        work_dir_override
        or os.environ.get("HERMES_WORK_DIR")
        or paths_cfg.get("hermes_work_dir", "/HDD1/Data/emissions/hermes")
    )
    data_root = Path(
        os.environ.get("EMISSIONS_DATA_ROOT")
        or paths_cfg.get("emissions_data_root", str(work_dir.parent))
    )
    if work_dir_override is not None:
        input_dir = work_dir / "HERMES_IN"
        data_path = work_dir / "datasets"
        output_dir = work_dir / "HERMES_OUT"
    else:
        input_dir = Path(paths_cfg.get("hermes_input_dir", work_dir / "HERMES_IN"))
        data_path = Path(paths_cfg.get("hermes_data_path", work_dir / "datasets"))
        output_dir = Path(paths_cfg.get("hermes_output_dir", work_dir / "HERMES_OUT"))

    return {
        "work_dir": work_dir,
        "data_root": data_root,
        "input_dir": input_dir,
        "data_path": data_path,
        "output_dir": output_dir,
    }


def _load_runtime_config(repo_root: Path) -> dict:
    cfg_path = repo_root / "config.yaml"
    if not cfg_path.is_file():
        return {}
    with open(cfg_path, "r", encoding="utf-8") as f:
        cfg = yaml.safe_load(f) or {}
    return cfg.get("runtime", {}) or {}


_WEIGHT_BUILD_LOCK_PATH = Path("/tmp/hermes_weight_build.lock")


def get_available_memory_gb() -> float:
    """Return available host RAM in GiB from /proc/meminfo (or sysconf fallback)."""
    meminfo = Path("/proc/meminfo")
    if meminfo.is_file():
        for line in meminfo.read_text(encoding="utf-8").splitlines():
            if line.startswith("MemAvailable:"):
                kb = int(line.split()[1])
                return kb / (1024.0 * 1024.0)
    try:
        pages = os.sysconf("SC_PHYS_PAGES")
        page_sz = os.sysconf("SC_PAGE_SIZE")
        return 0.6 * (pages * page_sz) / (1024.0**3)
    except Exception:
        return 64.0


def _shared_weight_cache_has_matrices(aux_dir: Path) -> bool:
    """Return True if the shared geometry-keyed weight cache already holds matrices for `aux_dir`."""
    coords_nc = aux_dir / "temporal_coords.nc"
    if not coords_nc.is_file():
        return False
    try:
        models_root = Path(__file__).resolve().parent.parent / "models" / "hermesv3_gr"
        if str(models_root) not in sys.path:
            sys.path.insert(0, str(models_root))
        from hermesv3_gr.modules.regrid.regrid_conservative import (
            compute_grid_fingerprint,
            resolve_weight_cache_root,
        )

        dst_hash = compute_grid_fingerprint(str(coords_nc), is_sphere=False)
        cache_dir = Path(resolve_weight_cache_root(str(aux_dir))) / dst_hash
        return cache_dir.is_dir() and len(list(cache_dir.glob("Weight_Matrix_*.nc"))) >= 3
    except Exception:
        return False


def has_cold_weight_matrices(aux_dir: Path, ntasks: int) -> bool:
    """Return True if domain ESMF Weight_Matrix files still need building (shared or legacy)."""
    if not aux_dir.is_dir():
        return True
    if (aux_dir / "temporal_coords.nc").is_file():
        return not _shared_weight_cache_has_matrices(aux_dir)
    caseiro_mat = aux_dir / f"Weight_Matrix_caseiro_{ntasks}.nc"
    mats = list(aux_dir.glob(f"Weight_Matrix_*_{ntasks}.nc"))
    return (not caseiro_mat.is_file()) or (len(mats) < 3)


def resolve_memory_aware_concurrency(
    req_tasks: int,
    req_day_workers: int | str,
    aux_dir: Path,
    expected_nx: int,
    *,
    mem_reserve_gb: float = 12.0,
    cold_rank_gb: float = 4.5,
    warm_rank_gb: float = 4.0,
) -> tuple[int, int, dict[str, float | int | bool]]:
    """
    Clamp MPI rank count (`ntasks`) and concurrent day chunks (`day_workers`) using
    live `MemAvailable` so bbox-cropped cold `ESMF.Regrid` (`~4.5 GiB/rank`) and warm runs
    (`~4 GiB/rank`) cannot push the host into OOM when co-existing with other model simulations.
    """
    avail_gb = get_available_memory_gb()
    usable_gb = max(4.0, avail_gb - float(mem_reserve_gb))
    cpu_count = os.cpu_count() or 4

    cold = has_cold_weight_matrices(aux_dir, req_tasks)
    per_rank_gb = float(cold_rank_gb if cold else warm_rank_gb)
    max_tasks_mem = max(1, int(usable_gb // per_rank_gb))
    eff_tasks = max(1, min(int(req_tasks), max(1, expected_nx // 2), max_tasks_mem))
    if eff_tasks != req_tasks:
        cold = has_cold_weight_matrices(aux_dir, eff_tasks)

    max_warm_workers = max(1, int(usable_gb // (eff_tasks * float(warm_rank_gb))))
    max_cpu_workers = max(1, max(1, cpu_count // 2) // eff_tasks)
    safe_max_workers = max(1, min(max_warm_workers, max_cpu_workers))

    if isinstance(req_day_workers, str) and req_day_workers.strip().lower() == "auto":
        eff_day_workers = safe_max_workers
    else:
        eff_day_workers = max(1, min(int(req_day_workers), safe_max_workers))

    est_cold_gb = eff_tasks * (float(cold_rank_gb) if cold else float(warm_rank_gb))
    est_warm_gb = eff_tasks * eff_day_workers * float(warm_rank_gb)
    info: dict[str, float | int | bool] = {
        "avail_gb": round(avail_gb, 1),
        "usable_gb": round(usable_gb, 1),
        "cold": cold,
        "eff_tasks": eff_tasks,
        "eff_day_workers": eff_day_workers,
        "safe_max_workers": safe_max_workers,
        "est_cold_gb": round(est_cold_gb, 1),
        "est_warm_gb": round(est_warm_gb, 1),
    }
    print(
        f"[HERMES-MemGuard] MemAvailable={info['avail_gb']} GiB (usable={info['usable_gb']} GiB), "
        f"cold={cold} -> ntasks={eff_tasks}, day_workers={eff_day_workers} "
        f"(est peak cold={info['est_cold_gb']} GiB, warm_parallel={info['est_warm_gb']} GiB)",
        flush=True,
    )
    return eff_tasks, eff_day_workers, info


def _resolve_ntasks(
    ntasks: int | None,
    cluster: str | None,
    expected_nx: int,
    runtime_cfg: dict,
) -> tuple[int, str]:
    eff_cluster = str(
        cluster
        or os.environ.get("HERMES_CLUSTER")
        or runtime_cfg.get("default_cluster")
        or "local_workstation"
    )
    clusters_cfg = runtime_cfg.get("clusters", {}) or {}
    cluster_ntasks = (clusters_cfg.get(eff_cluster) or {}).get("ntasks")
    env_tasks = (
        os.environ.get("HERMES_NTASKS")
        or os.environ.get("NTASKS")
        or os.environ.get("SLURM_NTASKS")
    )
    if ntasks is not None:
        req_tasks = int(ntasks)
    elif env_tasks:
        req_tasks = int(env_tasks)
    elif cluster_ntasks is not None:
        req_tasks = int(cluster_ntasks)
    else:
        req_tasks = 6
    eff_tasks = max(1, min(req_tasks, expected_nx // 2))
    return eff_tasks, eff_cluster


def derive_lcc_from_geo_em(geo_em_path: Path) -> dict[str, float | int | str]:
    """Computes HERMESv3 LccGrid parameters matching a WRF geo_em NetCDF grid."""
    with nc.Dataset(geo_em_path, "r") as ds:
        map_proj = getattr(ds, "MAP_PROJ", 1)
        if int(map_proj) != 1:
            raise ValueError(f"{geo_em_path} uses MAP_PROJ={map_proj}; only Lambert Conformal (1) is supported.")
        lat_1 = float(ds.TRUELAT1)
        lat_2 = float(ds.TRUELAT2)
        lon_0 = float(ds.STAND_LON)
        dx = float(ds.DX)
        dy = float(ds.DY)
        nx = int(ds.dimensions["west_east"].size)
        ny = int(ds.dimensions["south_north"].size)
        xlat00 = float(ds.variables["XLAT_M"][0, 0, 0])
        xlon00 = float(ds.variables["XLONG_M"][0, 0, 0])

    proj = Proj(
        proj="lcc",
        ellps="WGS84",
        R=6370000.0,
        a=6370000.0,
        lat_1=lat_1,
        lat_2=lat_2,
        lon_0=lon_0,
        lat_0=lat_1,
        to_meter=1,
        x_0=0,
        y_0=0,
        k_0=1.0,
    )
    xc0, yc0 = proj(xlon00, xlat00)
    return {
        "domain_type": "lcc",
        "lat_1": lat_1,
        "lat_2": lat_2,
        "lon_0": lon_0,
        "lat_0": lat_1,
        "nx": nx,
        "ny": ny,
        "inc_x": dx,
        "inc_y": dy,
        "x_0": xc0 - dx / 2.0,
        "y_0": yc0 - dy / 2.0,
    }


def build_isolated_mpi_env(hermes_python: Path, repo_root: Path) -> dict[str, str]:
    """Constructs a subprocess environment isolated from Intel oneAPI MPI and parent conda env vars."""
    _leaked_exact = {
        "CONDA_PREFIX_1",
        "CONDA_PROMPT_MODIFIER",
        "ESMFMKFILE",
        "PROJ_DATA",
        "PROJ_LIB",
        "GDAL_DATA",
        "GDAL_DRIVER_PATH",
        "UDUNITS2_XML_PATH",
    }
    env = {
        k: v
        for k, v in os.environ.items()
        if not k.startswith("I_MPI_") and not k.startswith("_CONDA_SET_") and k not in _leaked_exact
    }
    hermes_env_dir = hermes_python.resolve().parent.parent
    hermes_bin = str(hermes_env_dir / "bin")
    hermes_lib = str(hermes_env_dir / "lib")

    def _clean_path(raw: str, prepend: str) -> str:
        parts = [p for p in raw.split(os.pathsep) if p and "oneapi" not in p.lower() and p != prepend]
        return os.pathsep.join([prepend] + parts)

    env["CONDA_PREFIX"] = str(hermes_env_dir)
    env["CONDA_DEFAULT_ENV"] = hermes_env_dir.name
    esmf_mk = hermes_env_dir / "lib" / "esmf.mk"
    if esmf_mk.is_file():
        env["ESMFMKFILE"] = str(esmf_mk)
    proj_dir = hermes_env_dir / "share" / "proj"
    if proj_dir.is_dir():
        env["PROJ_DATA"] = str(proj_dir)
        env["PROJ_LIB"] = str(proj_dir)
    gdal_dir = hermes_env_dir / "share" / "gdal"
    if gdal_dir.is_dir():
        env["GDAL_DATA"] = str(gdal_dir)
    udunits_xml = hermes_env_dir / "share" / "udunits" / "udunits2.xml"
    if udunits_xml.is_file():
        env["UDUNITS2_XML_PATH"] = str(udunits_xml)

    env["PATH"] = _clean_path(env.get("PATH", ""), hermes_bin)
    env["LD_LIBRARY_PATH"] = _clean_path(env.get("LD_LIBRARY_PATH", ""), hermes_lib)
    env["PYTHONPATH"] = f"{repo_root}{os.pathsep}{repo_root / 'models' / 'hermesv3_gr'}"
    return env


def _ensure_gfas_day(
    cand_dt: datetime,
    gfas_raw_dir: Path,
    gfas_pp_dir: Path,
    repo_root: Path,
    hermes_python: Path,
    sub_env: dict[str, str],
    allow_download: bool = True,
) -> Path | None:
    compact = cand_dt.strftime("%Y%m%d")
    iso = cand_dt.strftime("%Y-%m-%d")
    nc_file = gfas_pp_dir / "daily_mean" / "multivar" / f"ga_{compact}.nc"
    if nc_file.is_file() and nc_file.stat().st_size > 0:
        return nc_file

    grb_file = gfas_raw_dir / f"ga_{compact}.grb"
    if not grb_file.is_file() or grb_file.stat().st_size == 0:
        if not allow_download:
            return None
        try:
            gfas_raw_dir.mkdir(parents=True, exist_ok=True)
            subprocess.run(
                [
                    str(hermes_python),
                    str(repo_root / "downloading" / "download_CAMS_GFAS.py"),
                    "--start_date", iso,
                    "--end_date", iso,
                    "--output_dir", str(gfas_raw_dir),
                    "--workers", "1",
                    "--chunk_days", "1",
                ],
                env=sub_env,
                check=True,
                timeout=600,
            )
        except Exception as exc:
            print(f"[HERMES-CLI] GFAS ADS fetch skipped/unavailable for {iso}: {exc}", flush=True)
            return None

    if not grb_file.is_file() or grb_file.stat().st_size == 0:
        return None

    try:
        gfas_pp_dir.mkdir(parents=True, exist_ok=True)
        subprocess.run(
            [
                str(hermes_python),
                str(repo_root / "preproc" / "gfas12_preproc.py"),
                "--in_file_path", str(grb_file),
                "--output_folder_path", str(gfas_pp_dir),
            ],
            env=sub_env,
            check=True,
            timeout=300,
        )
    except Exception as exc:
        print(f"[HERMES-CLI] GFAS preprocessing failed for {iso}: {exc}", flush=True)
        return None

    if nc_file.is_file() and nc_file.stat().st_size > 0:
        return nc_file
    return None


def _resolve_gfas_nrt(
    start_dt: datetime,
    gfas_mode: str,
    gfas_lookback_days: int,
    gfas_raw_dir: Path,
    gfas_pp_dir: Path,
    repo_root: Path,
    hermes_python: Path,
    sub_env: dict[str, str],
) -> tuple[datetime | None, Path | None]:
    if gfas_mode == "off":
        return None, None
    if gfas_mode == "historical":
        nc_file = _ensure_gfas_day(
            start_dt, gfas_raw_dir, gfas_pp_dir, repo_root, hermes_python, sub_env, allow_download=True
        )
        if nc_file is None:
            raise FileNotFoundError(f"Missing GFASv12 file for historical date {start_dt.strftime('%Y-%m-%d')}")
        return start_dt, nc_file

    utc_today = datetime.now(timezone.utc).replace(hour=0, minute=0, second=0, microsecond=0, tzinfo=None)
    anchor_dt = min(start_dt, utc_today - timedelta(days=1)) if start_dt >= utc_today else start_dt
    candidates = [anchor_dt - timedelta(days=i) for i in range(max(1, gfas_lookback_days + 1))]

    # First check locally preprocessed or GRIB files before hitting ADS network
    for cand in candidates:
        nc_local = _ensure_gfas_day(cand, gfas_raw_dir, gfas_pp_dir, repo_root, hermes_python, sub_env, allow_download=False)
        if nc_local is not None:
            return cand, nc_local

    for cand in candidates:
        nc_remote = _ensure_gfas_day(cand, gfas_raw_dir, gfas_pp_dir, repo_root, hermes_python, sub_env, allow_download=True)
        if nc_remote is not None:
            return cand, nc_remote

    raise RuntimeError(
        f"Unable to obtain any CAMS-GFAS file within lookback window "
        f"{candidates[-1].strftime('%Y-%m-%d')}..{candidates[0].strftime('%Y-%m-%d')}"
    )


def _prepare_cross_table(
    src_cross_table: Path,
    tmp_dir: Path,
    start_dt: datetime,
    data_path: Path,
    gfas_raw_dir: Path,
    gfas_pp_dir: Path,
    gfas_mode: str,
    gfas_lookback_days: int,
    repo_root: Path,
    hermes_python: Path,
    sub_env: dict[str, str],
    exclude_sectors: set[str] | None = None,
) -> Path:
    with open(src_cross_table, "r", encoding="utf-8", newline="") as f:
        rows = list(csv.reader(f, delimiter=";"))

    if not rows:
        raise ValueError(f"Empty cross_table CSV: {src_cross_table}")

    header = rows[0]
    col_idx = {name: i for i, name in enumerate(header)}
    start_compact = start_dt.strftime("%Y%m%d")
    is_feb29 = start_dt.month == 2 and start_dt.day == 29

    chosen_gfas_dt, chosen_gfas_nc = _resolve_gfas_nrt(
        start_dt, gfas_mode, gfas_lookback_days, gfas_raw_dir, gfas_pp_dir, repo_root, hermes_python, sub_env
    )
    gfas_stage_dir = tmp_dir / "gfas_stage" / "daily_mean"
    if chosen_gfas_nc is not None and chosen_gfas_dt != start_dt:
        mv_dir = gfas_stage_dir / "multivar"
        mv_dir.mkdir(parents=True, exist_ok=True)
        stage_link = mv_dir / f"ga_{start_compact}.nc"
        if stage_link.is_symlink() or stage_link.exists():
            stage_link.unlink()
        stage_link.symlink_to(chosen_gfas_nc)
        print(
            f"[HERMES-CLI] GFASv12 NRT persist: {start_dt.strftime('%Y-%m-%d')} -> "
            f"{chosen_gfas_nc.name}",
            flush=True,
        )

    ship_stage_dir = tmp_dir / "ship_stage" / "daily_mean"
    excl = {s.strip().lower() for s in (exclude_sectors or set()) if s.strip()}
    for r in rows[1:]:
        if len(r) < len(header):
            continue
        ei = r[col_idx["ei"]]
        sector_val = str(r[col_idx["sector"]]).strip().lower()
        active = str(r[col_idx["active"]]).strip() == "1"
        if not active:
            continue
        if excl and (sector_val in excl or f"{ei.lower()}:{sector_val}" in excl):
            r[col_idx["active"]] = "0"
            continue

        if ei.startswith("GFAS"):
            if gfas_mode == "off":
                r[col_idx["active"]] = "0"
            elif chosen_gfas_nc is not None and chosen_gfas_dt != start_dt:
                r[col_idx["path"]] = str(gfas_stage_dir)
            continue

        if r[col_idx["frequency"]] == "daily" and r[col_idx["source_type"]] == "area":
            ref_year = str(r[col_idx["ref_year"]]).strip()
            raw_path = r[col_idx["path"]].replace("<data_path>", str(data_path))
            pols = [p.strip() for p in r[col_idx["pollutants"]].split(",") if p.strip()]
            mmdd = start_dt.strftime("%m%d")

            if is_feb29:
                for pol in pols:
                    src_f = Path(raw_path) / pol / f"{pol}_{ref_year}0228.nc"
                    if not src_f.is_file():
                        raise FileNotFoundError(f"Missing daily area input {src_f} for Feb-29 mapping")
                    dst_dir = ship_stage_dir / pol
                    dst_dir.mkdir(parents=True, exist_ok=True)
                    dst_f = dst_dir / f"{pol}_{ref_year}0229.nc"
                    if not dst_f.exists():
                        dst_f.symlink_to(src_f)
                r[col_idx["path"]] = str(ship_stage_dir)
            else:
                missing = [
                    str(Path(raw_path) / pol / f"{pol}_{ref_year}{mmdd}.nc")
                    for pol in pols
                    if not (Path(raw_path) / pol / f"{pol}_{ref_year}{mmdd}.nc").is_file()
                ]
                if missing:
                    raise FileNotFoundError(
                        f"Missing {len(missing)} daily {ei} file(s) for {ref_year}{mmdd}: {missing[:3]}"
                    )

    ephemeral_csv = tmp_dir / "EI_configuration.csv"
    with open(ephemeral_csv, "w", encoding="utf-8", newline="") as f:
        csv.writer(f, delimiter=";").writerows(rows)
    return ephemeral_csv


def _read_hermes_conf(conf_path: Path) -> configparser.ConfigParser:
    """Parse HERMES INI `.conf` flatly (handling 4-space indented block style in `[DOMAIN]`)."""
    cp = configparser.ConfigParser(inline_comment_prefixes=("#", ";"), interpolation=None)
    cp.optionxform = str
    dedented = "\n".join(line.lstrip() for line in conf_path.read_text(encoding="utf-8").splitlines())
    cp.read_string(dedented)
    return cp


_GEO_GLOBAL_ATTR_KEYS: tuple[str, ...] = (
    "MMINLU",
    "NUM_LAND_CAT",
    "ISWATER",
    "ISLAKE",
    "ISICE",
    "ISURBAN",
    "ISOILWATER",
    "CEN_LAT",
    "CEN_LON",
    "TRUELAT1",
    "TRUELAT2",
    "MOAD_CEN_LAT",
    "STAND_LON",
    "POLE_LAT",
    "POLE_LON",
    "MAP_PROJ",
    "DX",
    "DY",
    "GRID_ID",
    "PARENT_ID",
    "I_PARENT_START",
    "J_PARENT_START",
    "PARENT_GRID_RATIO",
)


def _extract_geo_global_attributes(geo_em_path: Path) -> dict[str, object]:
    """Read domain/landuse global attributes from a WRF geo_em NetCDF preserving types."""
    attrs: dict[str, object] = {}
    with nc.Dataset(geo_em_path, "r") as ds:
        for key in _GEO_GLOBAL_ATTR_KEYS:
            if key not in ds.ncattrs():
                continue
            val = ds.getncattr(key)
            if key == "MMINLU":
                attrs[key] = str(val).strip()
            elif isinstance(val, (np.floating, float)):
                attrs[key] = np.float32(val)
            elif isinstance(val, (np.integer, int)):
                attrs[key] = np.int32(val)
            else:
                attrs[key] = val
    return attrs


def _write_geo_global_attributes_csv(
    geo_em_path: Path,
    base_csv: Path | None,
    dst_csv: Path,
) -> Path:
    """Create a domain-specific HERMES global_attributes.csv overridden with geo_em attributes."""
    geo_attrs = _extract_geo_global_attributes(geo_em_path)
    rows: list[list[str]] = []
    seen: set[str] = set()
    if base_csv is not None and base_csv.is_file():
        with open(base_csv, "r", encoding="utf-8", newline="") as f:
            reader = list(csv.reader(f))
        if reader:
            rows.append(reader[0])
            for r in reader[1:]:
                if not r:
                    continue
                k = r[0].strip()
                seen.add(k)
                if k in geo_attrs:
                    rows.append([k, str(geo_attrs[k])])
                else:
                    rows.append(r)
    if not rows:
        rows.append(["attribute", "value"])
    for k, v in geo_attrs.items():
        if k not in seen:
            rows.append([k, str(v)])
    dst_csv.parent.mkdir(parents=True, exist_ok=True)
    with open(dst_csv, "w", encoding="utf-8", newline="") as f:
        csv.writer(f).writerows(rows)
    return dst_csv


def sync_wrfchemi_geo_attributes(nc_path: Path, geo_em_path: Path) -> None:
    """Overwrite WRF-Chem global domain/landuse attributes in nc_path from geo_em_path."""
    geo_attrs = _extract_geo_global_attributes(geo_em_path)
    if not geo_attrs:
        return
    with nc.Dataset(nc_path, "r+") as ds:
        for k, v in geo_attrs.items():
            ds.setncattr(k, v)


def _write_run_conf(
    base_conf: Path,
    tmp_dir: Path,
    paths: dict[str, Path],
    cross_table: Path,
    start_dt: datetime,
    step_count: int,
    lcc_params: dict[str, float | int | str] | None,
    conf_name: str = "hermes_run.conf",
    out_sub: str = "out",
    timestep_type: str = "daily",
    vertical_desc_path: Path | None = None,
    aux_suffix: str = "",
    output_attributes_path: Path | None = None,
) -> tuple[Path, Path]:
    cp = _read_hermes_conf(base_conf)

    out_dir = tmp_dir / out_sub
    (out_dir / "logs").mkdir(parents=True, exist_ok=True)

    cp["GENERAL"]["input_dir"] = str(paths["input_dir"])
    cp["GENERAL"]["data_path"] = str(paths["data_path"])
    cp["GENERAL"]["output_dir"] = str(out_dir)
    if output_attributes_path is not None:
        cp["GENERAL"]["output_attributes"] = str(output_attributes_path)
    cp["GENERAL"]["output_name"] = "HERMESv3_<date>.nc"
    cp["GENERAL"]["start_date"] = start_dt.strftime("%Y/%m/%d %H:%M:%S")
    if "end_date" in cp["GENERAL"]:
        del cp["GENERAL"]["end_date"]
    cp["GENERAL"]["output_timestep_type"] = timestep_type
    cp["GENERAL"]["output_timestep_num"] = str(step_count)
    cp["GENERAL"]["output_timestep_freq"] = "1"
    cp["GENERAL"]["first_time"] = "0"
    cp["GENERAL"]["erase_auxiliary_files"] = "0"

    if vertical_desc_path is not None:
        cp["DOMAIN"]["vertical_description"] = str(vertical_desc_path)

    if lcc_params is not None:
        cp["DOMAIN"]["domain_type"] = "lcc"
        for k in ("lat_1", "lat_2", "lon_0", "lat_0", "nx", "ny", "inc_x", "inc_y", "x_0", "y_0"):
            cp["DOMAIN"][k] = str(lcc_params[k])
        aux_rel = f"WRF_CHEM_<domain_type>_<resolution>_{lcc_params['nx']}_{lcc_params['ny']}{aux_suffix}"
        cp["DOMAIN"]["auxiliary_files_path"] = str(paths["output_dir"] / "auxiliary_files" / aux_rel)
        aux_dir = paths["output_dir"] / "auxiliary_files" / (
            f"WRF_CHEM_lcc_{float(lcc_params['inc_x'])}_{float(lcc_params['inc_y'])}"
            f"_{lcc_params['nx']}_{lcc_params['ny']}{aux_suffix}"
        )
    else:
        inc_x = float(cp["DOMAIN"]["inc_x"])
        inc_y = float(cp["DOMAIN"]["inc_y"])
        aux_raw = cp["DOMAIN"]["auxiliary_files_path"]
        aux_dir = Path(
            aux_raw.replace("<domain_type>", cp["DOMAIN"]["domain_type"]).replace("<resolution>", f"{inc_x}_{inc_y}")
            + aux_suffix
        )
        cp["DOMAIN"]["auxiliary_files_path"] = str(aux_dir)

    cp["EMISSION_INVENTORY_CONFIGURATION"]["cross_table"] = str(cross_table)

    conf_path = tmp_dir / conf_name
    with open(conf_path, "w", encoding="utf-8") as f:
        cp.write(f)
    return conf_path, aux_dir


def _write_cold_start_csv(base_csv: Path, dst_csv: Path) -> None:
    """Writes header + first active yearly point-source row with temporal profiles for --first_time True."""
    with open(base_csv, "r", encoding="utf-8", newline="") as f:
        rows = list(csv.reader(f, delimiter=";"))
    if not rows:
        raise ValueError(f"Empty cross_table CSV: {base_csv}")
    header = rows[0]
    col_idx = {name: i for i, name in enumerate(header)}
    selected = [header]
    for r in rows[1:]:
        if len(r) < len(header):
            continue
        if (
            r[col_idx["active"]].strip() == "1"
            and r[col_idx["source_type"]].strip() == "point"
            and r[col_idx["frequency"]].strip() == "yearly"
            and any(r[col_idx[k]].strip() for k in ("p_month", "p_week", "p_day", "p_hour"))
        ):
            selected.append(r)
            break
    with open(dst_csv, "w", encoding="utf-8", newline="") as f:
        csv.writer(f, delimiter=";").writerows(selected)


def validate_hermes_output(
    nc_path: Path,
    expected_nx: int,
    expected_ny: int,
    expected_steps: int,
    expected_kemit: int | None = None,
    expected_mminlu: str | None = None,
    expected_cen_lat: float | None = None,
) -> None:
    """Checks grid dimensions, timestep count, z-levels, geo_em metadata, species count, and finite values."""
    with nc.Dataset(nc_path, "r") as ds:
        nx = int(ds.dimensions["west_east"].size)
        ny = int(ds.dimensions["south_north"].size)
        nt = int(ds.dimensions["Time"].size)
        nz = int(ds.dimensions["emissions_zdim"].size)
        if nx != expected_nx or ny != expected_ny:
            raise ValueError(f"{nc_path}: grid mismatch ({nx}x{ny} != {expected_nx}x{expected_ny})")
        if nt != expected_steps:
            raise ValueError(f"{nc_path}: Time length {nt} != {expected_steps}")
        if expected_kemit is not None and nz != expected_kemit:
            raise ValueError(f"{nc_path}: emissions_zdim {nz} != {expected_kemit}")
        if expected_mminlu is not None:
            got_mminlu = str(getattr(ds, "MMINLU", "")).strip()
            if got_mminlu != expected_mminlu.strip():
                raise ValueError(f"{nc_path}: MMINLU={got_mminlu!r} != expected {expected_mminlu.strip()!r}")
        if expected_cen_lat is not None:
            got_cen_lat = getattr(ds, "CEN_LAT", None)
            if got_cen_lat is None or abs(float(got_cen_lat) - float(expected_cen_lat)) > 0.5:
                raise ValueError(f"{nc_path}: CEN_LAT={got_cen_lat!r} != expected {expected_cen_lat!r}")
        e_vars = [v for v in ds.variables if v.startswith("E_")]
        if len(e_vars) < 30:
            raise ValueError(f"{nc_path}: expected >=30 E_* variables, found {len(e_vars)}")
        for chk_var in ("E_CO", "E_NO", "E_SO2"):
            if chk_var not in ds.variables:
                raise ValueError(f"{nc_path}: missing required species {chk_var}")
            arr = np.asarray(ds.variables[chk_var][:])
            if not np.all(np.isfinite(arr)):
                raise ValueError(f"{nc_path}: NaN/Inf detected in {chk_var}")
            if np.any(arr < -1e-12):
                raise ValueError(f"{nc_path}: negative emissions detected in {chk_var} (min={arr.min()})")


def _concat_hermes_netcdfs(part_paths: list[Path], dst_path: Path, start_dt: datetime) -> None:
    """Concatenate per-day HERMES NetCDFs along UNLIMITED Time with fast zlib=1+shuffle compression."""
    if not part_paths:
        raise ValueError("No HERMES output files to concatenate")

    with nc.Dataset(part_paths[0], "r") as src0, nc.Dataset(dst_path, "w", format="NETCDF4") as dst:
        for attr in src0.ncattrs():
            dst.setncattr(attr, src0.getncattr(attr))
        dst.setncattr("START_DATE", start_dt.strftime("%Y-%m-%d_%H:%M:%S"))
        dst.setncattr("JULYR", np.int32(start_dt.year))
        dst.setncattr("JULDAY", np.int32(start_dt.strftime("%j")))
        dst.setncattr("GMT", np.float32(start_dt.hour))

        for dim_name, dim in src0.dimensions.items():
            dst.createDimension(dim_name, None if dim_name == "Time" else len(dim))

        nx = int(src0.dimensions["west_east"].size)
        ny = int(src0.dimensions["south_north"].size)
        nz = int(src0.dimensions["emissions_zdim"].size)

        dst_vars = {}
        for var_name, src_var in src0.variables.items():
            is_4d = len(src_var.dimensions) == 4 and src_var.dimensions[0] == "Time"
            chunks = (1, nz, ny, nx) if is_4d else None
            fill_val = src_var.getncattr("_FillValue") if "_FillValue" in src_var.ncattrs() else None
            dv = dst.createVariable(
                var_name,
                src_var.dtype,
                src_var.dimensions,
                zlib=is_4d,
                complevel=1 if is_4d else 0,
                shuffle=is_4d,
                chunksizes=chunks,
                fill_value=fill_val,
            )
            for attr in src_var.ncattrs():
                if attr != "_FillValue":
                    dv.setncattr(attr, src_var.getncattr(attr))
            dst_vars[var_name] = dv
            if not src_var.dimensions or src_var.dimensions[0] != "Time":
                dv[:] = src_var[:]

        t_cursor = 0
        for p_idx, part in enumerate(part_paths):
            with nc.Dataset(part, "r") as src:
                nt_part = int(src.dimensions["Time"].size)
                for var_name, src_var in src.variables.items():
                    if src_var.dimensions and src_var.dimensions[0] == "Time":
                        dst_vars[var_name][t_cursor:t_cursor + nt_part, ...] = src_var[:]
                t_cursor += nt_part


def _resolve_vertical_config(
    vertical_mode: str,
    paths: dict[str, Path],
    repo_root: Path,
    explicit_cross_table: Path | None,
) -> tuple[Path, Path | None, int | None, str]:
    mode = vertical_mode.strip().lower()
    if mode not in ("surface", "elevated"):
        raise ValueError(f"Unsupported vertical_mode={vertical_mode!r}; expected 'surface' or 'elevated'")
    if mode == "surface":
        base_csv = Path(explicit_cross_table) if explicit_cross_table else (repo_root / "conf" / "EI_configuration_WRF_Chem_2023.csv")
        return base_csv, None, None, ""

    base_csv = Path(explicit_cross_table) if explicit_cross_table else (
        repo_root / "conf" / "EI_configuration_WRF_Chem_2023_elevated.csv"
    )
    in_vdesc = paths["input_dir"] / "data" / "profiles" / "vertical" / "WRF_50lev_kemit8_vertical_description.csv"
    repo_vdesc = repo_root / "conf" / "vertical" / "WRF_50lev_kemit8_vertical_description.csv"
    vdesc = in_vdesc if in_vdesc.is_file() else repo_vdesc
    if not vdesc.is_file():
        raise FileNotFoundError(f"Elevated vertical description missing at {in_vdesc} and {repo_vdesc}")
    return base_csv, vdesc, 8, "_k8"


def generate_wrfchemi(
    start_date: str,
    days: int | None = None,
    end_date: str | None = None,
    geo_em: Path | None = None,
    conf: Path | None = None,
    cross_table: Path | None = None,
    out_file: Path | None = None,
    domain_tag: str | None = None,
    ntasks: int | None = None,
    cluster: str | None = None,
    gfas_mode: str = "nrt_persist",
    gfas_lookback_days: int = 5,
    work_dir: Path | None = None,
    timestep_type: str = "daily",
    hours: int | None = None,
    vertical_mode: str = "surface",
    exclude_sectors: list[str] | tuple[str, ...] | None = None,
    day_workers: int | str = 1,
    validate_mosaic_flag: bool = True,
    mosaic_mode: str = "auto",
) -> Path:
    repo_root = _repo_root()
    paths = _load_runtime_paths(repo_root, work_dir_override=work_dir)
    runtime_cfg = _load_runtime_config(repo_root)
    hermes_python = Path(os.environ.get("HERMES_PYTHON") or sys.executable)
    hermes_entry = repo_root / "models" / "hermesv3_gr" / "hermesv3_gr" / "hermes.py"
    base_conf = Path(conf) if conf else (repo_root / "conf" / "hermes_2023.conf")

    ts_type = timestep_type.strip().lower()
    if ts_type not in ("daily", "hourly"):
        raise ValueError(f"Unsupported timestep_type={timestep_type!r}; expected 'daily' or 'hourly'")

    base_csv, vertical_desc_path, expected_kemit, aux_suffix = _resolve_vertical_config(
        vertical_mode, paths, repo_root, cross_table
    )
    if validate_mosaic_flag:
        from validate_mosaic import validate_mosaic

        m_report = validate_mosaic(
            cross_table=base_csv,
            conf_path=base_conf,
            data_path=paths["data_path"],
            vertical_profile_path=repo_root / "data" / "profiles" / "vertical" / "Vertical_profile.csv",
            mosaic_mode=mosaic_mode,
            target_date=start_date,
        )
        if not m_report.passed:
            errs = "; ".join(e for c in m_report.checks for e in c.errors)
            raise RuntimeError(f"Mosaic validation failed for {base_csv} ({m_report.mode}): {errs}")

    start_dt = datetime.strptime(start_date, "%Y-%m-%d")
    if end_date is not None:
        end_dt = datetime.strptime(end_date, "%Y-%m-%d")
        num_days = (end_dt - start_dt).days + 1
    elif days is not None:
        num_days = int(days)
    else:
        num_days = 1
    if num_days < 1:
        raise ValueError(f"Invalid step count num_days={num_days}")

    if ts_type == "hourly":
        total_hours = int(hours) if hours is not None else (num_days * 24)
        if total_hours < 1:
            raise ValueError(f"Invalid hourly step count hours={total_hours}")
        expected_steps = total_hours
    else:
        expected_steps = num_days

    lcc_params = derive_lcc_from_geo_em(Path(geo_em)) if geo_em is not None else None
    if lcc_params is not None:
        expected_nx = int(lcc_params["nx"])
        expected_ny = int(lcc_params["ny"])
    else:
        cp_tmp = _read_hermes_conf(base_conf)
        expected_nx = int(float(cp_tmp["DOMAIN"]["nx"]))
        expected_ny = int(float(cp_tmp["DOMAIN"]["ny"]))

    eff_tasks, eff_cluster = _resolve_ntasks(ntasks, cluster, expected_nx, runtime_cfg)

    tag = domain_tag or (Path(geo_em).stem.replace(".", "_") if geo_em else "custom")
    target_out = Path(out_file) if out_file else (
        paths["output_dir"] / f"HERMESv3_radm2_madesorgam_{start_dt.strftime('%Y%m%d')}_{tag}.nc"
    )
    target_out.parent.mkdir(parents=True, exist_ok=True)

    sub_env = build_isolated_mpi_env(hermes_python, repo_root)
    mpirun_bin = str(hermes_python.resolve().parent / "mpirun")
    gfas_raw_dir = paths["data_root"] / "CAMS-GFAS"
    gfas_pp_dir = Path(os.path.realpath(paths["data_path"] / "ecmwf" / "gfas"))
    excl_set = {s.strip().lower() for s in (exclude_sectors or []) if s.strip()}

    expected_mminlu: str | None = None
    expected_cen_lat: float | None = None
    if geo_em is not None:
        geo_attrs = _extract_geo_global_attributes(Path(geo_em))
        if "MMINLU" in geo_attrs:
            expected_mminlu = str(geo_attrs["MMINLU"])
        if "CEN_LAT" in geo_attrs:
            expected_cen_lat = float(geo_attrs["CEN_LAT"])

    with tempfile.TemporaryDirectory(prefix="hermes_cli_") as tmp:
        tmp_dir = Path(tmp)
        geo_attr_csv: Path | None = None
        if geo_em is not None:
            geo_attr_csv = _write_geo_global_attributes_csv(
                Path(geo_em),
                paths["input_dir"] / "data" / "global_attributes.csv",
                tmp_dir / "global_attributes_geo.csv",
            )
        _, aux_dir = _write_run_conf(
            base_conf,
            tmp_dir,
            paths,
            base_csv,
            start_dt,
            1,
            lcc_params,
            conf_name="hermes_probe.conf",
            timestep_type=ts_type,
            vertical_desc_path=vertical_desc_path,
            aux_suffix=aux_suffix,
            output_attributes_path=geo_attr_csv,
        )
        aux_dir.mkdir(parents=True, exist_ok=True)
        eff_tasks, eff_day_workers, mem_info = resolve_memory_aware_concurrency(
            eff_tasks, day_workers, aux_dir, expected_nx
        )
        lock_path = aux_dir / ".hermes_aux.lock"
        print(f"[HERMES-CLI] Acquiring domain auxiliary lock {lock_path}...", flush=True)
        with open(lock_path, "w", encoding="utf-8") as lock_f:
            fcntl.flock(lock_f.fileno(), fcntl.LOCK_EX)
            (aux_dir / "shapefile").mkdir(parents=True, exist_ok=True)
            (aux_dir / f"shapefiles_n{eff_tasks}").mkdir(parents=True, exist_ok=True)

            # Avoid first-run temporal_coords.nc / timezones.nc MPI barrier race when aux_dir is fresh;
            # keep one yearly point row so --first_time True creates both without unused Weight_Matrix_*_1.nc builds.
            if not (aux_dir / "temporal_coords.nc").is_file() or not (aux_dir / "timezones.nc").is_file():
                init_csv = tmp_dir / "init_cross_table.csv"
                _write_cold_start_csv(base_csv, init_csv)
                init_conf, _ = _write_run_conf(
                    base_conf,
                    tmp_dir,
                    paths,
                    init_csv,
                    start_dt,
                    1,
                    lcc_params,
                    conf_name="hermes_init.conf",
                    out_sub="init_out",
                    timestep_type=ts_type,
                    vertical_desc_path=vertical_desc_path,
                    aux_suffix=aux_suffix,
                    output_attributes_path=geo_attr_csv,
                )
                print(f"[HERMES-CLI] Initializing cold-start auxiliary grid files in {aux_dir} (1 rank)...", flush=True)
                subprocess.run(
                    [mpirun_bin, "-np", "1", str(hermes_python), str(hermes_entry), "-c", str(init_conf), "--first_time", "True"],
                    env=sub_env,
                    check=True,
                )

            if os.environ.get("SLURM_JOB_ID"):
                mpi_prefix = ["srun", "-n", str(eff_tasks), "--hint=nomultithread", "--cpu_bind=core"]
            else:
                mpi_prefix = [mpirun_bin, "-np", str(eff_tasks)]

            if ts_type == "daily":
                # Per-day execution prevents daily/monthly inputs (CAMS-GLOB-SHIP, GFAS, OMI-HTAP)
                # from staying frozen at start_date when num_days > 1.
                chunks = [
                    (
                        i,
                        start_dt + timedelta(days=i),
                        1,
                        f"HERMESv3_{(start_dt + timedelta(days=i)).strftime('%Y%m%d')}.nc",
                    )
                    for i in range(num_days)
                ]
                print(
                    f"[HERMES-CLI] Running HERMESv3 daily ({eff_tasks} ranks, day_workers={eff_day_workers}, "
                    f"cluster={eff_cluster}): start={start_date}, days={num_days}, grid={expected_nx}x{expected_ny}, "
                    f"vmode={vertical_mode}, gfas={gfas_mode}",
                    flush=True,
                )
            else:
                chunks = []
                remaining = expected_steps
                cursor_dt = start_dt
                day_idx = 0
                while remaining > 0:
                    day_hours = min(24 - cursor_dt.hour, remaining)
                    chunks.append(
                        (
                            day_idx,
                            cursor_dt,
                            day_hours,
                            f"HERMESv3_{cursor_dt.strftime('%Y%m%d%H')}.nc",
                        )
                    )
                    remaining -= day_hours
                    cursor_dt += timedelta(hours=day_hours)
                    day_idx += 1
                print(
                    f"[HERMES-CLI] Running HERMESv3 hourly ({eff_tasks} ranks, day_workers={eff_day_workers}, "
                    f"cluster={eff_cluster}): start={start_date}, hours={expected_steps}, grid={expected_nx}x{expected_ny}, "
                    f"vmode={vertical_mode}, gfas={gfas_mode}",
                    flush=True,
                )

            # Pre-stage cross tables and configs sequentially so worker threads never contend on GFAS staging
            prepared_jobs: list[tuple[int, datetime, int, Path, Path]] = []
            for day_idx, chunk_dt, chunk_steps, expected_fname in chunks:
                day_tmp = tmp_dir / f"day_{day_idx:03d}"
                day_tmp.mkdir(parents=True, exist_ok=True)
                ephemeral_csv = _prepare_cross_table(
                    base_csv,
                    day_tmp,
                    chunk_dt,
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
                run_conf, _ = _write_run_conf(
                    base_conf,
                    day_tmp,
                    paths,
                    ephemeral_csv,
                    chunk_dt,
                    chunk_steps,
                    lcc_params,
                    conf_name=f"hermes_day_{day_idx:03d}.conf",
                    out_sub="out",
                    timestep_type=ts_type,
                    vertical_desc_path=vertical_desc_path,
                    aux_suffix=aux_suffix,
                    output_attributes_path=geo_attr_csv,
                )
                prepared_jobs.append((day_idx, chunk_dt, chunk_steps, run_conf, day_tmp / "out" / expected_fname))

            def _run_day_job(job: tuple[int, datetime, int, Path, Path]) -> Path:
                d_idx, c_dt, c_steps, r_conf, expected_out = job
                print(
                    f"[HERMES-CLI]  - Day chunk {d_idx + 1}/{len(prepared_jobs)}: "
                    f"{c_dt.strftime('%Y-%m-%d %H:%M')} ({c_steps} {ts_type} step(s))...",
                    flush=True,
                )
                subprocess.run(
                    mpi_prefix + [str(hermes_python), str(hermes_entry), "-c", str(r_conf)],
                    env=sub_env,
                    check=True,
                )
                if not expected_out.is_file():
                    nc_candidates = sorted(expected_out.parent.glob("HERMESv3_*.nc"))
                    if len(nc_candidates) == 1:
                        return nc_candidates[0]
                    raise FileNotFoundError(f"Expected HERMES chunk missing at {expected_out}")
                return expected_out

            # Run chunk 0 first (serialized across host when cold) to warm up Weight_Matrix & WorldMask caches
            if mem_info["cold"]:
                print(f"[HERMES-MemGuard] Acquiring cold weight-build lock {_WEIGHT_BUILD_LOCK_PATH}...", flush=True)
                with open(_WEIGHT_BUILD_LOCK_PATH, "w", encoding="utf-8") as wb_f:
                    fcntl.flock(wb_f.fileno(), fcntl.LOCK_EX)
                    part_paths: list[Path] = [_run_day_job(prepared_jobs[0])]
            else:
                part_paths = [_run_day_job(prepared_jobs[0])]
            if len(prepared_jobs) > 1:
                run_workers = min(eff_day_workers, len(prepared_jobs) - 1)
                if run_workers > 1:
                    with ThreadPoolExecutor(max_workers=run_workers) as pool:
                        part_paths.extend(list(pool.map(_run_day_job, prepared_jobs[1:])))
                else:
                    for job in prepared_jobs[1:]:
                        part_paths.append(_run_day_job(job))

            if len(part_paths) == 1:
                merged_local = part_paths[0]
            else:
                merged_local = tmp_dir / f"HERMESv3_{ts_type}_merged.nc"
                _concat_hermes_netcdfs(part_paths, merged_local, start_dt)

            tmp_dest = target_out.with_suffix(".nc.tmp")
            shutil.copy2(merged_local, tmp_dest)
            if geo_em is not None:
                sync_wrfchemi_geo_attributes(tmp_dest, Path(geo_em))
            validate_hermes_output(
                tmp_dest,
                expected_nx,
                expected_ny,
                expected_steps,
                expected_kemit=expected_kemit,
                expected_mminlu=expected_mminlu,
                expected_cen_lat=expected_cen_lat,
            )
            os.replace(tmp_dest, target_out)
            print(f"[HERMES-CLI] Verified and wrote {target_out}", flush=True)
    return target_out


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate domain-aligned WRF-Chem emissions via HERMESv3_GR.")
    parser.add_argument("--start-date", required=True, help="Start date YYYY-MM-DD")
    parser.add_argument("--days", type=int, default=None, help="Number of days")
    parser.add_argument("--end-date", default=None, help="Inclusive end date YYYY-MM-DD (alternative to --days)")
    parser.add_argument("--timestep-type", choices=["daily", "hourly"], default="daily", help="Output temporal cadence")
    parser.add_argument("--hours", type=int, default=None, help="Exact number of hourly frames when --timestep-type hourly")
    parser.add_argument("--vertical-mode", choices=["surface", "elevated"], default="surface", help="1-layer surface vs 8-layer elevated stack distribution")
    parser.add_argument("--exclude-sectors", default="", help="Comma-separated sectors to deactivate (e.g., tro,transport)")
    parser.add_argument("--geo-em", type=Path, default=None, help="WRF geo_em.d0X.nc path for automatic LCC derivation")
    parser.add_argument("--conf", type=Path, default=None, help="Base HERMES .conf file")
    parser.add_argument("--cross-table", type=Path, default=None, help="Inventory cross-table CSV")
    parser.add_argument("--out-file", type=Path, default=None, help="Target NetCDF path")
    parser.add_argument("--domain-tag", default=None, help="Tag appended to default output filename")
    parser.add_argument("--ntasks", type=int, default=None, help="MPI rank count override (default from config.yaml runtime.clusters)")
    parser.add_argument("--cluster", default=None, help="Cluster profile name in config.yaml runtime.clusters (e.g., local_workstation, azure_rccg, shaheen)")
    parser.add_argument("--gfas-mode", choices=["nrt_persist", "historical", "off"], default="nrt_persist")
    parser.add_argument("--gfas-lookback-days", type=int, default=5)
    parser.add_argument("--day-workers", default="1", help="Concurrent calendar days ('auto' or int) after Day-0 cache warm-up")
    parser.add_argument("--work-dir", type=Path, default=None, help="HERMES work dir root override")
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

    excl = [s.strip() for s in args.exclude_sectors.split(",") if s.strip()]
    generate_wrfchemi(
        start_date=args.start_date,
        days=args.days,
        end_date=args.end_date,
        geo_em=args.geo_em,
        conf=args.conf,
        cross_table=args.cross_table,
        out_file=args.out_file,
        domain_tag=args.domain_tag,
        ntasks=args.ntasks,
        cluster=args.cluster,
        gfas_mode=args.gfas_mode,
        gfas_lookback_days=args.gfas_lookback_days,
        work_dir=args.work_dir,
        timestep_type=args.timestep_type,
        hours=args.hours,
        vertical_mode=args.vertical_mode,
        exclude_sectors=excl,
        day_workers=args.day_workers,
        validate_mosaic_flag=args.validate_mosaic,
        mosaic_mode=args.mosaic_mode,
    )


if __name__ == "__main__":
    main()
