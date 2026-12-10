#!/usr/bin/env python
"""Download single-year monthly EDGAR NetCDF files directly via HTTP Range requests.

EDGAR v8.1/v2024 monthly fluxes are distributed as multi-decade ZIP archives
(typically 1970..2022 or 2000..2023, 2-5 GiB per pollutant/sector). Reading the
ZIP Central Directory and Local File Header via HTTP `Range` requests extracts
only the single requested year (12 monthly maps) directly to disk (~20x less
bandwidth and storage than fetching full multi-decade archives).
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path
import re
import struct
import time
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen
import zlib

BASE_URL = "https://jeodpp.jrc.ec.europa.eu/ftp/jrc-opendata/EDGAR/datasets"

DATASET_SPECS: dict[str, dict[str, object]] = {
    "ghg_2024": {
        "remote_subpath": "EDGAR_2024_GHG/monthly",
        "pollutants": ["CH4", "CO2"],
        "default_year": 2023,
        "default_out": Path("/HDD1/Data/emissions/EDGAR/EDGAR_2024_GHG/monthly"),
    },
    "ap_v81": {
        "remote_subpath": "v81_FT2022_AP_new/monthly",
        "pollutants": ["BC", "CO", "NH3", "NMVOC", "NOx", "OC", "PM10", "PM2.5", "SO2"],
        "default_year": 2022,
        "default_out": Path("/HDD1/Data/emissions/EDGAR/v81_FT2022_AP/monthly"),
    },
}


@dataclass(frozen=True)
class ZipMember:
    name: str
    comp_method: int
    comp_size: int
    uncomp_size: int
    lfh_offset: int


def _http_head_size(url: str, timeout: int = 45) -> tuple[int, bool]:
    req = Request(url, method="HEAD")
    with urlopen(req, timeout=timeout) as resp:
        size = int(resp.headers["Content-Length"])
        accept_ranges = resp.headers.get("Accept-Ranges", "").lower() == "bytes"
    return size, accept_ranges


def _http_range(url: str, start: int, end: int, timeout: int = 240, retries: int = 5) -> bytes:
    last_exc: Exception | None = None
    for attempt in range(retries):
        try:
            req = Request(url, headers={"Range": f"bytes={start}-{end}"})
            with urlopen(req, timeout=timeout) as resp:
                data = resp.read()
            if len(data) != (end - start + 1):
                raise IOError(f"Short range read: got {len(data)} vs expected {end - start + 1}")
            return data
        except (HTTPError, URLError, IOError, TimeoutError) as exc:
            last_exc = exc
            if attempt + 1 < retries:
                time.sleep(2.5 * (attempt + 1))
    raise RuntimeError(f"Range fetch failed for {url} [{start}-{end}]: {last_exc}")


def _list_remote_subdirs(url: str, timeout: int = 45) -> list[str]:
    req = Request(url)
    with urlopen(req, timeout=timeout) as resp:
        html = resp.read().decode("utf-8", "ignore")
    dirs = re.findall(r'href="(bkl_[^"/]+)/"', html)
    return sorted(set(dirs))


def _parse_zip64_extra(extra: bytes, comp_size: int, uncomp_size: int, lfh_offset: int) -> tuple[int, int, int]:
    """Resolve 64-bit ZIP64 fields from Central Directory extra blocks when sentinel 0xFFFFFFFF appears."""
    pos = 0
    while pos + 4 <= len(extra):
        tag, sz = struct.unpack_from("<HH", extra, pos)
        pos += 4
        block = extra[pos : pos + sz]
        pos += sz
        if tag == 0x0001:
            bpos = 0
            if uncomp_size == 0xFFFFFFFF and bpos + 8 <= len(block):
                (uncomp_size,) = struct.unpack_from("<Q", block, bpos)
                bpos += 8
            if comp_size == 0xFFFFFFFF and bpos + 8 <= len(block):
                (comp_size,) = struct.unpack_from("<Q", block, bpos)
                bpos += 8
            if lfh_offset == 0xFFFFFFFF and bpos + 8 <= len(block):
                (lfh_offset,) = struct.unpack_from("<Q", block, bpos)
                bpos += 8
            break
    return comp_size, uncomp_size, lfh_offset


def _read_remote_zip_directory(url: str) -> tuple[int, list[ZipMember]]:
    total_size, _ = _http_head_size(url)
    tail_len = min(total_size, 65536)
    tail_start = total_size - tail_len
    tail = _http_range(url, tail_start, total_size - 1)

    eocd_pos = tail.rfind(b"PK\x05\x06")
    if eocd_pos < 0:
        raise ValueError(f"ZIP EOCD not found in last {tail_len} bytes of {url}")

    cd_size, cd_offset = struct.unpack_from("<II", tail, eocd_pos + 12)
    if cd_size == 0xFFFFFFFF or cd_offset == 0xFFFFFFFF:
        loc_pos = tail.rfind(b"PK\x06\x07", 0, eocd_pos)
        if loc_pos < 0:
            raise ValueError(f"ZIP64 locator missing in {url}")
        (z64_eocd_offset,) = struct.unpack_from("<Q", tail, loc_pos + 8)
        z64_hdr = _http_range(url, z64_eocd_offset, z64_eocd_offset + 55)
        if z64_hdr[:4] != b"PK\x06\x06":
            raise ValueError(f"Invalid ZIP64 EOCD signature in {url}")
        cd_size, cd_offset = struct.unpack_from("<QQ", z64_hdr, 40)

    cd = _http_range(url, cd_offset, cd_offset + cd_size - 1)
    members: list[ZipMember] = []
    idx = 0
    while idx < len(cd):
        if cd[idx : idx + 4] != b"PK\x01\x02":
            raise ValueError(f"Corrupt central directory signature at offset {idx} in {url}")
        (comp_method,) = struct.unpack_from("<H", cd, idx + 10)
        comp_size, uncomp_size = struct.unpack_from("<II", cd, idx + 20)
        fn_len, ex_len, cm_len = struct.unpack_from("<HHH", cd, idx + 28)
        (lfh_offset,) = struct.unpack_from("<I", cd, idx + 42)
        name = cd[idx + 46 : idx + 46 + fn_len].decode("utf-8")
        extra = cd[idx + 46 + fn_len : idx + 46 + fn_len + ex_len]
        if comp_size == 0xFFFFFFFF or uncomp_size == 0xFFFFFFFF or lfh_offset == 0xFFFFFFFF:
            comp_size, uncomp_size, lfh_offset = _parse_zip64_extra(extra, comp_size, uncomp_size, lfh_offset)
        members.append(
            ZipMember(
                name=name,
                comp_method=comp_method,
                comp_size=comp_size,
                uncomp_size=uncomp_size,
                lfh_offset=lfh_offset,
            )
        )
        idx += 46 + fn_len + ex_len + cm_len
    return total_size, members


def _fetch_member_to_file(url: str, member: ZipMember, dest: Path, chunk_bytes: int = 8 * 1024 * 1024) -> None:
    lfh = _http_range(url, member.lfh_offset, member.lfh_offset + 29)
    if lfh[:4] != b"PK\x03\x04":
        raise ValueError(f"Bad local file header at {member.lfh_offset} for {member.name}")
    fn_len, ex_len = struct.unpack_from("<HH", lfh, 26)
    data_start = member.lfh_offset + 30 + fn_len + ex_len
    data_end = data_start + member.comp_size - 1

    if member.comp_method == 0:
        decomp = None
    elif member.comp_method == 8:
        decomp = zlib.decompressobj(-zlib.MAX_WBITS)
    else:
        raise NotImplementedError(f"Unsupported ZIP compression method {member.comp_method} for {member.name}")

    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = dest.with_name(f".{dest.name}.part")
    written = 0
    try:
        with open(tmp_path, "wb") as fout:
            pos = data_start
            while pos <= data_end:
                end = min(pos + chunk_bytes - 1, data_end)
                raw = _http_range(url, pos, end, timeout=180)
                if decomp is not None:
                    out = decomp.decompress(raw)
                    fout.write(out)
                    written += len(out)
                else:
                    fout.write(raw)
                    written += len(raw)
                pos = end + 1
            if decomp is not None:
                tail = decomp.flush()
                if tail:
                    fout.write(tail)
                    written += len(tail)
        if written != member.uncomp_size:
            raise IOError(f"Decompressed size mismatch for {dest.name}: {written} != {member.uncomp_size}")
        tmp_path.replace(dest)
    except Exception:
        if tmp_path.exists():
            tmp_path.unlink()
        raise


def _download_one_target(pollutant: str, sector_dir: str, year: int, zip_url: str, out_dir: Path) -> str:
    _, members = _read_remote_zip_directory(zip_url)
    year_token = f"_{year}_"
    matches = [m for m in members if year_token in m.name and m.name.endswith("_flx.nc")]
    if not matches:
        raise FileNotFoundError(f"No *_{year}_*_flx.nc entry in {zip_url}")
    if len(matches) != 1:
        raise RuntimeError(f"Ambiguous year matches in {zip_url}: {[m.name for m in matches]}")
    member = matches[0]
    dest = out_dir / pollutant / sector_dir / Path(member.name).name
    if dest.is_file() and dest.stat().st_size == member.uncomp_size:
        return f"SKIP {dest.name} ({member.uncomp_size / 1e6:.1f} MB)"
    t0 = time.time()
    _fetch_member_to_file(zip_url, member, dest)
    dt = time.time() - t0
    return (
        f"OK   {dest.name} ({member.comp_size / 1e6:.1f} MB zipped -> "
        f"{member.uncomp_size / 1e6:.1f} MB NetCDF in {dt:.1f}s)"
    )


def run_dataset(dataset_key: str, year: int | None, out_root: Path | None, workers: int) -> None:
    spec = DATASET_SPECS[dataset_key]
    target_year = int(year if year is not None else spec["default_year"])
    dest_root = out_root if out_root is not None else Path(spec["default_out"])  # type: ignore[arg-type]
    remote_subpath = str(spec["remote_subpath"])
    pollutants: list[str] = list(spec["pollutants"])  # type: ignore[arg-type]

    tasks: list[tuple[str, str, int, str, Path]] = []
    for poll in pollutants:
        poll_url = f"{BASE_URL}/{remote_subpath}/{poll}/"
        subdirs = _list_remote_subdirs(poll_url)
        for sd in subdirs:
            zip_url = f"{poll_url}{sd}/{sd}_flx_nc.zip"
            tasks.append((poll, sd, target_year, zip_url, dest_root))

    print(f"[{dataset_key}] Queuing {len(tasks)} single-year ({target_year}) HTTP Range extractions -> {dest_root}")
    failures: list[str] = []
    with ThreadPoolExecutor(max_workers=workers) as pool:
        fut_map = {pool.submit(_download_one_target, *t): t for t in tasks}
        for fut in as_completed(fut_map):
            poll, sd, _, _, _ = fut_map[fut]
            try:
                msg = fut.result()
                print(f"  [{dataset_key} {poll}/{sd}] {msg}", flush=True)
            except Exception as exc:
                err = f"[{dataset_key} {poll}/{sd}] ERROR: {exc}"
                print(f"  {err}", flush=True)
                failures.append(err)

    if failures:
        raise RuntimeError(f"{len(failures)} Range extraction(s) failed:\n" + "\n".join(failures))


def main() -> None:
    ap = argparse.ArgumentParser(description="Fetch single-year monthly EDGAR NetCDFs via HTTP Range ZIP reads")
    ap.add_argument(
        "--dataset",
        choices=["all", "ghg_2024", "ap_v81"],
        default="all",
        help="Which monthly dataset to extract (default: all)",
    )
    ap.add_argument("--year", type=int, default=None, help="Override target year (default: 2023 for ghg, 2022 for ap)")
    ap.add_argument("--output-root", type=Path, default=None, help="Override destination root (single dataset only)")
    ap.add_argument("--workers", type=int, default=6, help="Concurrent HTTP Range workers (default: 6)")
    args = ap.parse_args()

    keys = ["ghg_2024", "ap_v81"] if args.dataset == "all" else [args.dataset]
    if args.output_root is not None and len(keys) > 1:
        ap.error("--output-root requires selecting a single --dataset")
    for k in keys:
        run_dataset(k, args.year, args.output_root, args.workers)


if __name__ == "__main__":
    main()
