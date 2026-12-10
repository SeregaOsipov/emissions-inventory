#!/usr/bin/env python
"""Download Fioletov et al. (2023, ESSD) MS-SO2 v2 Global Point-Source Catalogue.

Uses HTTP Range resumption because NASA GSFC's static server occasionally closes
large single-stream HTTPS connections prematurely before Content-Length is reached.
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path
import sys
import urllib.error
import urllib.request

DEFAULT_URL = "https://so2.gsfc.nasa.gov/kml/Catalogue_SO2_2025.xls"
DEFAULT_OUT = Path(os.environ.get("FIOLETOV_SO2_V2_INPUT_PATH", "/HDD1/Data/emissions/Fioletov_SO2_v2")) / "Catalogue_SO2_2025.xls"
USER_AGENT = "HERMESv3-GR/Fioletov-SO2-v2-Downloader"


def _head_content_length(url: str, timeout: int = 30) -> int | None:
    req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        cl = resp.headers.get("Content-Length")
        return int(cl) if cl and cl.isdigit() else None


def download_with_range_resume(url: str, dest: Path, max_attempts: int = 12, chunk_bytes: int = 1024 * 1024) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    expected_size = _head_content_length(url)
    tmp_path = dest.with_suffix(dest.suffix + ".part")

    if dest.exists() and (expected_size is None or dest.stat().st_size == expected_size):
        print(f"Already downloaded: {dest} ({dest.stat().st_size:,} bytes)")
        return dest

    for attempt in range(1, max_attempts + 1):
        existing = tmp_path.stat().st_size if tmp_path.exists() else 0
        if expected_size is not None and existing >= expected_size:
            break

        headers = {"User-Agent": USER_AGENT}
        if existing > 0:
            headers["Range"] = f"bytes={existing}-"

        req = urllib.request.Request(url, headers=headers)
        print(f"[Attempt {attempt}/{max_attempts}] Downloading {url} from byte {existing:,} (expected={expected_size})")
        try:
            with urllib.request.urlopen(req, timeout=60) as resp:
                status = getattr(resp, "status", 200)
                if existing > 0 and status == 200:
                    # Server ignored Range header; restart from 0 cleanly.
                    existing = 0
                mode = "ab" if (existing > 0 and status == 206) else "wb"
                with open(tmp_path, mode) as fh:
                    while True:
                        buf = resp.read(chunk_bytes)
                        if not buf:
                            break
                        fh.write(buf)
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            print(f"  Interrupted at {tmp_path.stat().st_size if tmp_path.exists() else 0:,} bytes: {exc}")

        current = tmp_path.stat().st_size if tmp_path.exists() else 0
        if expected_size is not None and current == expected_size:
            break
        if expected_size is None and current > 0:
            break

    final_size = tmp_path.stat().st_size if tmp_path.exists() else 0
    if expected_size is not None and final_size != expected_size:
        raise RuntimeError(f"Download incomplete: got {final_size:,} bytes vs expected {expected_size:,} bytes")

    tmp_path.replace(dest)
    print(f"Saved: {dest} ({dest.stat().st_size:,} bytes)")
    return dest


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--url", default=DEFAULT_URL, help="NASA GSFC SO2 Catalogue .xls URL")
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT, help="Destination .xls path")
    parser.add_argument("--verify-xlrd", action="store_true", help="Verify workbook opens cleanly with xlrd")
    args = parser.parse_args()

    out_path = download_with_range_resume(args.url, args.out)
    if args.verify_xlrd:
        import xlrd
        wb = xlrd.open_workbook(str(out_path))
        sh = wb.sheet_by_name("Catalogue")
        print(f"Verified xlrd sheet 'Catalogue': shape=({sh.nrows}, {sh.ncols})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
