#!/usr/bin/env python
"""Download EOG VIIRS Nightfire (VNF) upstream gas-flaring catalog (MYC25Q4, 2012-2025).

Primary source:
  Zhizhin, M., Ghosh, T., Gleason, G., Elvidge, C. D., & Bazilian, M. (2026).
  VIIRS Nightfire Upstream Gas-Flaring Volumes, 2012-2025: Annual Site,
  Country and Global Records and Monthly Series (MYC25Q4) [Data set].
  Zenodo. https://doi.org/10.5281/zenodo.23091822

Verifies downloaded artifacts against upstream SHA-256 digests (`CHECKSUMS.sha256`).
"""

from __future__ import annotations

import argparse
import hashlib
import os
from pathlib import Path
import sys
import urllib.error
import urllib.request

ZENODO_RECORD_ID = "23091822"
ZENODO_BASE_URL = f"https://zenodo.org/records/{ZENODO_RECORD_ID}/files"
DEFAULT_FILES = (
    "CHECKSUMS.sha256",
    "README.md",
    "data_dictionary.csv",
    "country_codes.csv",
    "annual_country.csv",
    "annual_flare_site_records.csv",
)
DEFAULT_OUT_DIR = Path(os.environ.get("VIIRS_FLARING_INPUT_PATH", "/HDD1/Data/emissions/VIIRS_Flaring")) / "raw"
USER_AGENT = "HERMESv3-GR/VIIRS-Flaring-Downloader"


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            chunk = fh.read(1024 * 1024)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def parse_checksums(checksums_path: Path) -> dict[str, str]:
    """Parse standard `<sha256>  <filename>` manifest produced by Zenodo/EOG."""
    expected: dict[str, str] = {}
    for raw_line in checksums_path.read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        if not line:
            continue
        parts = line.split()
        if len(parts) >= 2:
            digest = parts[0].lower()
            fname = Path(parts[1].lstrip("*")).name
            expected[fname] = digest
    return expected


def verify_checksum(path: Path, expected_sha256: dict[str, str]) -> None:
    """Validate SHA-256 checksum for any file listed in CHECKSUMS.sha256."""
    digest_expected = expected_sha256.get(path.name)
    if not digest_expected:
        return
    digest_actual = _sha256_file(path).lower()
    if digest_actual != digest_expected:
        raise RuntimeError(
            f"SHA-256 mismatch for {path}: expected {digest_expected}, got {digest_actual}"
        )


def download_with_resume(url: str, dest: Path, max_attempts: int = 8, chunk_bytes: int = 1024 * 1024) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    req_head = urllib.request.Request(url, method="HEAD", headers={"User-Agent": USER_AGENT})
    expected_size: int | None = None
    try:
        with urllib.request.urlopen(req_head, timeout=30) as resp:
            cl = resp.headers.get("Content-Length")
            if cl and cl.isdigit():
                expected_size = int(cl)
    except (urllib.error.URLError, TimeoutError, OSError):
        expected_size = None

    if dest.exists() and (expected_size is None or dest.stat().st_size == expected_size):
        return dest

    tmp_path = dest.with_suffix(dest.suffix + ".part")
    for attempt in range(1, max_attempts + 1):
        existing = tmp_path.stat().st_size if tmp_path.exists() else 0
        if expected_size is not None and existing >= expected_size:
            break
        headers = {"User-Agent": USER_AGENT}
        if existing > 0:
            headers["Range"] = f"bytes={existing}-"
        req = urllib.request.Request(url, headers=headers)
        print(f"[Attempt {attempt}/{max_attempts}] Downloading {url} (offset={existing:,}, expected={expected_size})")
        try:
            with urllib.request.urlopen(req, timeout=120) as resp:
                status = getattr(resp, "status", 200)
                if existing > 0 and status == 200:
                    existing = 0
                mode = "ab" if (existing > 0 and status == 206) else "wb"
                with open(tmp_path, mode) as fh:
                    while True:
                        buf = resp.read(chunk_bytes)
                        if not buf:
                            break
                        fh.write(buf)
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            print(f"  Interrupted: {exc}")
        cur = tmp_path.stat().st_size if tmp_path.exists() else 0
        if expected_size is None or cur == expected_size:
            break

    final_size = tmp_path.stat().st_size if tmp_path.exists() else 0
    if expected_size is not None and final_size != expected_size:
        raise RuntimeError(f"Incomplete download for {dest.name}: {final_size:,} vs {expected_size:,} bytes")
    if final_size == 0:
        raise RuntimeError(f"Empty download for {dest.name}")
    tmp_path.replace(dest)
    return dest


def download_viirs_flaring(out_dir: Path = DEFAULT_OUT_DIR, force: bool = False) -> dict[str, Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    saved: dict[str, Path] = {}
    for fname in DEFAULT_FILES:
        dest = out_dir / fname
        if force and dest.exists():
            dest.unlink()
        url = f"{ZENODO_BASE_URL}/{fname}?download=1"
        saved[fname] = download_with_resume(url, dest)
        print(f"Ready: {dest} ({dest.stat().st_size:,} bytes)")

    expected_sha256 = parse_checksums(saved["CHECKSUMS.sha256"])
    for fname, path in saved.items():
        if fname == "CHECKSUMS.sha256":
            continue
        verify_checksum(path, expected_sha256)
        print(f"Verified SHA-256: {fname}")
    return saved


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Download and SHA-256 verify EOG VIIRS Nightfire upstream gas flaring records (MYC25Q4, 2012-2025)."
    )
    parser.add_argument(
        "--out_dir",
        type=Path,
        default=DEFAULT_OUT_DIR,
        help=f"Output raw directory (default: {DEFAULT_OUT_DIR}).",
    )
    parser.add_argument("--force", action="store_true", help="Re-download files even if already present.")
    args = parser.parse_args()
    download_viirs_flaring(out_dir=args.out_dir, force=args.force)
    return 0


if __name__ == "__main__":
    sys.exit(main())
