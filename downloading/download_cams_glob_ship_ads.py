#!/usr/bin/env python
"""Download CAMS-GLOB-SHIP v3.3 (2023-2024) shipping emissions from Copernicus ADS.

Uses a single bundled ADS request (`max_workers=1`) against dataset
`cams-global-emission-inventories` (`source='shipping'`, `version='v3.3'`) so we do not
contend with concurrent operational CAMS forecast downloads.

Verified ADS schema constraints (`constraints.json`):
- `version`: `v3.3` uses `sulphur_dioxide` (not `sulphur_oxides` as in `v3.2`).
- Required species for HERMES speciation profile `E190`:
  `ash`, `carbon_dioxide`, `carbon_monoxide`, `elemental_carbon`, `methane`,
  `nitrogen_oxides`, `organic_carbon`, `sulphate`, `sulphur_dioxide`, `vocs_all`.
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path
import sys
import zipfile

import cdsapi

DATASET = "cams-global-emission-inventories"
DEFAULT_OUT_DIR = Path(os.environ.get("CAMS_SHIP_V33_INPUT_PATH", "/HDD1/Data/emissions/ECCAD/CAMS-GLOB-SHIP/v3.3"))
DEFAULT_VARIABLES = [
    "ash",
    "carbon_dioxide",
    "carbon_monoxide",
    "elemental_carbon",
    "methane",
    "nitrogen_oxides",
    "organic_carbon",
    "sulphate",
    "sulphur_dioxide",
    "vocs_all",
]


def download_cams_glob_ship_v33(
    out_dir: Path = DEFAULT_OUT_DIR,
    years: tuple[str, ...] = ("2023", "2024"),
    version: str = "v3.3",
    variables: list[str] | None = None,
    force: bool = False,
) -> list[Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    raw_dir = out_dir / "raw"
    raw_dir.mkdir(parents=True, exist_ok=True)
    archive_path = raw_dir / f"cams_glob_ship_{version}_{'_'.join(years)}.zip"

    vars_req = list(variables or DEFAULT_VARIABLES)
    if force or not archive_path.is_file() or archive_path.stat().st_size == 0:
        client = cdsapi.Client(wait_until_complete=True, delete=True)
        request = {
            "variable": vars_req,
            "source": ["shipping"],
            "version": [version],
            "year": list(years),
        }
        tmp_path = archive_path.with_suffix(".zip.part")
        print(f"Submitting bundled ADS request to {DATASET}: years={years}, version={version}, {len(vars_req)} vars...")
        client.retrieve(DATASET, request, str(tmp_path))
        tmp_path.replace(archive_path)
        print(f"Downloaded: {archive_path} ({archive_path.stat().st_size:,} B)")
    else:
        print(f"Archive already present: {archive_path} ({archive_path.stat().st_size:,} B)")

    extracted: list[Path] = []
    if zipfile.is_zipfile(archive_path):
        with zipfile.ZipFile(archive_path, "r") as zf:
            for member in zf.namelist():
                if not member.endswith(".nc"):
                    continue
                target = out_dir / Path(member).name
                if force or not target.is_file() or target.stat().st_size == 0:
                    tmp_nc = target.with_suffix(".nc.part")
                    with zf.open(member) as src, open(tmp_nc, "wb") as dst:
                        while True:
                            chunk = src.read(1024 * 1024)
                            if not chunk:
                                break
                            dst.write(chunk)
                    tmp_nc.replace(target)
                extracted.append(target)
                print(f"  Extracted: {target} ({target.stat().st_size:,} B)")
    else:
        # Single NetCDF returned directly
        direct_nc = out_dir / f"cams_glob_ship_{version}_{'_'.join(years)}.nc"
        if force or not direct_nc.is_file():
            direct_nc.write_bytes(archive_path.read_bytes())
        extracted.append(direct_nc)

    return extracted


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Download CAMS-GLOB-SHIP v3.3 (2023-2024) shipping emissions from Copernicus ADS."
    )
    parser.add_argument("--out_dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--years", nargs="+", default=["2023", "2024"])
    parser.add_argument("--version", default="v3.3")
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()
    files = download_cams_glob_ship_v33(
        out_dir=args.out_dir,
        years=tuple(args.years),
        version=args.version,
        force=args.force,
    )
    print(f"Ready: {len(files)} NetCDF file(s) in {args.out_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
