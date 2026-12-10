#!/usr/bin/env python
"""Download updated IASI ANNI-NH3 multi-year global point-source catalog (2008-2023) via ESA World Emission.

Source & References:
  - Clarisse, L., Van Damme, M., Clerbaux, C., & Coheur, P.-F. (2019), ACP 19, 12261-12293
    ("Tracking down global NH3 point sources with wind-adjusted superresolution").
  - Clarisse, L. et al. (2023), AMT ("The IASI NH3 version 4 dataset: averaging kernels and uncertainty").
  - Operational ULB/SQUARES/World-Emission API endpoint:
    https://api.app.world-emission.com/v1/point-source?species=nh3
  - Emission rates in API field `emission_rate` are verified as [kg s^-1] per year (2008-2023).
"""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import sys
import urllib.request

import pandas as pd

WORLD_EMISSION_NH3_URL = "https://api.app.world-emission.com/v1/point-source?species=nh3"
DEFAULT_OUT_DIR = Path(os.environ.get("IASI_V4_INPUT_PATH", "/HDD1/Data/emissions/IASI_v4")) / "raw"
USER_AGENT = "HERMESv3-GR/IASI-NH3-v4-Downloader"


def download_iasi_nh3_v4(out_dir: Path = DEFAULT_OUT_DIR, force: bool = False) -> tuple[Path, Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    json_path = out_dir / "world_emission_nh3_2008_2023.json"
    csv_path = out_dir / "world_emission_nh3_2008_2023.csv"

    if force or not json_path.is_file() or json_path.stat().st_size == 0:
        print(f"Fetching {WORLD_EMISSION_NH3_URL} ...")
        req = urllib.request.Request(WORLD_EMISSION_NH3_URL, headers={"User-Agent": USER_AGENT})
        with urllib.request.urlopen(req, timeout=60) as resp:
            payload = resp.read()
        tmp_json = out_dir / ".world_emission_nh3_2008_2023.json.tmp"
        tmp_json.write_bytes(payload)
        tmp_json.replace(json_path)
    else:
        payload = json_path.read_bytes()

    records = json.loads(payload.decode("utf-8"))
    if not isinstance(records, list) or len(records) == 0:
        raise RuntimeError(f"Unexpected empty/invalid JSON payload from {WORLD_EMISSION_NH3_URL}")

    df = pd.DataFrame(records)
    required_cols = {"latitude", "longitude", "name", "country", "emission_category", "date", "emission_rate"}
    missing = required_cols - set(df.columns)
    if missing:
        raise RuntimeError(f"Missing expected columns in World-Emission NH3 JSON: {sorted(missing)}")

    tmp_csv = out_dir / ".world_emission_nh3_2008_2023.csv.tmp"
    df.to_csv(tmp_csv, index=False)
    tmp_csv.replace(csv_path)

    print(
        f"Saved IASI NH3 v4 catalog: {len(df):,} rows, years={sorted(df['date'].astype(str).unique())[-5:]} -> "
        f"{json_path} ({json_path.stat().st_size:,} B), {csv_path}"
    )
    return json_path, csv_path


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Download updated ULB/World-Emission IASI NH3 v4 point-source catalog (2008-2023)."
    )
    parser.add_argument("--out_dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()
    download_iasi_nh3_v4(out_dir=args.out_dir, force=args.force)
    return 0


if __name__ == "__main__":
    sys.exit(main())
