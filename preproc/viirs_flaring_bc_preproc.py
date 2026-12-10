#!/usr/bin/env python
"""Preprocess EOG VIIRS Nightfire (VNF MYC25Q4) flare-site volumes into HERMESv3_GR native point-source BC CSVs.

Physical formulation & invariants:
- Upstream VIIRS Nightfire catalogs report annual clear-view flared natural/associated gas volume `bcm`
  [10^9 m^3 yr^-1] at persistent flare centroids `(lat, lon)` using the John Zink radiant-heat calibration.
- Mass conservation for continuous point-source injection:
      emis_kg_s = (bcm * 1.0e9 [m^3] * EF_BC [g BC m^-3] * 1.0e-3 [kg g^-1]) / seconds_in_year [s]
  Notice we convert total annual mass to exact continuous flux [kg s^-1] using the true calendar year length
  (365*86400 s or 366*86400 s for leap years like 2024), matching HERMESv3_GR PointSourceEmissionInventory units.
- Why `source_type = point` instead of a fixed `0.025 deg` grid:
  Storing exact flare coordinates `(Lat, Lon)` lets HERMESv3_GR allocate each flare to whichever grid cell contains
  it at run time (`WRF d01 10 km`, `THOFA d02`, `2 km` urban nest, `ICON R02B09`/`R02B10`) without intermediate
  rasterization dilution, while `p_vertical = V006` distributes flux across elevated plume heights (108-366 m AGL).
- Emission factor modes (`--ef-mode`):
  * `best` (RECOMMENDED DEFAULT): uniform `0.57 g BC m^-3` (Stohl et al. 2013; Klimont et al. 2017 ECLIPSE;
    Caseiro et al. 2020 ESSD `BC_best` factor — verified identical `0.5700 g m^-3` across every active cell
    in `Flaring2017_0025.nc`). Preserves methodological continuity between Caseiro 2017 SLSTR and VIIRS 2023.
  * `cj2017`: empirical exponential correlation with volumetric heating value `HV` [MJ m^-3] from Conrad & Johnson
    (2017, Environ. Sci. Technol., Eq. 7): `EF = 0.052 * exp(0.0566 * HV)`, stratified by MYC25Q4 `upstream_class`
    (`oil` -> 46.0 MJ m^-3 ~0.702 g m^-3; `mixed-unknown` -> 42.3 MJ m^-3 ~0.570 g m^-3; `gas` -> 39.0 MJ m^-3
    ~0.473 g m^-3). Use only as a composition sensitivity test.
"""

from __future__ import annotations

import argparse
import calendar
import os
from pathlib import Path
import sys

import numpy as np
import pandas as pd

# Physical constants for BC emission factors [g BC m^-3 flared gas]
EF_BEST_G_M3 = 0.57  # Caseiro et al. (2020) ESSD `BC_best` / Klimont et al. (2017) global flare yield
CJ2017_HV_BY_CLASS = {
    "oil": 46.0,           # Associated petroleum gas (heavier C2-C6+ alkanes, higher soot propensity)
    "mixed-unknown": 42.3, # Calibrated neutral HV where 0.052 * exp(0.0566 * 42.3) == 0.570 g m^-3
    "gas": 39.0,           # Dry/lean pipeline natural gas
}

DEFAULT_INPUT_CSV = (
    Path(os.environ.get("VIIRS_FLARING_INPUT_PATH", "/HDD1/Data/emissions/VIIRS_Flaring"))
    / "raw"
    / "annual_flare_site_records.csv"
)
DEFAULT_OUTPUT_ROOT = (
    Path(os.environ.get("VIIRS_FLARING_INPUT_PATH", "/HDD1/Data/emissions/VIIRS_Flaring"))
    / "hermes_pp"
)
DEFAULT_HERMES_LINK = Path("/HDD1/Data/emissions/hermes/datasets/viirs_flaring")
CASEIRO_RAW_NC = Path("/HDD1/Data/emissions/caseiroetal/Flaring2017_0025.nc")
THOFA_BBOX = (22.75, 34.45, 44.42, 56.85)  # (S, N, W, E)


def compute_ef_g_m3(upstream_class: pd.Series, ef_mode: str = "best") -> np.ndarray:
    """Compute per-flare BC emission factor [g BC m^-3] from configured physical assumption."""
    if ef_mode == "best":
        return np.full(len(upstream_class), EF_BEST_G_M3, dtype=np.float64)
    if ef_mode == "cj2017":
        hv = upstream_class.astype(str).str.lower().map(CJ2017_HV_BY_CLASS).fillna(CJ2017_HV_BY_CLASS["mixed-unknown"])
        return 0.052 * np.exp(0.0566 * hv.to_numpy(dtype=np.float64))
    raise ValueError(f"Unsupported ef_mode={ef_mode!r}; expected 'best' or 'cj2017'")


def convert_annual_flares_to_point_df(
    df_year: pd.DataFrame,
    year: int,
    ef_mode: str = "best",
    alt_injection_m: float = 200.0,
) -> pd.DataFrame:
    """Convert one year of VIIRS Nightfire flare records into HERMESv3_GR point-source CSV schema."""
    active = df_year.loc[pd.to_numeric(df_year["bcm"], errors="coerce") > 0.0].copy()
    if active.empty:
        return pd.DataFrame(columns=["Source", "Lat", "Lon", "Alt_Injection", "Emis", "Units"])

    seconds_in_year = float((366 if calendar.isleap(year) else 365) * 86400)
    bcm = active["bcm"].to_numpy(dtype=np.float64)
    ef_g_m3 = compute_ef_g_m3(active["upstream_class"], ef_mode=ef_mode)
    # Mass flux [kg s^-1] = (BCM * 1e9 m^3 * EF [g m^-3] * 1e-3 kg/g) / seconds_in_year
    emis_kg_s = (bcm * 1.0e9 * ef_g_m3 * 1.0e-3) / seconds_in_year

    out = pd.DataFrame(
        {
            "Source": active["flare_id"].astype(str).to_numpy(),
            "Lat": active["lat"].to_numpy(dtype=np.float64),
            "Lon": active["lon"].to_numpy(dtype=np.float64),
            "Alt_Injection": np.full(len(active), float(alt_injection_m), dtype=np.float64),
            "Emis": emis_kg_s,
            "Units": "kg.s-1",
        }
    )
    return out


def _thofa_caseiro_benchmark() -> tuple[float, float] | None:
    if not CASEIRO_RAW_NC.is_file():
        return None
    import netCDF4 as nc

    lat_s, lat_n, lon_w, lon_e = THOFA_BBOX
    with nc.Dataset(CASEIRO_RAW_NC, "r") as ds:
        lat = np.asarray(ds.variables["Lat"][:], dtype=np.float64)
        lon = np.asarray(ds.variables["Lon"][:], dtype=np.float64)
        jj = np.where((lat >= lat_s) & (lat <= lat_n))[0]
        ii = np.where((lon >= lon_w) & (lon <= lon_e))[0]
        bcm = float(np.nansum(ds.variables["BCM_best"][jj[0] : jj[-1] + 1, ii[0] : ii[-1] + 1]))
        bc_kt = float(np.nansum(ds.variables["BC_best"][jj[0] : jj[-1] + 1, ii[0] : ii[-1] + 1])) / 1.0e9
    return bcm, bc_kt


def preprocess_viirs_flaring(
    input_csv: Path = DEFAULT_INPUT_CSV,
    output_root: Path = DEFAULT_OUTPUT_ROOT,
    years: tuple[int, ...] = (2017, 2022, 2023, 2024, 2025),
    ef_mode: str = "best",
    alt_injection_m: float = 200.0,
    hermes_link: Path | None = DEFAULT_HERMES_LINK,
) -> dict[int, Path]:
    if not input_csv.is_file():
        raise FileNotFoundError(f"VIIRS Nightfire CSV not found: {input_csv}")

    df_all = pd.read_csv(input_csv)
    out_dir = output_root / "yearly_mean" / "bc"
    out_dir.mkdir(parents=True, exist_ok=True)

    lat_s, lat_n, lon_w, lon_e = THOFA_BBOX
    outputs: dict[int, Path] = {}

    for yr in years:
        sub = df_all.loc[df_all["year"] == yr].copy()
        if sub.empty:
            raise ValueError(f"Year {yr} has zero records in {input_csv}")
        pt_df = convert_annual_flares_to_point_df(sub, year=yr, ef_mode=ef_mode, alt_injection_m=alt_injection_m)

        out_csv = out_dir / f"bc_{yr}.csv"
        tmp_csv = out_dir / f".bc_{yr}.csv.tmp"
        pt_df.to_csv(tmp_csv, index=False)
        tmp_csv.replace(out_csv)
        outputs[yr] = out_csv

        sec_yr = float((366 if calendar.isleap(yr) else 365) * 86400)
        glob_kt = float(pt_df["Emis"].sum()) * sec_yr / 1.0e6
        th_mask = (pt_df["Lat"] >= lat_s) & (pt_df["Lat"] <= lat_n) & (pt_df["Lon"] >= lon_w) & (pt_df["Lon"] <= lon_e)
        th_kt = float(pt_df.loc[th_mask, "Emis"].sum()) * sec_yr / 1.0e6
        th_bcm = float(
            sub.loc[
                (pd.to_numeric(sub["bcm"], errors="coerce") > 0)
                & (sub["lat"] >= lat_s) & (sub["lat"] <= lat_n)
                & (sub["lon"] >= lon_w) & (sub["lon"] <= lon_e),
                "bcm",
            ].sum()
        )
        print(
            f"[VNF {yr}] global_flares={len(pt_df):,}, global_BC={glob_kt:.2f} kt/yr | "
            f"THOFA_flares={int(th_mask.sum()):,}, THOFA_BCM={th_bcm:.3f}, THOFA_BC={th_kt:.3f} kt/yr -> {out_csv}"
        )

    bench = _thofa_caseiro_benchmark()
    if bench is not None:
        print(f"[Benchmark Caseiro 2017 SLSTR in THOFA] BCM={bench[0]:.3f}, BC={bench[1]:.3f} kt/yr")

    if hermes_link is not None:
        hermes_link.parent.mkdir(parents=True, exist_ok=True)
        if hermes_link.is_symlink() or hermes_link.exists():
            if hermes_link.is_symlink() and hermes_link.resolve() == output_root.resolve():
                pass
            elif hermes_link.is_symlink():
                hermes_link.unlink()
                hermes_link.symlink_to(output_root)
        else:
            hermes_link.symlink_to(output_root)
    return outputs


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Convert EOG VIIRS Nightfire MYC25Q4 flare-site volumes into HERMESv3_GR point-source BC CSVs."
    )
    parser.add_argument("--input_csv", type=Path, default=DEFAULT_INPUT_CSV)
    parser.add_argument("--output_root", type=Path, default=DEFAULT_OUTPUT_ROOT)
    parser.add_argument("--years", type=int, nargs="+", default=[2017, 2022, 2023, 2024, 2025])
    parser.add_argument(
        "--ef-mode",
        choices=["best", "cj2017"],
        default="best",
        help=(
            "Black-carbon emission factor mode per m^3 flared gas: "
            "'best' (RECOMMENDED DEFAULT: uniform 0.57 g BC m^-3 matching Caseiro et al. 2020 BC_best & ECLIPSE), or "
            "'cj2017' (Conrad & Johnson 2017 ES&T Eq. 7 heating-value sensitivity)."
        ),
    )
    parser.add_argument(
        "--alt-injection-m",
        type=float,
        default=200.0,
        help="Fallback Alt_Injection [m AGL] used only when p_vertical is unset; elevated mode uses p_vertical=V006.",
    )
    args = parser.parse_args()
    preprocess_viirs_flaring(
        input_csv=args.input_csv,
        output_root=args.output_root,
        years=tuple(args.years),
        ef_mode=args.ef_mode,
        alt_injection_m=args.alt_injection_m,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
