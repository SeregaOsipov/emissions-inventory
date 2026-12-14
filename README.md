# emissions-inventory

HERMESv3_GR anthropogenic, gas-flaring, point-source, shipping, and biomass-burning emissions configuration, custom speciation/temporal/vertical profiles, downloading tools, preprocessing scripts, mosaic validation, job runners, and post-processing utilities for **WRF-Chem** (`RADM2/MADE-SORGAM + CO2/CH4`, surface `kemit=1` & elevated `kemit=8`) and **ICON-ART** (`tracer` 11-species & `MECCA/CB05` 27-species).

## Repository Layout

- `models/hermesv3_gr`: Git submodule tracking `Serega.Osipov/hermesv3_gr` (`middle_east_branch`). Includes geometry-keyed ESMF weight cache with memory-guarded global bbox pre-cropping, 3D vertical profile support (`p_vertical`, `VerticalDistribution`) on `PointSourceEmissionInventory`, top-layer altitude clamping (`kemit=1` / `ICON-ART` mass conservation), Middle East country-aware weekend regimes (`temporal.py`), and 27-species `CB05` `WriterIconArt`.
- `config.yaml`: Centralized runtime paths, cluster MPI rank profiles (`local_workstation`, `azure_rccg`, `shaheen`), and THOFA / full-year 2023 run metadata.
- `cli/`:
  - `generate_wrfchemi.py`: Domain-agnostic WRF-Chem emission generator deriving LCC grid parameters directly from `geo_em.d0*.nc`, with `--vertical-mode surface|elevated` (`kemit=8`), `--day-workers auto`, and memory-aware concurrency.
  - `generate_icon_emissions.py`: Unstructured ICON-ART netCDF-4 emission generator (`tracer` 11-species & `cb05` 27-species via `output_model=ICON_ART`), supporting both `--vertical-mode surface` and `--vertical-mode elevated` (`num_dims="3"`, `kemit=8` AGL slabs with `height_magl` & `height_bot_magl` via `WriterIconArt`, paired with `EI_configuration_ICON_ART*_2023_elevated.csv`).
  - `build_climatology_2023.py`: 366-day 2023 baseline fallback NetCDF builder per WRF domain.
  - `validate_mosaic.py`: Phase D automated mosaic audit verifying cross-table invariants, mutual exclusions, zero-leak spatial masking (`--deep`), and regional mass budgets.
- `conf/`: HERMES `.conf` run configs and `EI_configuration_*.csv` inventory tables (`*_2023*.csv`, `*_ICON_ART*2023.csv`, legacy `*_AQABA_WRF_Chem_2017.csv`).
- `data/`: Speciation (`Speciation_profile_radm2_madesorgam_WRF_CHEM_OPER.csv`, legacy `*_AQABA*.csv`, `Speciation_profile_ICON_ART*.csv`), Middle East weekly temporal (`TemporalProfile_Weekly_islamic.csv`), vertical (`Vertical_profile.csv` including `V001..V009`), `global_attributes.csv`, and symlinked `gadm_country_mask/`.
- `downloading/`: Dataset downloaders (`download_edgar_flx_nc.py`, `download_edgar_monthly_nc.py`, `download_CAMS_GFAS.py`, `download_fioletov_so2_v2.py`, `download_viirs_flaring.py`, `download_iasi_nh3_v4.py`, `download_cams_glob_ship_ads.py`).
- `preproc/`: Inventory preprocessing scripts (`edgar_v81_preproc.py`, `edgar_monthly_disagg_preproc.py`, `gfas12_preproc.py`, `fioletov_so2_v2_preproc.py`, `viirs_flaring_bc_preproc.py`, `iasi_nh3_v4_preproc.py`, `cams_glob_ship_v33_preproc.py`, `cams_glob_ship_v32_preproc.py`, `cams_glob_ship_v32_voc_preproc.py`, `omi_htapV2_preproc.py`, `wiedinmyer_preproc.py`).
- `tests/`: Automated `unittest` suite covering Middle East weekend regimes, Phase D mosaic validator checks, and 3D point-source regridding/vertical allocation (`test_middle_east_temporal.py`, `test_mosaic_validator.py`, `test_point_sources_and_updates.py`).
- `jobs/` & `postproc/`: Unified Slurm (`srun`) + local (`mpirun`) execution scripts and diagnostic utilities.

## Environment Setup

```bash
git submodule update --init --recursive
mamba env create -f environment.yml
mamba activate py311_hermes
pip install --no-deps -e ./models/hermesv3_gr
```

## External Data Layout (`/HDD1/Data/emissions`)

Large emission datasets live under `/HDD1/Data/emissions`, with HERMES input/output wiring under `/HDD1/Data/emissions/hermes`:

- `/HDD1/Data/emissions/hermes/HERMES_IN/`: symlinks `conf/`, `data/global_attributes.csv`, `data/profiles/`, and hosts `data/gadm_country_mask/`.
- `/HDD1/Data/emissions/hermes/datasets/`: symlinks raw/preprocessed inventories:
  - `ecmwf/gfas` -> CAMS-GFAS daily point plume-injection NetCDFs
  - `EDGAR/{2024_GHG,v81_AP,v81_VOC}` -> 2D monthly disaggregated (plus yearly) EDGAR NetCDFs
  - `FIOLETOV_SO2_v2` -> v2 (2005–2025) `power`/`oil_gas`/`smelter` `SO2` catalogs + 30/50/90 km masked monthly EDGAR backgrounds
  - `viirs_flaring` -> EOG VIIRS Nightfire `MYC25Q4` (2012–2025) native point-source flaring `BC` CSVs
  - `IASI_NH3_v4` -> ESA/ULB `ANNI-NH3` v4 (2008–2023) industrial & agricultural point `NH3` CSVs + 25 km masked monthly EDGAR backgrounds
  - `cams_glob_shipv32` / `cams_glob_shipv33` -> CAMS-GLOB-SHIP daily 0.1° shipping + HTAPv3-speciated VOCs
  - `ucar` (Wiedinmyer open waste burning), `bourtsoukidisetal` (Red Sea trace gases), `OMI-HTAP` / `IASI` / `caseiroetal` (kept for 2017 AQABA legacy runs)
- `/HDD1/Data/emissions/hermes/HERMES_OUT/`: WRF-Chem/ICON-ART NetCDFs, per-rank `logs/`, and cached `auxiliary_files/`.

## v4 Operational Mosaic Architecture (2023+)

1. **2D Monthly EDGAR (`edgar_monthly_disagg_preproc.py`) & `PRO_FFF` `CH4` Deduplication**:
   - Monthly disaggregated grids (`EDGAR_2024_GHG` 2023, `EDGARv81_AP` 2022, `EDGARv81_VOC` 2022) capture cell-dependent seasonal spatial shifts (e.g., coastal summer desalination/cooling vs inland winter heating) rather than applying a spatially uniform regional factor.
   - In JRC `EDGAR_2024_GHG`, `PRO_FFF` ("Fuel exploitation") is the aggregate parent of `PRO_COAL` + `PRO_OIL` + `PRO_GAS`. Therefore `EDGAR_2024_GHG;pro_fff` **MUST** map strictly to `co2` (`E702`) whenever `pro_coal`/`pro_gas`/`pro_oil` (`ch4` + `E701`) are active, eliminating a `2.00x` (`+45.9%` domain-total) `CH4` double counting.
2. **Satellite Point/Elevated `SO2` (`FIOLETOV_SO2_v2`) + Masked EDGAR Backgrounds**:
   - Uses `Catalogue_SO2_2025.xls` (2023) split by physical stack sector (`power -> V001`, `oil_gas -> V006`, `smelter -> V002`) alongside 30/50/90 km fitting-radius-masked monthly `EDGARv81_AP` `SO2` backgrounds (`edgar_bg_power`, `edgar_bg_ind_oil`, `edgar_bg_surface`).
3. **Resolution-Independent 3D Point-Source Gas Flaring BC (`viirs_flaring`)**:
   - Replaces gridded 2017 `caseiro` (`0.025°` SLSTR) in operational 2023+ tables with EOG VIIRS Nightfire `MYC25Q4` (Zenodo `23091822`, 2012–2025, `0.57 g BC m^-3`), ingested as `source_type = point` with 3D vertical injection (`p_vertical = V006`, e.g., `k3=19.3%`, `k4=13.8%`) so mass allocation is invariant to WRF/ICON mesh resolution (`1,150` flares, `29.104 kt BC/yr` in THOFA for 2023).
4. **Satellite Point `NH3` (`IASI_NH3_v4`) + 25 km Masked EDGAR Backgrounds**:
   - ESA World-Emission / ULB ANNI-NH3 v4 (2023) provides native `point` CSVs (`nh3_industrial` with `V002` in elevated mode, `nh3_agriculture` at surface), paired with monthly `EDGARv81_AP` 25 km haversine-masked backgrounds (`nh3_edgar_bg_ind`, `nh3_edgar_bg_agri`) and `NH3`-cleared speciation profiles (`E4833, E4835, E4839, E4841`).
5. **Open Waste Burning (`wiedinmyer`) & Daily Shipping (`CAMS-GLOB-SHIP_v33`)**:
   - Keeps `wiedinmyer` (`active=1`, `E009`) because `EDGARv81_AP;swd_inc` covers only controlled municipal/industrial incinerators (`0.004 kt CO/yr` vs `103.20 kt CO/yr` open burning in THOFA).
   - Operational 2023+ tables use **`CAMS-GLOB-SHIP_v33`** (`ref_year=2023`, ADS `2023–2024`, marine stack profile `V009`). `preproc/cams_glob_ship_v33_preproc.py` fixes an ECCAD `v3.3` `+0.10°` northward latitude header shift (`[-89.85..+90.05]` -> true `0.1°` centers `[-89.95..+89.95]`, bounds `[-90..+90]`) so maritime shipping stays in Suez/Gibraltar/Hormuz lanes and aligns identically with EDGAR's ESMF grid.
6. **Middle East Country-Aware Weekends & Elevated Vertical Profiles**:
   - `temporal.py` assigns per-cell ISO-3166 + simulation-year weekday/weekend regimes (`THU_FRI` Iran/Afghanistan, `FRI_SAT` Saudi Arabia/Qatar/Kuwait/Bahrain/Oman/Iraq, `SAT_SUN` UAE since Jan 2022).
   - Elevated `kemit=8` tables keep fugitive `CH4` (`pro_gas/oil/coal`) at layer 1 while distributing power (`V001`), industrial/smelter (`V002`), flaring/refineries (`V006`), VOC extraction (`V008`), and shipping (`V009`) aloft.
7. **Legacy 2017 AQABA Calibration vs Operational Defaults**:
   - `30*bc` (`E199`) and `15*nh3` (`E833`) are isolated strictly to `Speciation_profile_*_AQABA*.csv`, `hermes_AQABA_2017.conf`, and `EI_configuration_AQABA_WRF_Chem_2017.csv`.
   - Operational configs (`*_OPER.csv`, `*_2023*.csv`) use unscaled `1*bc` and `1*nh3`, while **always preserving `(pm25 - oc) -> E_ECJ + E_ECI` without separate `bc`** (unspeciated PM2.5 = soot; prevents EC double counting per Osipov et al., 2022).

## Verification & Mosaic Audit

Run unit tests and the Phase D validator after any table/preprocessor edit:

```bash
/home/osipovs/apps/miniforge3/envs/py311_hermes/bin/python -m unittest discover -s tests -q
/home/osipovs/apps/miniforge3/envs/py311_hermes/bin/python cli/validate_mosaic.py \
  --deep --date 2023-06-02 \
  --cross-table conf/EI_configuration_WRF_Chem_2023_elevated.csv
```
