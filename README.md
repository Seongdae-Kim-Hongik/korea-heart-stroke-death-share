# Heart disease versus stroke deaths in South Korean districts, 2011–2024

Analysis code for a district-level study of the share of heart disease deaths (ICD-10 I20–I51) among heart plus cerebrovascular deaths (I60–I69) in 229 South Korean districts, 2011–2024, with an ischaemic heart disease (I20–I25) definition as a check.

This repository contains **code only**. No data, derived panels, adjacency files or result tables are included.

## Data sources (public)
- Statistics Korea (KOSIS) DT_1B34E13: deaths by cause, sex and district of residence.
- KOSIS DT_1B34E01: national deaths by cause, sex and 5-year age group.
- Resident registration population by district, sex and 5-year age group.
- District covariates from the Korea Community Health Survey, the National Health Insurance Service, the National Basic Livelihood Security statistics, the Population and Housing Census and KOSIS local indicators.

## Environment variables
`WORK_DIR` (working folder), `PANEL_DIR` and `PANEL_ROOT` (district covariate panel and code tables), `DEATHS_PARQUET` (district deaths by cause), `NATIONAL_CSV` (national deaths by cause, sex and age), `CODE_TABLE` (229-district code table) and `SHP` (district boundary file, maps only).

## Order
1. `code/01_raw_celljoin_E.py`: links district death counts to the 229 districts and computes sex- and age-standardised expected heart deaths.
2. `code/02_panel_spec.py`: builds the model panel (outcome, trials, offset = logit of the expected share, standardised covariates and trend terms).
3. `code/03_composition_gate.py`: national and provincial composition checks before modelling.
4. `kit/`: fitting kit. `kit_prepare.py` fixes the model list and checksums, `kit_drive.py` runs the R-INLA models in `kit/models.csv` through `kit_fit.R`, `kit_check.py` checks completeness and `kit_summary.py` writes the summaries. `kit/config.json` holds the hypothesis variables, controls and robustness criteria.
5. `code/05_descriptive.py`: national shares, quasi-binomial trends and district observed-to-expected changes.
6. `code/06_fig1_national.py`, `code/07_figs23.py`: figures.

Python 3 (pandas, NumPy, statsmodels, geopandas, matplotlib); R 4.6 with INLA 25.10.19.

## Licence
MIT.
