# How much of South Korea's shift from stroke to heart disease deaths comes from heart disease outside ischaemic heart disease? Analysis code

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

## Folder names
Scripts read and write the following sub-folders of the working folder (`WORK_DIR`, or the study folder for the kit):
`code_tables/` (district code map `KOSIS_C2_229_map.csv`), `data_checks/` (cell table `01_raw_cells_CIRC_E.csv`, `20_VIF.csv`, `21_variable_cell_status.csv`), `checks/` (`03_national_composition.csv`), `descriptive/` (tables T1-T4 and `00_descriptive_summary.txt`), `figures/`, and for the kit `lists/` (frozen model list, signatures, denominators, `allow.txt`), `results/` (one folder per model), `records/` (logs, locks, `done.json`) and `summary/` (`coefficients_by_model.csv`, `main_model.csv`, `robustness_counts.csv`, `fit_all.csv`, `likelihood_comparison.csv`, `predictive_check_CPO_PIT.csv`).
Model roles in `kit/models.csv`: `main`, `alternative`, `sensitivity`, `structure`, `negative_control`, `likelihood_comparison`.
Expected input files under `PANEL_ROOT` and `PANEL_DIR`: `04_panel/sex_age_population_229x14_v1.csv`, `02_boundary/DB_229_codes.csv`, `common_covariates_v2.csv` and `common_covariates_v2_cell_status.csv`.
Value labels of the KOSIS source files (for example the sex labels for total, male and female, and the "number of deaths" item) stay in Korean in `code/01_raw_celljoin_E.py` and `code/03_composition_gate.py` because they must match the source files; the same holds for district keys in `code/02_panel_spec.py`.

Python 3 (pandas, NumPy, statsmodels, geopandas, matplotlib); R 4.6 with INLA 25.10.19.

## Licence
MIT.
