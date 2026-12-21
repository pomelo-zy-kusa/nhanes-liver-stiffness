# How partial elastography examinations change estimates of elevated liver stiffness in US adults

This repository reproduces the statistical analyses and figures for two separate NHANES cross-sectional samples. The reference rule requires a complete examination. The expanded rule also accepts partial examinations with a reported median. Outcomes are weighted proportions at or above 8 and 12 kPa. Changes and contributions are in percentage points.

## Inputs

Obtain the original SAS transport files from the National Center for Health Statistics. Save the six files with the names below in a local data/ folder, or pass the location with --data. Do not convert the files. Each link is paired with the corresponding codebook. The script checks all SHA-256 digests in analysis/hashes.txt before analysis. If CDC revises a file, investigate the change before updating the reference checksums.

| Survey | File | Documentation |
|---|---|---|
| 2017–March 2020 | [P_DEMO.xpt](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/P_DEMO.xpt) | [Codebook](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/P_DEMO.htm) |
| 2017–March 2020 | [P_BMX.xpt](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/P_BMX.xpt) | [Codebook](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/P_BMX.htm) |
| 2017–March 2020 | [P_LUX.xpt](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/P_LUX.xpt) | [Codebook](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/P_LUX.htm) |
| August 2021–August 2023 | [DEMO_L.xpt](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/DEMO_L.xpt) | [Codebook](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/DEMO_L.htm) |
| August 2021–August 2023 | [BMX_L.xpt](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/BMX_L.xpt) | [Codebook](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/BMX_L.htm) |
| August 2021–August 2023 | [LUX_L.xpt](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/LUX_L.xpt) | [Codebook](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/LUX_L.htm) |

## Run

Use a writable extracted directory. Tested on macOS with Python 3.12.14. From the repository root run the following commands in a fresh environment.

    python3 -m venv .venv
    source .venv/bin/activate
    python -m pip install -r requirements.txt
    python reproduce.py --data ./data

To run the additional R check, use the following command **instead of** the last line, with Rscript on PATH and the R packages foreign and survey installed.

    python reproduce.py --data ./data --r

The reference R environment used R 4.6.2 and survey 4.5. See rcheck/session.txt for versions. For numerical results alone, append --no-figures. To supply a TrueType font that contains the ≥ glyph, set NHANES_FONT to its path. Do not use Python optimization flags. The analysis never downloads or uploads data.

## Outputs and checks

Each run creates a new results-* directory. Temporary copies of the six inputs are removed at normal exit. Original data files are never modified. Keep data, virtual environments and generated runs out of version control.

- analysis/counts.csv and estimates.csv contain denominators, estimates, probe comparisons, standardization, and missing BMI scenarios. The 2017 and 2021 labels refer to survey periods, not individual years.
- analysis/effects.csv contains the decomposition by recorded reason and alternative rules for overlapping flags. baseline.csv, flow.csv and overlap.csv describe sample composition and eligibility. control.csv is a frozen aggregate comparator for 20 shared results.
- checks/verification.csv covers 24 contrasts, complex-step derivatives, Taylor and stratified jackknife intervals and deletion ranges. Four reason contrasts use simultaneous Bonferroni intervals. Other intervals are pointwise. The six check files under analysis plus verification.csv must match the 368 reference rows in expected/ to within 1e-7 absolute tolerance.
- checks/Fig1 and Fig2 are written as PDF, PNG and TIFF. Figure 1 contrasts technical and short-fasting contributions. Figure 2 compares observed and standardized BMI contrasts. Plot positions follow the three-decimal display precision of the initial figures. Use unrounded estimates for numerical interpretation.
- With --r, rcheck/R_results.csv contains 248 distinct estimates. absolute_errors.csv compares 288 rows across overlapping reference tables, using tolerance 1e-6 for estimates, Taylor standard errors and interval limits. R reads the six XPT files independently and does not rerun the jackknife.

## Interpretation

Use the period-specific examination weights and survey design variables as implemented. A different inclusion rule changes who contributes a measurement. This comparison cannot separate selection from measurement error or establish diagnostic accuracy. Consult the linked NCHS documentation and follow its data-use conditions. No individual-level records are included in this package.
