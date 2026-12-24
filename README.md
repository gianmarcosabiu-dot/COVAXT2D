# Albuminuria and antibody response to SARS-CoV-2 mRNA vaccination in type 2 diabetes

R code and aggregate results for a secondary analysis of the type 2 diabetes cohort of the CoVaxT1D study (ClinicalTrials.gov NCT04905823).

## Files

| File | Content |
|---|---|
| `analysis_covax_albuminuria.R` | Full analysis: derived variables, participant flow, tables, models, figure |
| `results.txt` | Output of the script (aggregate results only) |
| `figure1.png` | Figure 1 of the letter |
| `flags_template.csv` | Format of the participant-level flag file (invented IDs) |

**Individual participant data are not included** because they contain sensitive health information. They are available from the corresponding author on reasonable request, subject to ethics committee requirements.

## Running the analysis

R 4.3.3 with `readxl`, `dplyr`, `survival`, `mice`, `ggplot2`, `openxlsx`, and `sandwich`.

```
Rscript analysis_covax_albuminuria.R database.xlsx flags.csv output
```

The script stops if the analyzed sample does not match the expected counts (138 analyzed, 105 with KDIGO-recognized albuminuria measures).

## Input

`database.xlsx`, sheet `T2D`, column names in row 2, one participant per row. Column names are in Italian; the main ones are:

| Column | Meaning |
|---|---|
| `Sesso`, `Data di nascita`, `Età (anni)` | Sex, date of birth, age |
| `Vaccino`, `Data 1a dose` | Vaccine, date of first dose |
| `Ab basale ≥0,8 U/mL` | Positive baseline anti-spike titer (0/1) |
| `T1 dopo 1a dose`, `T2 dopo 2a dose` | Anti-spike titer after first and second dose, U/mL |
| `Creatinina (mg/dL)`, `Data creatinina` | Serum creatinine and date |
| `ACR riportato dal lab (mg/g)` | Albumin-to-creatinine ratio, or conventional category value (10, 100, 1000) for categorical measures |
| `Albumina urinaria (mg/L)`, `Creatinina urinaria (mg/dL)`, `Peso specifico urine`, `Data urine` | Urinary albumin, creatinine, specific gravity, date |
| `HbA1c (mmol/mol)`, `Data HbA1c` | HbA1c and date |
| `Durata diabete (anni)`, `BMI`, `Insulina`, `SGLT2i`, `ACEi`, `ARB`, ... | Clinical variables and treatments (0/1) |

`flags.csv` has two columns, `id` and `flag`. Flags: `duplicate_no_data`, `prior_covid`, `immunosuppression` (exclusions); `categorical_measure`, `borderline_concentration`, `hba1c_outlier` (used in secondary and sensitivity analyses).

## Prespecification

The analysis plan was finalized on 22 December 2026, before the final analysis but after an interim analysis of the first 90 participants had shown the association. Analyses labeled "Additional" in the output were not in the plan.

## Use of AI

The code was written with the assistance of Claude (Anthropic) and reviewed by the authors.
