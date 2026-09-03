# Data dictionary `R/final_paper/data/`

De-identified data used for HEV IgG avidity analyses.

---

## `dat.csv` — analysis dataset (1007 rows × 30 columns, one row per participant)

| # | Column | Type | Units / values | Definition |
|---|--------|------|----------------|------------|
| 1 | `pat_id` | integer | 1…1007 | Participant ID.|
| 2 | `case` | character | `HEV-Confirmed Case`, `HEV-Negative Case` | HEV case status: confirmed = IgM ELISA-positive and/or PCR-positive at any visit; otherwise test-negative. |
| 3 | `is_case` | integer | 0, 1 | 1 if `case == "HEV-Confirmed Case"`, else 0 |
| 4 | `vax` | factor | `Vaccinated`, `Non-Vaccinated` | Vaccinated = ≥1 effective HEV vaccine dose (`doses_effective > 0`). |
| 5 | `doses_effective` | numeric | 0–3 | Number of effective HEV vaccine doses. |
| 6 | `age` | numeric | years (1 dp) | Age at enrollment, rounded to 1 decimal place. Modelled as a natural cubic spline `ns(age, 3)`. |
| 7 | `age_group_simple` | factor | `0–5 years`,`6–10 years`,`11–15 years`,`16–39 years`,`40+ years` | Age band; defines sampling weights (the avidity subsampling was stratified on these bands) |
| 8 | `id_sex` | character | `Female`, `Male` | Sex |
| 9 | `baseline_igg_result` | character | `Positive`,`Negative`,`Indeterminate` | Baseline anti-HEV IgG ELISA result. |
| 10 | `baseline_igm_result` | character | `Positive`,`Negative`,`Indeterminate` | Baseline anti-HEV IgM ELISA result. |
| 11 | `avidity_mean_v1` | numeric | % (0–100) | Baseline IgG avidity index (mean of replicates). `NA` if avidity not measured. |
| 12 | `avidity_mean_v2` | numeric | % (0–100) | Follow-up IgG avidity index. `NA` if no follow-up avidity. |
| 13 | `high_avidity_baseline` | factor | `Low`,`High` | Baseline avidity dichotomised at 50% (High = ≥50%). `NA` if no avidity measured. |
| 14 | `high_avidity_fup` | factor | `Low`,`High` | Follow-up avidity dichotomised at 50%. |
| 15 | `high_avidity` | logical | `TRUE`/`FALSE`/`NA` | Primary exposure. `TRUE` = mature immunity (IgG-positive & avidity ≥50%); `FALSE` = no evidence of prior immunity (IgG-negative, or IgG-positive & avidity <50%); `NA` = IgG-positive but avidity not measured. |
| 16 | `pcr_pos_any` | character | `Positive`,`Negative` | HEV RNA (PCR) positive at any visit. |
| 17 | `plasmapcr_mikrogen_vl_1_clean` | numeric | IU/mL | Baseline HEV viral load. `NA` if not measured. |
| 18 | `case_altresult` | numeric | U/L | Alanine aminotransferase (ALT). |
| 19 | `case_bilirb` | numeric | µmol/L | Total bilirubin. |
| 20 | `delay_to_care` | numeric | days | Days from symptom onset to baseline/clinical presentation (baseline − onset). |
| 21 | `delay_to_fup` | numeric | days | Days from symptom onset to the follow-up visit (follow-up − onset). Used for avidity-maturation timing. |
| 22 | `delay_bin` | factor | `0-5 days`,`6-30 days`,`31-100 days` | Binned `delay_to_care`. |
| 23 | `logmean_mfi_t1` | numeric | log10 MFI | Baseline IgG concentration on the log10 scale (Luminex median fluorescence intensity, ORF2 Wantai, 1/1000). |
| 24 | `above_uloq` | logical | `TRUE`/`FALSE`/`NA` | Baseline IgG MFI is above the plate's upper limit of quantification (assay saturated). From the Luminex standard-curve; `NA` if the sample has no standard-curve record. |
| 25 | `below_lloq` | logical | `TRUE`/`FALSE`/`NA` | Baseline IgG MFI is below the plate's lower limit of quantification. `NA` if no standard-curve record. |
| 26 | `ratio` | numeric | — | Baseline IgG MFI relative to the plate ceiling (`mfi / std_mfi_max`). `NA` if no standard-curve record. |
| 27 | `case_malaria` | character | `Positive`,`Negative` | Malaria rapid diagnostic test (competing jaundice cause). |
| 28 | `case_hbsag` | character | `Positive`,`Negative` | Hepatitis B surface antigen (competing cause). |
| 29 | `plasmapcr_result_hav` | character | `Positive`,`Negative` | Hepatitis A virus PCR (competing cause). |
| 30 | `plasmapcr_result_hbv` | character | `Reactive`,`Non reactive` | Hepatitis B virus PCR (competing cause). |


---
