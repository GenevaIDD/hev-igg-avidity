# Data dictionary `final_paper/data/`

De-identified data used for HEV IgG avidity analyses.

---

## `dat.csv` — analysis dataset (1007 rows × 32 columns, one row per participant)

| # | Column | Type | Units / values | Definition |
|---|--------|------|----------------|------------|
| 1 | `pat_id` | integer | 1…1007 | Participant ID: a sequential integer that links `dat.csv` to `plates.csv`. See the note below. |
| 2 | `case` | character | `HEV-Confirmed Case`, `HEV-Negative Case` | HEV case status: confirmed = IgM ELISA-positive and/or PCR-positive at any visit; otherwise test-negative. |
| 3 | `is_case` | integer | 0, 1 | 1 if `case == "HEV-Confirmed Case"`, else 0 |
| 4 | `vax` | factor | `Vaccinated`, `Non-Vaccinated` | Vaccinated = ≥1 effective HEV vaccine dose (`doses_effective > 0`). |
| 5 | `doses_effective` | numeric | 0–3 | Number of effective HEV vaccine doses. |
| 6 | `age` | numeric | years (1 dp) | Age at enrollment, rounded to 1 decimal place. Modelled as a natural cubic spline `ns(age, 4)`. |
| 7 | `age_group_simple` | factor | `0–5 years`,`6–10 years`,`11–15 years`,`16–39 years`,`40+ years` | Age band; defines sampling weights (the avidity subsampling was stratified on these bands) |
| 8 | `id_sex` | character | `Female`, `Male` | Sex |
| 9 | `baseline_igg_result` | character | `Positive`,`Negative`,`Indeterminate` | Baseline anti-HEV IgG ELISA result. |
| 10 | `baseline_igm_result` | character | `Positive`,`Negative`,`Indeterminate` | Baseline anti-HEV IgM ELISA result. |
| 11 | `avidity_mean_v1` | numeric | % (0–100) | Baseline IgG avidity index: mean urea-wash OD of the two wells ÷ mean regular-wash OD of the two wells × 100, capped at 100 (`avidity_mean` in `plates.csv`). `NA` if avidity not measured. |
| 12 | `avidity_mean_v2` | numeric | % (0–100) | Follow-up IgG avidity index, calculated as for `avidity_mean_v1`. `NA` if no follow-up avidity. |
| 13 | `wantai_od_v1` | numeric | OD (450 nm) | Baseline anti-HEV IgG OD in the avidity run (regular wash, mean of duplicates), at the dilution in `wantai_od_dilution_v1`. `NA` if avidity not measured. |
| 14 | `wantai_od_dilution_v1` | integer | 1:x | Sample dilution of the baseline avidity run, chosen to bring the OD into the assay's working range (0.5–2.7). |
| 15 | `high_avidity_baseline` | factor | `Low`,`High` | Baseline avidity dichotomised at 50% (High = ≥50%). `NA` if no avidity measured. |
| 16 | `high_avidity_fup` | factor | `Low`,`High` | Follow-up avidity dichotomised at 50%. |
| 17 | `high_avidity` | logical | `TRUE`/`FALSE`/`NA` | Primary exposure. `TRUE` = mature immunity (IgG-positive & avidity ≥50%); `FALSE` = no evidence of prior immunity (IgG-negative, or IgG-positive & avidity <50%); `NA` = IgG-positive but avidity not measured, or IgG-indeterminate (n = 2). |
| 18 | `pcr_pos_any` | character | `Positive`,`Negative` | HEV RNA (PCR) positive at any visit. |
| 19 | `plasmapcr_mikrogen_vl_1_clean` | numeric | IU/mL | Baseline HEV viral load. `NA` if not measured. |
| 20 | `case_altresult` | numeric | U/L | Alanine aminotransferase (ALT). |
| 21 | `case_bilirb` | numeric | mg/dL | Total bilirubin. |
| 22 | `delay_to_care` | numeric | days | Days from symptom onset to baseline/clinical presentation (baseline − onset). |
| 23 | `delay_to_fup` | numeric | days | Days from symptom onset to the follow-up visit (follow-up − onset). Used for avidity-maturation timing. `NA` if either date is missing; five impossible negative values (about −732,000 days, probably from an invalid date) are also set to `NA`. |
| 24 | `delay_bin` | factor | `0-5 days`,`6-30 days`,`31-100 days` | Binned `delay_to_care`. |
| 25 | `logmean_mfi_t1` | numeric | log10 MFI | Baseline IgG concentration on the log10 scale (Luminex median fluorescence intensity, ORF2 Wantai, 1/1000). |
| 26 | `above_uloq` | logical | `TRUE`/`FALSE`/`NA` | Baseline IgG MFI is above the plate's upper limit of quantification (assay saturated). From the Luminex standard-curve; `NA` if the sample has no standard-curve record. |
| 27 | `below_lloq` | logical | `TRUE`/`FALSE`/`NA` | Baseline IgG MFI is below the plate's lower limit of quantification. `NA` if no standard-curve record. |
| 28 | `ratio` | numeric | — | Baseline IgG MFI relative to the plate ceiling (`mfi / std_mfi_max`). `NA` if no standard-curve record. |
| 29 | `case_malaria` | character | `Positive`,`Negative` | Malaria rapid diagnostic test (competing jaundice cause). |
| 30 | `case_hbsag` | character | `Positive`,`Negative` | Hepatitis B surface antigen (competing cause). |
| 31 | `plasmapcr_result_hav` | character | `Positive`,`Negative` | Hepatitis A virus PCR (competing cause). |
| 32 | `plasmapcr_result_hbv` | character | `Reactive`,`Non reactive` | Hepatitis B virus PCR (competing cause). |

---

## Note on `pat_id`

`pat_id` is a sequential integer that replaces the real study ID. Treat it,
together with age and sex, as quasi-identifying and do not attempt linkage. The integer↔real-ID lookup is held privately and is not part
of this repository.

---

## `plates.csv` — avidity ELISA plate data (521 rows × 16 columns, one row per sample or control per plate)

Runs of the Wantai IgG avidity ELISA from which the reported avidity values are taken (36 plates). Each sample was tested in duplicate with a regular wash and with a urea wash. Each plate carries a negative control, a positive control and a standard. Run dates, plate labels and operator are not included. On plate 12, the column-1 strip (wells A1–H1) was lost during washing and never read. The three controls in A1–C1 have that regular-wash OD set to `NA`, and their avidity is computed from the wells that were read. The participant samples planned for D1–H1 were re-run on later plates, so they have no plate-12 row.

| # | Column | Type | Units / values | Definition |
|---|--------|------|----------------|------------|
| 1 | `plate` | integer | 1…36 | Plate number. |
| 2 | `sample_type` | character | `participant`,`neg`,`pos`,`standard` | Participant sample, negative control, positive control or standard. |
| 3 | `pat_id` | integer | 1…1007 | Participant ID, same as in `dat.csv`. `NA` for controls. |
| 4 | `visit` | integer | 1, 2 | 1 = baseline, 2 = follow-up. `NA` for controls. |
| 5 | `dilution` | integer | 1:x | Sample dilution on this plate. Negative and positive controls are undiluted (`1`); the standard is at 1:1100. |
| 6 | `od1_regular` | numeric | OD (450 nm) | Duplicate 1, regular wash. |
| 7 | `od2_regular` | numeric | OD (450 nm) | Duplicate 2, regular wash. |
| 8 | `od1_urea` | numeric | OD (450 nm) | Duplicate 1, urea wash. |
| 9 | `od2_urea` | numeric | OD (450 nm) | Duplicate 2, urea wash. |
| 10 | `avidity_1` | numeric | % | Ratio for duplicate 1: `od1_urea / od1_regular × 100`. Not an avidity index and not used in any analysis: which urea-wash well pairs with which regular-wash well is arbitrary, so the only avidity index is `avidity_mean`. `NA` when both ODs are 0 or an OD is missing (including wells not read: plate 12, column 1); `Inf` when only the regular OD is 0 (controls only). |
| 11 | `avidity_2` | numeric | % | Ratio for duplicate 2: `od2_urea / od2_regular × 100`. Not used in any analysis, as for `avidity_1`. `NA`/`Inf` as for `avidity_1`. |
| 12 | `avidity_mean` | numeric | % | Avidity index: mean urea OD / mean regular OD × 100. `NA`/`Inf` as for `avidity_1` (negative controls, and one follow-up sample with missing urea ODs). Can exceed 100%; `avidity_mean_v1` and `avidity_mean_v2` in `dat.csv` cap it at 100. |
| 13 | `well_1_regular` | character | e.g. `E1` | Plate well, duplicate 1, regular wash. |
| 14 | `well_2_regular` | character | | Plate well, duplicate 2, regular wash. |
| 15 | `well_1_urea` | character | | Plate well, duplicate 1, urea wash. |
| 16 | `well_2_urea` | character | | Plate well, duplicate 2, urea wash. |
