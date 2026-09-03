# =============================================================================
# 00_prep.R  —  Analysis-ready data for the HEV avidity paper (standalone loader)
# =============================================================================
#
# Self-contained data step for the published companion repo. It reads ONE bundled,
# de-identified CSV (R/final_paper/data/dat.csv) and leaves two data frames in the
# environment, exactly as the original pipeline did:
#
#   dat       — ALL enrolled participants with a baseline IgG result
#               (IgG-negative and IgG-positive), one row per patient (N = 1007).
#               Analytic population for the protection models.
#
#   tab1_dat  — the IgG-positive, avidity-tested subset (one row per patient),
#               i.e. the samples on which avidity was actually measured (N = 366).
#
# It also defines the p-value formatter (fmt_p) used throughout.
#
# The bundled CSV is produced by R/make_minimal_data.R from the raw OneDrive
# sources; it holds only the columns the paper and supplement consume, carries
# sequential integer patient IDs (no real IDs, no dates), and is the ONLY data
# input the render needs. There is no dependency on OneDrive, setPaths.R, or the
# rest of the repo. Run with the repo root as the working directory (here::here()).
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(table1)      # setLabel(), table1()
})

# ---- helper: consistent p-value formatting ----------------------------------
# "p < 0.001" for small p, "p = X.XXX" (3 d.p.) otherwise. Vectorised via
# ifelse() so it works inside mutate() as well as on scalars.
fmt_p <- function(p, eps = 0.001) {
  ifelse(p < eps, "p < 0.001", paste0("p = ", sprintf("%.3f", p)))
}

# =============================================================================
# 1. Load the bundled, de-identified data
# =============================================================================

dat <- readr::read_csv(here::here("R/final_paper/data/dat.csv"),
                       show_col_types = FALSE)

# =============================================================================
# 2. Restore factor typing lost to CSV round-tripping
# =============================================================================
# Column CONTENT is authoritative; only ordered factor levels need re-asserting
# so that models, weights, and figures see the same reference levels the original
# derivation used. (Logical/numeric columns are parsed correctly by readr.)

dat <- dat |>
  mutate(
    vax                   = factor(vax, levels = c("Vaccinated", "Non-Vaccinated")),
    # Order age bands by their leading number, taking the label strings straight
    # from the data. Hard-coding them risked an en-dash/encoding mismatch with the
    # CSV that silently turned bands into NA (and broke the sampling weights).
    age_group_simple      = factor(age_group_simple, levels = {
                                     lv <- unique(age_group_simple); lv <- lv[!is.na(lv)]
                                     lv[order(as.integer(sub("[^0-9].*", "", lv)))] }),
    high_avidity_baseline = factor(high_avidity_baseline, levels = c("Low", "High")),
    high_avidity_fup      = factor(high_avidity_fup,      levels = c("Low", "High")),
    delay_bin             = factor(delay_bin,
                                   levels = c("0-5 days", "6-30 days", "31-100 days")))

# =============================================================================
# 3. Variable labels (used by table1())
# =============================================================================

dat <- dat |>
  mutate(
    age                   = setLabel(age, "Age (years)"),
    age_group_simple      = setLabel(age_group_simple, "Age group"),
    id_sex                = setLabel(id_sex, "Sex"),
    pcr_pos_any           = setLabel(pcr_pos_any, "PCR result"),
    baseline_igm_result   = setLabel(baseline_igm_result, "Baseline IgM result"),
    baseline_igg_result   = setLabel(baseline_igg_result, "Baseline IgG result"),
    delay_bin             = setLabel(delay_bin, "Time from symptom onset to clinical presentation"),
    avidity_mean_v1       = setLabel(avidity_mean_v1, "Baseline avidity index (%)"),
    avidity_mean_v2       = setLabel(avidity_mean_v2, "Follow-up avidity index (%)"),
    high_avidity_baseline = setLabel(high_avidity_baseline, "Avidity level at baseline (High = ≥50%)"),
    high_avidity_fup      = setLabel(high_avidity_fup, "Avidity level at follow-up (High = ≥50%)"),
    case_altresult        = setLabel(case_altresult, "ALT (U/L)"),
    case_bilirb           = setLabel(case_bilirb, "Total Bilirubin (µmol/L)"))

# =============================================================================
# 4. Avidity-tested IgG-positive subset (one row per patient)
# =============================================================================
# The samples on which avidity was actually measured — a straight filter of `dat`
# (the original per-sample dilution columns are not used by the paper).

tab1_dat <- dat |>
  filter(baseline_igg_result == "Positive", !is.na(avidity_mean_v1))

# ---- sanity report ----------------------------------------------------------
message(sprintf("00_prep.R: dat = %d participants (%d IgG+, %d IgG-, %d indeterminate)",
                nrow(dat),
                sum(dat$baseline_igg_result == "Positive", na.rm = TRUE),
                sum(dat$baseline_igg_result == "Negative", na.rm = TRUE),
                sum(dat$baseline_igg_result == "Indeterminate", na.rm = TRUE)))
message(sprintf("00_prep.R: tab1_dat = %d avidity-tested IgG+ participants (%d cases, %d non-cases)",
                nrow(tab1_dat),
                sum(tab1_dat$case == "HEV-Confirmed Case"),
                sum(tab1_dat$case == "HEV-Negative Case")))
