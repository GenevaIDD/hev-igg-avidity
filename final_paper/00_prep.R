# =============================================================================
# 00_prep.R  —  Analysis-ready data for the HEV avidity paper (standalone loader)
# =============================================================================
#
# Self-contained data step for the published companion repo. It reads ONE bundled,
# de-identified CSV (final_paper/data/dat.csv) and leaves two data frames in the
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
# The bundled CSV holds only the columns the paper and supplement consume and
# carries sequential integer patient IDs (no real IDs, no dates). The supplement's
# assay-variability section also reads data/plates.csv; the render needs no other
# data. Run with the repo root as the working directory (here::here()).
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

dat <- readr::read_csv(here::here("final_paper/data/dat.csv"),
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
    case_bilirb           = setLabel(case_bilirb, "Total bilirubin (mg/dL)"))

# =============================================================================
# 4. Avidity-tested IgG-positive subset (one row per patient)
# =============================================================================
# The samples on which avidity was actually measured — a straight filter of `dat`
# (the original per-sample dilution columns are not used by the paper).

tab1_dat <- dat |>
  filter(baseline_igg_result == "Positive", !is.na(avidity_mean_v1))

# ---- supplementary figure / table numbering ---------------------------------
# Every heading, caption and cross-reference takes its number from here (s_lab /
# s_num), in both documents, so none is typed by hand. Reorder this vector if a section moves -- and move
# the section in supplement.qmd to match, or the document stops reading in
# numeric order.
# ALL FIGURES FIRST, THEN ALL TABLES, and within each group in
# order of first mention in the MANUSCRIPT. supplement.qmd has one "Supplementary
# Figures" section and one "Supplementary Tables" section in that order, so the
# document reads S1, S2, S3 ... straight through. The manuscript is not in this
# repo, so the order is maintained by hand.
supp_items <- c(
  # ---- FIGURES (S1-S8) ------------------------------------------------------
  dilution = "Figure",        # Methods: dilution-factor check
  assay_var = "Figure",       # Methods: plate standard / inter-plate variability
  assay_qc = "Figure",        # Methods: urea antigen-integrity check
  avid_dist = "Figure",       # Methods: alternative avidity thresholds
  dag = "Figure",             # Methods: causal diagram
  seroprev = "Figure",        # Results: seroprevalence by age
  maturation = "Figure",      # Results: avidity maturation over time
  mfi_vl = "Figure",          # Results: IgG concentration vs viral load
  # ---- TABLES (S1-S14) ------------------------------------------------------
  dag_counts = "Table", dag_paths = "Table",  # Methods: d-separation
  weights = "Table",          # Methods: sampling weights
  # Representativeness of the avidity-tested test-negatives
  ctrl_bands = "Table", ctrl_comp = "Table",
  ctrl_age = "Table", ctrl_alt = "Table",
  misclass = "Table",         # Methods: differential misclassification
  chars = "Table",            # Results: avidity-tested participants
  reinf_delay = "Table",      # Results: reinfection fraction by delay
  protection = "Table",       # Results: protection models
  thresholds = "Table",       # Results: threshold sweep
  alt_dist = "Table", alt_prot = "Table")    # Results: competing causes
# Figures and tables are numbered in SEPARATE sequences, each starting at S1, so
# the supplement has Figures S1-S8 and Tables S1-S14. A number is therefore only
# meaningful with its kind: write "Supplementary Table S5", never "S5" alone,
# and use s_lab() rather than s_num() wherever the kind is not already in the
# surrounding text.
s_num <- function(key) { stopifnot(key %in% names(supp_items))
  kind <- supp_items[[key]]
  same <- names(supp_items)[supp_items == kind]
  paste0("S", match(key, same)) }
s_lab <- function(key) paste(supp_items[[key]], s_num(key))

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
