# =============================================================================
# 01_models.R  —  Analytical core for the HEV avidity paper
# =============================================================================
#
# Sourced by paper_results.qmd AFTER 00_prep.R. Implements the analysis:
# exposure = prior infection, avidity = a specific-but-insensitive marker of it
# No presentation here (no tables/figures) — only sampling weights,
# fitted models, and the estimates the manuscript reports. Everything is left in
# the environment as named objects and echoed in a validation block at the end.
#
# Sections:
#   1. Sampling weights          -> dat gains `w`; `weight_table`
#   2. Analytic population -> `analytic`, `svy_analytic`
#   3. Protection models         -> `fit_protect_w` (primary), sensitivities
#   4. Threshold sweep           -> `threshold_sweep`
#   5. Misclassification         -> `s_sensitivity`
#   6. Severity models           -> `severity_results` (PCR+ primary + overall)
#   7. Immune landscape by age   -> `immune_landscape`
#   8. Alternative jaundice causes & sensitivity -> `altcause_summary`, `altcause_sensitivity`
#
# Requires: survey, splines.
# =============================================================================

suppressPackageStartupMessages({
  library(survey)
  library(splines)
})

stopifnot(exists("dat"), exists("tab1_dat"))   # from 00_prep.R

# Small helper: turn a fitted (svy)glm + term into a protection estimate
# (1 - OR) with a 95% CI, flipping CI bounds because protection = 1 - OR.
protection_from <- function(fit, term = "high_avidityTRUE") {
  co <- coef(fit)[term]
  ci <- suppressMessages(confint(fit))[term, ]
  tibble::tibble(term = term,
                 OR = unname(exp(co)),
                 OR_lo = unname(exp(ci[1])), OR_hi = unname(exp(ci[2])),
                 protection = unname(1 - exp(co)),
                 prot_lo = unname(1 - exp(ci[2])),   # note the flip
                 prot_hi = unname(1 - exp(ci[1])),
                 p = tryCatch(summary(fit)$coefficients[term, 4], error = function(e) NA_real_))
}

# =============================================================================
# 1. Sampling weights
# =============================================================================
# Only IgG-positive test-negative participants were subsampled for avidity
# (all others entered at 100%). The design weight is N_eligible / n_selected
# within the age band sampling was stratified on (0-5 / 6-10 / 11-15 / 16-39 / 40+).
# Everyone else gets w = 1.

weight_table <- dat |>
  dplyr::filter(case == "HEV-Negative Case", baseline_igg_result == "Positive") |>
  dplyr::group_by(age_group_simple) |>
  dplyr::summarize(eligible = dplyr::n(),
                   selected = sum(!is.na(avidity_mean_v1)),
                   .groups = "drop") |>
  dplyr::mutate(fraction = selected / eligible,
                w_band   = eligible / selected)

dat <- dat |>
  dplyr::left_join(dplyr::select(weight_table, age_group_simple, w_band),
                   by = "age_group_simple") |>
  dplyr::mutate(w = dplyr::if_else(
    case == "HEV-Negative Case" & baseline_igg_result == "Positive",
    w_band, 1))

# tab1_dat is a filtered view of dat but was built before `w` existed; refresh it
# so weighted summaries on the avidity-tested subset can use the same weights.
tab1_dat <- tab1_dat |>
  dplyr::left_join(dplyr::select(weight_table, age_group_simple, w_band),
                   by = "age_group_simple") |>
  dplyr::mutate(w = dplyr::if_else(
    case == "HEV-Negative Case" & baseline_igg_result == "Positive", w_band, 1))

# =============================================================================
# 2. Analytic population for the protection models
# =============================================================================
# All enrolled with OBSERVED exposure — IgG-negative, or IgG-positive with a
# baseline avidity result — who are unvaccinated and presented within 30 days.
# IgG-indeterminate (n=2) are excluded (no defined immune state). high_avidity is
# TRUE (mature IgG) / FALSE (no evidence of prior immunity: IgG-neg OR IgG+ low).

analytic <- dat |>
  dplyr::filter(doses_effective < 1,
                delay_to_care >= 0, delay_to_care < 30,
                baseline_igg_result %in% c("Positive", "Negative"),
                (baseline_igg_result == "Negative" | !is.na(avidity_mean_v1))) |>
  dplyr::mutate(high_avidity = as.logical(high_avidity),
                id_sex = factor(id_sex))

svy_analytic <- svydesign(ids = ~1, weights = ~w, data = analytic)

# =============================================================================
# 3. Protection models
# =============================================================================
# Protection = 1 - aOR for mature IgG vs no evidence of prior immunity.
#
# All three specifications are fit with svyglm() so the CIs are constructed by
# the same machinery (design-based Wald, quasibinomial) and the rows are directly
# comparable — the only differences across rows are the sampling weights and the
# age term, not the inference method. The two "unweighted" rows use a weights = 1
# design. (Fitting them instead as glm(binomial) with profile-likelihood CIs gives
# essentially identical numbers here — the quasibinomial dispersion is ~1, so there
# is no real overdispersion — but it mixes two CI methods, so we avoid it.)
svy_unwt <- svydesign(ids = ~1, weights = ~1, data = analytic)

# Primary: design weights, age as a natural cubic spline (4 df).
fit_protect_w      <- svyglm(is_case ~ high_avidity + ns(age, 4) + id_sex + delay_to_care,
                             design = svy_analytic, family = quasibinomial())

# Sensitivity 1: unweighted, same spline (the unweighted estimate is closer to the null).
fit_protect_unw    <- svyglm(is_case ~ high_avidity + ns(age, 4) + id_sex + delay_to_care,
                             design = svy_unwt, family = quasibinomial())

# Sensitivity 2: unweighted, age linear (matches a simpler linear-age specification).
fit_protect_linear <- svyglm(is_case ~ high_avidity + age + id_sex + delay_to_care,
                             design = svy_unwt, family = quasibinomial())

# Sensitivity 3: CASE DEFINITION — weighted primary spec, but cases restricted to
# PCR-confirmed only (test-negatives unchanged). This drops the IgM-only cases,
# whose status is most ambiguous. The association does not rely on them. The
# restriction removes proportionally more prior-immune cases, so the higher
# estimate is not read as bias removed (see the supplement).
analytic_pcr <- analytic |>
  dplyr::filter(!(is_case == 1 & (is.na(pcr_pos_any) | pcr_pos_any != "Positive")))

fit_protect_pcr <- svyglm(is_case ~ high_avidity + ns(age, 4) + id_sex + delay_to_care,
                          design = svydesign(ids = ~1, weights = ~w, data = analytic_pcr),
                          family = quasibinomial())

protect_primary  <- protection_from(fit_protect_w)   |> dplyr::mutate(model = "Weighted, ns(age,4)")
protect_unw      <- protection_from(fit_protect_unw) |> dplyr::mutate(model = "Unweighted, ns(age,4)")
protect_linear   <- protection_from(fit_protect_linear) |> dplyr::mutate(model = "Unweighted, linear age")
protect_pcr      <- protection_from(fit_protect_pcr) |> dplyr::mutate(model = "Weighted, PCR-confirmed cases only")
protection_specs <- dplyr::bind_rows(protect_primary, protect_unw, protect_linear, protect_pcr)

# Age specification of the primary model: where the spline knots sit, and how
# its fit compares with other choices. ns(age, 4) places 3 interior knots at the
# quartiles of age in the data it is fit to and boundary knots at the youngest
# and oldest age (unweighted quantiles, as ns() computes them). Of the
# specifications compared below (weighted model with age linear = 1 df, or a
# natural spline with 2-5 df), 4 df has the lowest AIC and is used throughout.
# AIC is the design-based AIC of Lumley & Scott (survey:::AIC.svyglm).
age_knots <- list(interior = unname(attr(ns(analytic$age, 4), "knots")),
                  boundary = attr(ns(analytic$age, 4), "Boundary.knots"))
.age_fit <- function(k) {
  age_term <- if (k == 1) "age" else sprintf("ns(age, %d)", k)
  svyglm(as.formula(sprintf("is_case ~ high_avidity + %s + id_sex + delay_to_care", age_term)),
         design = svy_analytic, family = quasibinomial())
}
age_fits <- lapply(1:5, .age_fit)
age_fit_compare <- purrr::map_dfr(1:5, function(k) {
  dplyr::mutate(protection_from(age_fits[[k]]), age_df = k,
                aic = unname(AIC(age_fits[[k]])["AIC"]))
})
# Spline (4 df) against linear age: Rao-Scott working likelihood-ratio test.
age_nonlin_p <- anova(age_fits[[1]], age_fits[[4]])$p
stopifnot(isTRUE(all.equal(age_fit_compare$OR[4], protect_primary$OR)))
# the text says the lowest-AIC specification is the one used (4 df)
stopifnot(age_fit_compare$age_df[which.min(age_fit_compare$aic)] == 4)
# the knots quoted in the text must be those of the fitted primary model
stopifnot(isTRUE(all.equal(age_knots$interior,
  unname(attr(model.frame(fit_protect_w)[["ns(age, 4)"]], "knots")))))

# =============================================================================
# 4. Threshold sweep — specificity check, NOT a dose-response
# =============================================================================
# The population is fixed (IgG-negative + IgG-positive avidity-tested, unvax,
# delay<30). Only the high/low CLASSIFICATION moves with the cutoff, so the
# reference group changes at every step — this reads the classifier's specificity,
# not a gradient. Weighted, spline-adjusted, Wald CIs for speed over the grid.

sweep_cutoffs <- seq(15, 95, by = 5)
threshold_sweep <- purrr::map_dfr(sweep_cutoffs, function(cut) {
  d <- analytic |>
    dplyr::mutate(high_i = dplyr::case_when(
      avidity_mean_v1 >= cut & baseline_igg_result == "Positive" ~ TRUE,
      avidity_mean_v1 <  cut | baseline_igg_result == "Negative" ~ FALSE,
      TRUE ~ NA))
  des <- svydesign(ids = ~1, weights = ~w, data = d)
  fit <- tryCatch(
    svyglm(is_case ~ high_i + ns(age, 4) + id_sex + delay_to_care,
           design = des, family = quasibinomial()),
    error = function(e) NULL)
  if (is.null(fit) || !"high_iTRUE" %in% names(coef(fit)))
    return(tibble::tibble(cutoff = cut, protection = NA_real_, prot_lo = NA_real_, prot_hi = NA_real_,
                          n_high = sum(d$high_i, na.rm = TRUE)))
  co <- coef(fit)["high_iTRUE"]; se <- sqrt(diag(vcov(fit))["high_iTRUE"])
  tibble::tibble(cutoff = cut,
                 protection = 1 - exp(co),
                 prot_lo = 1 - exp(co + 1.96 * se),
                 prot_hi = 1 - exp(co - 1.96 * se),
                 n_high = sum(d$high_i, na.rm = TRUE))
})

# =============================================================================
# 5. Misclassification
# =============================================================================
# s = P(marker positive | prior infection), estimated from IgG-positive
# test-negative controls with a measured avidity: the proportion that are "mature".
# One number, reported as a Discussion sentence. Misclassification is NOT
# assumed non-differential: current infection affects measured avidity (see
# 03_dag.R and section D of 04_reviewer_checks.R).

controls_igg_pos <- dat |>
  dplyr::filter(case == "HEV-Negative Case", baseline_igg_result == "Positive",
                !is.na(high_avidity_baseline))
s_sensitivity <- tibble::tibble(
  n_controls = nrow(controls_igg_pos),
  n_mature   = sum(controls_igg_pos$high_avidity_baseline == "High"),
  s          = mean(controls_igg_pos$high_avidity_baseline == "High"))

# =============================================================================
# 6. Severity models
# =============================================================================
# Primary population: PCR-positive confirmed cases, unvaccinated (conditions on
# current infection, closing the collider that case-restriction would open).
# Report the overall (IgM-or-PCR) population too, as sensitivity. Outcomes on a
# log10 scale; the reported effect is the fold-difference (10^beta) for mature vs
# no-evidence-of-prior-immunity IgG. n per outcome accounts for missingness.

fit_severity <- function(df, outcome_expr, label, population) {
  d <- df |>
    dplyr::mutate(.y = {{ outcome_expr }}, id_sex = factor(id_sex),
                  high_avidity_baseline = forcats::fct_relevel(high_avidity_baseline, "Low", "High")) |>
    # is.finite() also drops -Inf from any log10(0) (a zero ALT/bilirubin).
    dplyr::filter(is.finite(.y), !is.na(high_avidity_baseline), !is.na(age))
  n_low  <- sum(d$high_avidity_baseline == "Low")
  n_high <- sum(d$high_avidity_baseline == "High")
  # Guard: spline needs enough distinct ages / rows; fall back to linear age if thin.
  fit <- tryCatch(
    lm(.y ~ high_avidity_baseline + ns(age, 4) + id_sex + delay_to_care, data = d),
    error = function(e) NULL)
  spec <- "ns(age,4)"
  if (is.null(fit)) { fit <- lm(.y ~ high_avidity_baseline + age + id_sex + delay_to_care, data = d); spec <- "linear age" }
  term <- "high_avidity_baselineHigh"
  co <- coef(fit)[term]; ci <- suppressMessages(confint(fit))[term, ]
  tibble::tibble(outcome = label, population = population, spec = spec,
                 n_low = n_low, n_high = n_high,
                 beta = unname(co), fold = unname(10^co),
                 fold_lo = unname(10^ci[1]), fold_hi = unname(10^ci[2]),
                 p = summary(fit)$coefficients[term, 4])
}

# Severity sub-populations (unvaccinated confirmed cases with a measured avidity).
sev_pcr <- dat |>
  dplyr::filter(case == "HEV-Confirmed Case", pcr_pos_any == "Positive",
                doses_effective < 1, !is.na(high_avidity_baseline)) |>
  dplyr::mutate(log10_vl = ifelse(!is.na(plasmapcr_mikrogen_vl_1_clean) &
                                    plasmapcr_mikrogen_vl_1_clean <= 1e20,
                                  log10(plasmapcr_mikrogen_vl_1_clean), NA_real_),
                log10_alt  = log10(case_altresult),
                log10_bili = log10(case_bilirb + 1))

sev_all <- dat |>
  dplyr::filter(case == "HEV-Confirmed Case",
                doses_effective < 1, !is.na(high_avidity_baseline)) |>
  dplyr::mutate(log10_vl = ifelse(!is.na(plasmapcr_mikrogen_vl_1_clean) &
                                    plasmapcr_mikrogen_vl_1_clean <= 1e20,
                                  log10(plasmapcr_mikrogen_vl_1_clean), NA_real_),
                log10_alt  = log10(case_altresult),
                log10_bili = log10(case_bilirb + 1))

# Accessor for the n quoted in prose, so a renamed label fails loudly instead of
# rendering an empty string.
sev_n_high <- function(outcome_label, population_label = "PCR+ (primary)") {
  hit <- severity_results$n_high[severity_results$outcome == outcome_label &
                                   severity_results$population == population_label]
  stopifnot(length(hit) == 1L)
  hit
}

severity_results <- dplyr::bind_rows(
  fit_severity(sev_pcr, log10_vl,   "log10 viral load",       "PCR+ (primary)"),
  fit_severity(sev_pcr, log10_alt,  "log10 ALT",              "PCR+ (primary)"),
  fit_severity(sev_pcr, log10_bili, "log10 total bilirubin",  "PCR+ (primary)"),
  fit_severity(sev_all, log10_vl,   "log10 viral load",       "All confirmed (sensitivity)"),
  fit_severity(sev_all, log10_alt,  "log10 ALT",              "All confirmed (sensitivity)"),
  fit_severity(sev_all, log10_bili, "log10 total bilirubin",  "All confirmed (sensitivity)"))

# ---- Viral control: being viremic (PCR+) as the severity outcome ------------
# The strongest severity signal is that prior immunity prevents productive
# viremia: high-avidity cases are far less likely to be viremic AT THE SAME time
# since symptom onset (so this is viral clearance, not late presentation — the
# high-avidity IgM-only cases present just as early as viremic cases). Population:
# confirmed cases with a measured avidity.
viremia_dat <- dat |>
  dplyr::filter(case == "HEV-Confirmed Case", !is.na(high_avidity_baseline), !is.na(delay_to_care)) |>
  dplyr::mutate(pcrpos = as.integer(pcr_pos_any == "Positive"),
                id_sex = factor(id_sex))

prop_viremic <- viremia_dat |>
  dplyr::group_by(high_avidity_baseline) |>
  dplyr::summarize(n = dplyr::n(), viremic = sum(pcrpos), pct = 100 * viremic / n, .groups = "drop")

# Presentation timing, to show the viremia difference is clearance and not late
# presentation: median days from onset among high-avidity IgM-only cases and
# among viremic cases. Quoted inline in paper_results.qmd.
#
# NOTE: like prop_viremic above, these use `viremia_dat`, which does NOT exclude
# vaccinated participants (25 of 267; 5 of the 24 high-avidity aviremic cases).
# The severity models above DO exclude them (`doses_effective < 1`), so the two
# halves of this paragraph rest on different populations. Excluding them here
# moves this median 5 -> 4 and prop_viremic 29.4/78.1% -> 32.1/77.1%.
delay_med_high_igm <- median(viremia_dat$delay_to_care[
  viremia_dat$high_avidity_baseline == "High" & viremia_dat$pcrpos == 0])
delay_med_viremic  <- median(viremia_dat$delay_to_care[viremia_dat$pcrpos == 1])

# Timing-adjusted (natural spline on days since onset); + a fuller age/sex model.
fit_viremia_delay <- glm(pcrpos ~ high_avidity_baseline + ns(delay_to_care, 3),
                         data = viremia_dat, family = binomial())
fit_viremia_full  <- glm(pcrpos ~ high_avidity_baseline + ns(delay_to_care, 3) + ns(age, 4) + id_sex,
                         data = viremia_dat, family = binomial())
viremia_or <- function(fit) {
  co <- coef(fit)["high_avidity_baselineHigh"]; ci <- suppressMessages(confint.default(fit))["high_avidity_baselineHigh", ]
  tibble::tibble(OR = exp(co), OR_lo = exp(ci[1]), OR_hi = exp(ci[2]),
                 p = summary(fit)$coefficients["high_avidity_baselineHigh", 4])
}
viremia_results <- dplyr::bind_rows(
  viremia_or(fit_viremia_delay) |> dplyr::mutate(model = "Adjusted for time since onset"),
  viremia_or(fit_viremia_full)  |> dplyr::mutate(model = "+ age, sex"))

# =============================================================================
# 7. Immune landscape by age among test-negatives (supplementary seroprevalence-by-age figure)
# =============================================================================
# The public-health message: seroprevalence, mature immunity, and the susceptible
# fraction by age. Seroprevalence is observed directly (every test-negative has an
# IgG result). Mature immunity requires the weights, because P(mature | IgG+) is
# estimated from the subsampled avidity-tested IgG-positives. Susceptible = 1 - mature.

test_neg <- dat |>
  dplyr::filter(case == "HEV-Negative Case",
                baseline_igg_result %in% c("Positive", "Negative"))

# Seroprevalence by age (unweighted; full test-negative denominator).
seroprev_by_age <- test_neg |>
  dplyr::group_by(age_group_simple) |>
  dplyr::summarize(n = dplyr::n(),
                   seropos = sum(baseline_igg_result == "Positive"),
                   seroprev = seropos / n, .groups = "drop")

# Weighted mature-immunity fraction by age, over test-negatives with observed
# exposure (IgG-neg = not mature; IgG+ tested = mature/not). Weights make the
# tested IgG+ represent all eligible IgG+.
test_neg_obs <- test_neg |>
  dplyr::filter(baseline_igg_result == "Negative" | !is.na(avidity_mean_v1)) |>
  dplyr::mutate(mature = as.integer(high_avidity %in% TRUE))
svy_tn <- svydesign(ids = ~1, weights = ~w, data = test_neg_obs)
mature_by_age <- svyby(~mature, ~age_group_simple, svy_tn, svymean) |>
  tibble::as_tibble() |>
  dplyr::rename(mature_immunity = mature, mature_se = se)

immune_landscape <- seroprev_by_age |>
  dplyr::left_join(mature_by_age, by = "age_group_simple") |>
  dplyr::mutate(susceptible = 1 - mature_immunity)

# =============================================================================
# 8. Alternative jaundice causes & "clean HEV case" sensitivity
# =============================================================================
# A high-avidity "confirmed" case need not be HEV-CAUSED disease. Two routes make
# an ascertained case ambiguous in a previously immune person:
#   * persisting/old IgM: an IgM-only case whose jaundice is actually another cause;
#   * incidental shedding: a PCR-positive case with only a trace of HEV RNA and no
#     biochemical hepatitis, whose jaundice is another cause (HEV is a bystander).
# We flag competing causes (malaria RDT, HBsAg, HAV/HBV PCR) and a shedding profile
# (PCR+ but viral load < 10^3 IU/mL AND ALT < 40 U/L, i.e. no hepatitis), then test
# whether excluding these ambiguous cases moves the reinfection fraction or the
# protection estimate. Supplementary: if the concern is real it only inflates the
# reinfection fraction and biases protection toward the null, so these are
# robustness checks, not the primary analysis.

alt_uln     <- 40     # ALT upper limit of normal (U/L)
shed_vl_max <- 1e3    # "low" HEV viral load ceiling (IU/mL) for a shedding profile
pos_or_false <- function(x) ifelse(is.na(x), FALSE, x)

altcause_dat <- dat |>
  dplyr::filter(case == "HEV-Confirmed Case", !is.na(high_avidity_baseline)) |>
  dplyr::mutate(
    inf     = ifelse(pcr_pos_any == "Positive", "PCR-positive", "IgM-only"),
    avidity = factor(high_avidity_baseline, levels = c("Low", "High")),
    malaria = pos_or_false(case_malaria == "Positive"),
    hbsag   = pos_or_false(case_hbsag == "Positive"),
    hav_pcr = pos_or_false(plasmapcr_result_hav == "Positive"),
    hbv_pcr = pos_or_false(plasmapcr_result_hbv == "Reactive"),
    other_cause = malaria | hbsag | hav_pcr | hbv_pcr,
    log10_vl = ifelse(!is.na(plasmapcr_mikrogen_vl_1_clean) &
                        plasmapcr_mikrogen_vl_1_clean <= 1e20,
                      log10(plasmapcr_mikrogen_vl_1_clean), NA_real_),
    alt_normal = !is.na(case_altresult) & case_altresult < alt_uln,
    low_vl     = !is.na(log10_vl) & log10_vl < log10(shed_vl_max),
    shedding   = inf == "PCR-positive" & low_vl & alt_normal,
    ambiguous  = other_cause | shedding)

# Distribution of competing causes by infection status x avidity (supp table).
altcause_summary <- altcause_dat |>
  dplyr::group_by(inf, avidity) |>
  dplyr::summarize(n = dplyr::n(),
                   malaria = sum(malaria), hbsag = sum(hbsag),
                   hav_pcr = sum(hav_pcr), hbv_pcr = sum(hbv_pcr),
                   any_other = sum(other_cause),
                   med_log10_vl = round(median(log10_vl, na.rm = TRUE), 2),
                   med_alt = round(median(case_altresult, na.rm = TRUE), 0),
                   .groups = "drop")

# Any competing cause by avidity, all confirmed cases (2x2 Fisher).
altcause_fisher <- fisher.test(table(altcause_dat$avidity, altcause_dat$other_cause))

# ---- Protection sensitivity: two handlings of the potential-alt-cause cases ----
# Same set of ambiguous cases, handled two ways (test-negatives otherwise unchanged):
#   * "Excluded"            — dropped from the analysis entirely.
#   * "Treated as negative" — reclassified as test-negatives (is_case = 0), on the
#     view that their jaundice is non-HEV, so they belong in the syndrome-negative
#     control group. Unlike exclusion this retains them (as controls) rather than
#     discarding them, and gives the more conservative (slightly lower) protection
#     estimate.
# Done for two definitions of the alt-cause set: a documented competing cause, and
# competing-cause-or-shedding.
other_ids <- altcause_dat |> dplyr::filter(other_cause) |> dplyr::pull(pat_id)
amb_ids   <- altcause_dat |> dplyr::filter(ambiguous)   |> dplyr::pull(pat_id)

fit_alt_handling <- function(ids, handling) {
  d <- analytic
  if (handling == "Excluded") {
    d <- dplyr::filter(d, !(is_case == 1 & pat_id %in% ids))
  } else {                                   # "Treated as test-negative"
    d <- dplyr::mutate(d, is_case = ifelse(is_case == 1 & pat_id %in% ids, 0L, as.integer(is_case)))
  }
  fit <- svyglm(is_case ~ high_avidity + ns(age, 4) + id_sex + delay_to_care,
                design = svydesign(ids = ~1, weights = ~w, data = d), family = quasibinomial())
  protection_from(fit) |> dplyr::mutate(n_case = sum(d$is_case == 1), n_ctrl = sum(d$is_case == 0))
}

altcause_sensitivity <- dplyr::bind_rows(
  protection_from(fit_protect_w) |>
    dplyr::mutate(set = "None (primary)", handling = "All confirmed cases",
                  n_case = sum(analytic$is_case == 1), n_ctrl = sum(analytic$is_case == 0)),
  protection_from(fit_protect_pcr) |>
    dplyr::mutate(set = "Restrict to PCR-confirmed", handling = "IgM-only cases excluded",
                  n_case = sum(analytic_pcr$is_case == 1), n_ctrl = sum(analytic_pcr$is_case == 0)),
  fit_alt_handling(other_ids, "Excluded")                |> dplyr::mutate(set = "Competing cause", handling = "Excluded"),
  fit_alt_handling(other_ids, "Treated as test-negative")|> dplyr::mutate(set = "Competing cause", handling = "Treated as test-negative"),
  fit_alt_handling(amb_ids,   "Excluded")                |> dplyr::mutate(set = "Competing cause or shedding", handling = "Excluded"),
  fit_alt_handling(amb_ids,   "Treated as test-negative")|> dplyr::mutate(set = "Competing cause or shedding", handling = "Treated as test-negative"))

# =============================================================================
# Validation echo
# =============================================================================
if (!exists(".quiet_models")) {   # set .quiet_models <- TRUE before source() to silence
  message("── 01_models.R validation ──────────────────────────────────")
  message(sprintf("Sampling weights (IgG+ test-negatives), total eligible=%d selected=%d:",
                  sum(weight_table$eligible), sum(weight_table$selected)))
  print(weight_table)
  message(sprintf("\nAnalytic population (unvax, delay<30, observed exposure): N=%d (%d cases, %d test-neg); mature n=%d",
                  nrow(analytic), sum(analytic$is_case == 1), sum(analytic$is_case == 0),
                  sum(analytic$high_avidity)))
  message("\nProtection specifications (1 - aOR):")
  print(protection_specs |> dplyr::mutate(dplyr::across(c(OR, protection, prot_lo, prot_hi), ~round(.x, 3))) |>
          dplyr::select(model, OR, protection, prot_lo, prot_hi, p))
  message(sprintf("\nMisclassification s = P(mature | IgG+ control) = %d/%d = %.3f",
                  s_sensitivity$n_mature, s_sensitivity$n_controls, s_sensitivity$s))
  message("\nSeverity (mature vs no-evidence; fold-difference 10^beta):")
  print(severity_results |> dplyr::mutate(dplyr::across(c(fold, fold_lo, fold_hi, p), ~round(.x, 3))) |>
          dplyr::select(outcome, population, n_low, n_high, fold, fold_lo, fold_hi, p))
  message("\nImmune landscape by age (test-negatives):")
  print(immune_landscape |> dplyr::mutate(dplyr::across(c(seroprev, mature_immunity, susceptible), ~round(.x, 3))) |>
          dplyr::select(age_group_simple, n, seroprev, mature_immunity, susceptible))
  message("\nAlternative jaundice causes among confirmed cases (n, competing causes):")
  print(as.data.frame(altcause_summary))
  message(sprintf("Any competing cause by avidity (all confirmed): Fisher OR=%.2f (95%% CI %.2f-%.2f), p=%.3f",
                  altcause_fisher$estimate, altcause_fisher$conf.int[1], altcause_fisher$conf.int[2],
                  altcause_fisher$p.value))
  message("\nProtection sensitivity to alt-cause handling (1 - aOR):")
  print(altcause_sensitivity |> dplyr::mutate(dplyr::across(c(protection, prot_lo, prot_hi), ~round(.x, 3))) |>
          dplyr::select(set, handling, n_case, protection, prot_lo, prot_hi, p))
}
