# =============================================================================
# 04_reviewer_checks.R  —  Checks on the test-negative design (supplement only)
# =============================================================================
#
#   A. CONTROL COMPOSITION. The 99 IgG-positive test-negatives selected for
#      avidity testing against those not selected, on age, sex, time from onset
#      and competing-cause positivity. Sampling was stratified on age band with
#      unequal fractions, so age is compared WITHIN band; the pooled difference
#      is a design feature that the weights correct. Competing-cause assays
#      were not run on everyone, so each marker is reported over the number
#      TESTED, with coverage alongside; untested is never scored negative.
#
#   B. COMPETING CAUSES vs PRIOR IMMUNITY among test-negatives. The design
#      assumes prior HEV immunity does not change the rate of presenting with
#      non-HEV jaundice. Tested with the primary model's exposure contrast in
#      its own population (test-negative members of `analytic`), design-weighted
#      and age/sex-adjusted. The wider group including vaccinated and late
#      presenters is shown for comparison only; the version restricted to the
#      99 avidity-tested controls has only 6 unexposed and is not evidence.
#
#   C. E-VALUES for the primary and PCR-confirmed adjusted ORs.
#
#   D. EXPOSURE MISCLASSIFICATION THAT DIFFERS BY CASE STATUS. The crude
#      design-weighted odds ratio recomputed under a grid of case-specific
#      sensitivity and specificity of the avidity classification.
#
# Sourced after 00_prep.R and 01_models.R.
# Leaves: case_fractions, control_composition_bands, control_composition,
#         control_age_by_band, age_band_adj_p, hbsag_adj_res,
#         control_altcause_tab, control_altcause_fisher,
#         control_altcause_models, control_altcause_avidtested, evalue_tbl,
#         misclass_obs, misclass_grid, misclass_tip
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(splines)
  library(survey)
})

stopifnot(exists("dat"), exists("analytic"), exists("fit_protect_w"))

# Competing-cause flags that PRESERVE missingness (unlike pos_or_false() in
# 01_models.R, which coerces NA to FALSE). Untested must not count as negative.
flag <- function(x, positive) ifelse(is.na(x), NA, x %in% positive)

# =============================================================================
# A. Control composition: selected vs not selected for avidity testing
# =============================================================================
# Eligible pool = IgG-positive test-negative participants (N = 580).
# `selected` = had a baseline avidity measured (N = 99).

ctrl_pool <- dat |>
  filter(case == "HEV-Negative Case", baseline_igg_result == "Positive") |>
  mutate(
    selected = !is.na(avidity_mean_v1),
    male     = id_sex == "Male",
    malaria  = flag(case_malaria,         "Positive"),
    hbsag    = flag(case_hbsag,           "Positive"),
    hav_pcr  = flag(plasmapcr_result_hav, "Positive"),
    hbv_pcr  = flag(plasmapcr_result_hbv, "Reactive"),
    # Composite over the three near-completely ascertained assays only; HBV PCR
    # coverage is too asymmetric between the groups to enter a composite.
    # `|` propagates NA, so someone untested for a still-negative assay stays NA
    # rather than being scored negative — the same principle as `flag()` above.
    other_cause_3 = malaria | hbsag | hav_pcr)

# Eligible / selected by age band.
control_composition_bands <- ctrl_pool |>
  group_by(age_group_simple) |>
  summarize(eligible = n(), selected = sum(selected),
            fraction = selected / eligible, weight = eligible / selected,
            .groups = "drop")

# ---- age, WITHIN band (the design-appropriate comparison) -------------------
control_age_by_band <- ctrl_pool |>
  group_by(age_group_simple) |>
  summarize(n_sel = sum(selected), n_not = sum(!selected),
            med_selected     = median(age[selected],  na.rm = TRUE),
            med_not_selected = median(age[!selected], na.rm = TRUE),
            p = suppressWarnings(wilcox.test(age[selected], age[!selected])$p.value),
            .groups = "drop")

# Single band-adjusted test for residual age imbalance within strata.
age_band_adj <- glm(selected ~ age + age_group_simple, data = ctrl_pool, family = binomial)
age_band_adj_p <- summary(age_band_adj)$coefficients["age", 4]

# ---- comparison table -------------------------------------------------------
num_cmp <- function(v, lab) {
  a <- ctrl_pool[[v]][ctrl_pool$selected]
  b <- ctrl_pool[[v]][!ctrl_pool$selected]
  fmt <- function(x) { x <- x[!is.na(x)]
    sprintf("%.1f [%.1f, %.1f] (n=%d)", median(x), quantile(x, .25), quantile(x, .75), length(x)) }
  tibble::tibble(Characteristic = lab, Selected = fmt(a), `Not selected` = fmt(b),
                 p = suppressWarnings(wilcox.test(a, b)$p.value),
                 `Tested (sel / not)` = "-")   # not an assay; keeps the column non-NA
}

# Binary comparison over those actually TESTED, with coverage shown.
bin_cmp <- function(v, lab) {
  a <- ctrl_pool[[v]][ctrl_pool$selected]
  b <- ctrl_pool[[v]][!ctrl_pool$selected]
  f <- function(x) sprintf("%d/%d (%.1f%%)", sum(x, na.rm = TRUE), sum(!is.na(x)),
                           100 * mean(x, na.rm = TRUE))
  cov <- function(x) sprintf("%.0f%%", 100 * mean(!is.na(x)))
  tb <- table(ctrl_pool$selected, ctrl_pool[[v]])   # NA dropped by table()
  tibble::tibble(Characteristic = lab, Selected = f(a), `Not selected` = f(b),
                 p = suppressWarnings(fisher.test(tb)$p.value),
                 `Tested (sel / not)` = paste(cov(a), "/", cov(b)))
}

control_composition <- bind_rows(
  num_cmp("age", "Age, years, median [IQR] (POOLED - by design, see note)"),
  bin_cmp("male", "Male sex"),
  num_cmp("delay_to_care", "Days from symptom onset, median [IQR]"),
  bin_cmp("other_cause_3", "Any competing cause (malaria/HBsAg/HAV)"),
  bin_cmp("malaria", "  Malaria RDT positive"),
  bin_cmp("hbsag",   "  HBsAg positive"),
  bin_cmp("hav_pcr", "  HAV PCR positive"),
  bin_cmp("hbv_pcr", "  HBV PCR reactive (COVERAGE DIFFERS - interpret with care)"))

# HBsAg differed crudely; check whether it survives age adjustment, since the
# stratified sampling makes the selected group younger and HBsAg rises with age.
hbsag_adj <- glm(hbsag ~ selected + ns(age, 4) + id_sex, data = ctrl_pool, family = binomial)
hbsag_adj_res <- sprintf("OR %.2f (95%% CI %.2f-%.2f), p = %.3f",
                         exp(coef(hbsag_adj)["selectedTRUE"]),
                         exp(confint.default(hbsag_adj)["selectedTRUE", 1]),
                         exp(confint.default(hbsag_adj)["selectedTRUE", 2]),
                         summary(hbsag_adj)$coefficients["selectedTRUE", 4])

# =============================================================================
# B. Competing-cause positivity by prior immunity, WITHIN test-negatives
# =============================================================================
# Primary version: the model's own exposure contrast (high_avidity TRUE vs
# FALSE, the latter including IgG-negative participants), over all test-negative
# participants with an observed exposure.

add_flags <- function(d) {
  d |> mutate(malaria = flag(case_malaria, "Positive"),
              hbsag   = flag(case_hbsag,   "Positive"),
              hav_pcr = flag(plasmapcr_result_hav, "Positive"),
              other_cause_3 = malaria | hbsag | hav_pcr,
              prior_immune  = as.logical(high_avidity))
}

# PRIMARY population for this check: the test-negative members of `analytic`
# (unvaccinated, presenting within 30 days) — the same people the protection
# model uses.
tn <- add_flags(filter(analytic, case == "HEV-Negative Case"))

# Wider population, retained only to show how much the restriction matters.
tn_wide <- add_flags(
  dat |> filter(case == "HEV-Negative Case",
                baseline_igg_result %in% c("Positive", "Negative"),
                (baseline_igg_result == "Negative" | !is.na(avidity_mean_v1))))

control_altcause_tab <- table(
  prior_immunity = factor(ifelse(tn$prior_immune, "Mature (high avidity)",
                                 "No evidence of prior immunity"),
                          levels = c("No evidence of prior immunity", "Mature (high avidity)")),
  competing = factor(ifelse(tn$other_cause_3, "Yes", "No"), levels = c("No", "Yes")))

control_altcause_fisher <- fisher.test(control_altcause_tab)

# Design-weighted estimates (headline), plus the unweighted crude figures.
alt_fit <- function(d, adjust) {
  des <- svydesign(ids = ~1, weights = ~w, data = d)
  f <- if (adjust) other_cause_3 ~ prior_immune + ns(age, 4) + id_sex
       else        other_cause_3 ~ prior_immune
  m <- svyglm(f, design = des, family = quasibinomial())
  ci <- suppressMessages(confint(m))["prior_immuneTRUE", ]
  tibble::tibble(OR = exp(coef(m)["prior_immuneTRUE"]),
                 lo = exp(ci[1]), hi = exp(ci[2]),
                 p  = summary(m)$coefficients["prior_immuneTRUE", 4])
}
crude_or <- function(d) {
  ft <- fisher.test(table(d$prior_immune, d$other_cause_3))
  tibble::tibble(OR = unname(ft$estimate), lo = ft$conf.int[1], hi = ft$conf.int[2],
                 p = ft$p.value)
}

# Label each row with the number actually ANALYSED. Competing-cause status is
# missing for a few participants and is left missing rather than scored
# negative, so the analysed n is below the population size.
lab <- function(d, what) sprintf("%s (n = %d of %d; %d with competing-cause status unknown)",
                                 what, sum(!is.na(d$other_cause_3)), nrow(d),
                                 sum(is.na(d$other_cause_3)))
lab_analytic <- lab(tn,      "Analytic test-negatives")
lab_wide     <- lab(tn_wide, "All test-negatives with observed exposure")

control_altcause_models <- bind_rows(
  crude_or(tn)            |> mutate(Population = lab_analytic, Estimate = "Unweighted, crude"),
  alt_fit(tn, FALSE)      |> mutate(Population = lab_analytic, Estimate = "Design-weighted, crude"),
  alt_fit(tn, TRUE)       |> mutate(Population = lab_analytic, Estimate = "Design-weighted, age + sex adjusted (PRIMARY)"),
  crude_or(tn_wide)       |> mutate(Population = lab_wide, Estimate = "Unweighted, crude"),
  alt_fit(tn_wide, TRUE)  |> mutate(Population = lab_wide, Estimate = "Design-weighted, age + sex adjusted")) |>
  transmute(Population, Estimate,
            `OR (95% CI)` = sprintf("%.2f (%.2f-%.2f)", OR, lo, hi),
            p = sprintf("%.3f", p))

# Secondary, DEGENERATE version: restricted to the 99 avidity-tested controls,
# which leaves only 6 low-avidity. Reported so the limitation is explicit; it is
# not evidence either way.
ctrl_av <- ctrl_pool |> filter(selected) |> mutate(high_av = avidity_mean_v1 >= 50)
control_altcause_avidtested <- table(
  avidity = factor(ifelse(ctrl_av$high_av, "High (>=50%)", "Low (<50%)"),
                   levels = c("Low (<50%)", "High (>=50%)")),
  competing = factor(ifelse(ctrl_av$other_cause_3, "Yes", "No"), levels = c("No", "Yes")))

# =============================================================================
# C. E-value for the primary adjusted OR
# =============================================================================
# VanderWeele & Ding (2017). Which E-value is appropriate turns on whether the
# outcome is rare, and here it is NOT.
#
# The case:control ratio is not fixed by design: all acute-jaundice
# presentations were enrolled, and the only subsampling was of IgG-positive
# test-negatives for avidity testing, which the weights undo. The unweighted
# 53.6% case fraction in `analytic` is itself inflated by that subsampling; the
# design-weighted fraction is 35.8%, and among all enrolled unvaccinated
# within-30-day presentations it is 32.8%. On the estimand this analysis
# reports -- the effect AMONG acute-jaundice presentations -- the outcome is
# therefore common, which is exactly the case the sqrt(OR) approximation to the
# risk ratio exists for.
#
# So the sqrt(OR) row is the PRIMARY figure. The OR-based row is retained for
# the alternative reading in which the odds ratio is taken to approximate a
# source-population risk ratio; that reading requires the rare-outcome and
# control-representativeness assumptions this same supplement declines to
# assert, and it yields the LARGER (more favourable) E-value, so it is reported
# second rather than led with.

evalue_rr <- function(rr) { r <- if (rr < 1) 1 / rr else rr; r + sqrt(r * (r - 1)) }

co <- coef(fit_protect_w)["high_avidityTRUE"]
ci <- suppressMessages(confint(fit_protect_w))["high_avidityTRUE", ]
or <- exp(co); or_lo <- exp(ci[1]); or_hi <- exp(ci[2])

evalue_tbl <- tibble::tibble(
  Quantity = c("Adjusted OR (primary, weighted)",
               "sqrt(OR), approximating the risk ratio for a common outcome",
               "E-value, sqrt(OR) (PRIMARY)",
               "E-value at CI bound closest to null, sqrt(OR) (PRIMARY)",
               "E-value, OR read as RR (alternative, rare-outcome reading)",
               "E-value at CI bound closest to null, OR as RR"),
  Value = c(sprintf("%.3f (95%% CI %.3f-%.3f)", or, or_lo, or_hi),
            sprintf("%.3f (95%% CI %.3f-%.3f)", sqrt(or), sqrt(or_lo), sqrt(or_hi)),
            sprintf("%.1f", evalue_rr(sqrt(or))),
            sprintf("%.1f", evalue_rr(sqrt(or_hi))),
            sprintf("%.1f", evalue_rr(or)),
            sprintf("%.1f", evalue_rr(or_hi))))

# The same sqrt(OR) E-value for the PCR-confirmed estimate. The supplement says
# that under the PCR definition the one residual path is the back-door an
# E-value bounds, so the E-value quoted there has to be the one for THAT
# estimate, not the primary one. sqrt(OR) again: the design-weighted case
# fraction under the PCR definition is still far from rare.
co_p <- coef(fit_protect_pcr)["high_avidityTRUE"]
ci_p <- suppressMessages(confint(fit_protect_pcr))["high_avidityTRUE", ]
evalue_tbl <- dplyr::bind_rows(evalue_tbl, tibble::tibble(
  Quantity = c("E-value, sqrt(OR), PCR-confirmed case definition",
               "E-value at CI bound closest to null, sqrt(OR), PCR-confirmed case definition"),
  Value = c(sprintf("%.1f", evalue_rr(sqrt(exp(co_p)))),
            sprintf("%.1f", evalue_rr(sqrt(exp(ci_p[2])))))))

# Case fractions quoted in the comment above, computed rather than asserted.
case_fractions <- tibble::tibble(
  Population = c("analytic, unweighted", "analytic, design-weighted",
                 "all enrolled, unvaccinated, within 30 days"),
  `Case fraction` = c(
    sprintf("%.1f%%", 100 * mean(analytic$is_case)),
    sprintf("%.1f%%", 100 * stats::weighted.mean(analytic$is_case, analytic$w)),
    sprintf("%.1f%%", 100 * mean(dat$is_case[dat$doses_effective < 1 &
                                             dat$delay_to_care >= 0 &
                                             dat$delay_to_care < 30], na.rm = TRUE))))

# =============================================================================
# D. Exposure misclassification that differs by case status
# =============================================================================
# Current infection affects the measured avidity index (03_dag.R), so the
# sensitivity and specificity of "mature immunity" as a marker of prior
# infection may differ between cases and test-negatives. Standard correction of
# a 2x2 table (true exposed = (observed exposed - (1 - Sp) * N) / (Se + Sp - 1)),
# applied to the design-weighted counts in `analytic`.
#
# Test-negatives are held at what the data show: specificity 1 (an IgG-negative
# test-negative has no evidence of prior infection, and one with mature IgG has
# been infected) and sensitivity equal to the design-weighted proportion of
# IgG-positive test-negatives in `analytic` classified mature. With those two
# values the corrected exposed count among test-negatives is simply the
# IgG-positive count. This is NOT `s_sensitivity` from 01_models.R, which is
# unweighted and over all 99 avidity-tested test-negatives.
#
# Deliberately a grid, not a probabilistic analysis: sensitivity among cases
# cannot be estimated (no reference standard for prior infection in someone
# currently infected), so a distribution for it would be arbitrary. The
# correction is crude (no age, sex or onset adjustment), so the grid is read
# against the crude observed odds ratio, not the adjusted primary estimate.

.mc <- analytic |>
  filter(!is.na(high_avidity)) |>
  group_by(is_case) |>
  summarize(exposed = sum(w[high_avidity]), n = sum(w),
            igg_pos = sum(w[baseline_igg_result == "Positive"]), .groups = "drop")
.case <- .mc[.mc$is_case == 1, ]; .ctrl <- .mc[.mc$is_case == 0, ]

misclass_obs <- list(
  case_exposed = .case$exposed, case_n = .case$n,
  ctrl_exposed = .ctrl$exposed, ctrl_n = .ctrl$n,
  se_ctrl = .ctrl$exposed / .ctrl$igg_pos, sp_ctrl = 1,
  or = (.case$exposed / (.case$n - .case$exposed)) /
       (.ctrl$exposed / (.ctrl$n - .ctrl$exposed)),
  # Lowest case specificity the observed table allows: below this the corrected
  # number of exposed cases is negative.
  sp_case_min = 1 - .case$exposed / .case$n)

correct_exposed <- function(exposed, n, se, sp) (exposed - (1 - sp) * n) / (se + sp - 1)
.ctrl_true <- correct_exposed(.ctrl$exposed, .ctrl$n, misclass_obs$se_ctrl, misclass_obs$sp_ctrl)
.ctrl_odds <- .ctrl_true / (.ctrl$n - .ctrl_true)

misclass_or <- function(se_case, sp_case) {
  a <- correct_exposed(.case$exposed, .case$n, se_case, sp_case)
  (a / (.case$n - a)) / .ctrl_odds
}

misclass_grid <- tidyr::expand_grid(sp_case = c(1, 0.95),
                                    se_case = c(1, misclass_obs$se_ctrl, 0.8, 0.6, 0.4)) |>
  mutate(or = misclass_or(se_case, sp_case), protection = 1 - or,
         equal_se = se_case == misclass_obs$se_ctrl)

# Case sensitivity at which the corrected crude protection would fall to a given
# level, with case specificity 1 (closed form, inverting misclass_or).
misclass_tip <- tibble::tibble(protection = c(0.8, 0)) |>
  mutate(odds_case = (1 - protection) * .ctrl_odds,
         se_case   = .case$exposed / (.case$n * odds_case / (1 + odds_case)))

# =============================================================================
# Console echo
# =============================================================================

if (!exists(".quiet_models")) {
  message("\n04_reviewer_checks.R — A. Control selection by age band:")
  print(as.data.frame(control_composition_bands))
  message("\nA. Age WITHIN band (the design-appropriate comparison):")
  print(as.data.frame(control_age_by_band))
  message(sprintf("   Band-adjusted age effect on selection: p = %.3f", age_band_adj_p))
  message("\nA. Selected vs not-selected IgG-positive test-negatives:")
  print(as.data.frame(control_composition |> mutate(p = sprintf("%.3f", p))))
  message(sprintf("   HBsAg, adjusted for age spline + sex: %s", hbsag_adj_res))
  message("\nB. Competing causes by prior immunity, analytic test-negatives:")
  print(control_altcause_tab)
  print(as.data.frame(control_altcause_models), right = FALSE)
  message("\nB (secondary, DEGENERATE — only 6 low-avidity; not evidence):")
  print(control_altcause_avidtested)
  message("\nC. Case fractions (bearing on which E-value applies):")
  print(as.data.frame(case_fractions))
  message("\nC. E-value for the primary adjusted OR:")
  print(as.data.frame(evalue_tbl))
  message("\nE. Misclassification grid (crude, design-weighted):")
  print(unlist(misclass_obs))
  print(as.data.frame(misclass_grid))
  print(as.data.frame(misclass_tip))
}
