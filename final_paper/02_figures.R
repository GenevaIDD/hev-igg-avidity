# =============================================================================
# 02_figures.R  —  Figure 2 + supplementary figures
# =============================================================================
#
# Sourced AFTER 00_prep.R and 01_models.R. Builds each panel as a standalone
# ggplot object.
#
#   MAIN Figure 2 (figure_2)
#     A    back-to-back avidity histogram (cases up / test-negatives down, weighted)
#     B    reinfection fraction vs age, logistic fit + CI
#     C-E  severity markers (viral load / ALT / bilirubin) by avidity
#
#   SUPPLEMENT figures (built here, shown in supplement.qmd)
#     fig_immune_landscape    seroprevalence / mature immunity / susceptible by age
#     mfi_vl                  baseline IgG concentration (log10 MFI) vs viral load
#
# Colours: cases #D55E00, test-negatives #009E73; mature/high avidity #BB3E03.
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(cowplot)
  library(scales)
})

stopifnot(exists("dat"), exists("protection_specs"), exists("immune_landscape"))

col_case <- "#D55E00"; col_tn <- "#009E73"; col_high <- "#BB3E03"
outdir <- here::here("final_paper/outputs")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# =============================================================================
# MAIN Figure 2
# =============================================================================

# ---- Panel A — back-to-back avidity histogram (weighted) --------------------
# Cases upward, test-negatives downward and WEIGHTED so the subsampled IgG+
# represent all eligible. IgG-negatives (no avidity) shown as a separate block.
binw <- 5
countsA <- dat |>
  filter(baseline_igg_result %in% c("Positive", "Negative"),
         baseline_igg_result == "Negative" | !is.na(avidity_mean_v1)) |>
  mutate(grp = factor(case, levels = c("HEV-Confirmed Case", "HEV-Negative Case")),
         xmid = if_else(baseline_igg_result == "Negative", -binw,
                        floor(pmin(avidity_mean_v1, 99.999) / binw) * binw + binw / 2)) |>
  group_by(grp, xmid) |>
  summarize(wn = sum(w), .groups = "drop") |>
  mutate(y = if_else(grp == "HEV-Confirmed Case", wn, -wn))

ymaxA <- max(abs(countsA$y))
panel_A <- ggplot(countsA, aes(x = xmid, y = y, fill = grp)) +
  geom_col(width = binw * 0.95, colour = "white", linewidth = 0.1) +
  geom_hline(yintercept = 0, colour = "black", linewidth = 0.3) +
  geom_vline(xintercept = 50, linetype = 2, colour = "grey40") +
  annotate("text", x = 50, y = ymaxA * 0.95, label = "50% threshold",
           hjust = -0.05, size = 3, colour = "grey40") +
  annotate("text", x = -binw, y = ymaxA * 0.55, label = "No IgG", angle = 90,
           size = 3, colour = "grey30") +
  scale_fill_manual(values = c("HEV-Confirmed Case" = col_case, "HEV-Negative Case" = col_tn),
                    labels = c("Confirmed cases (up)", "Test-negatives (down, weighted)"),
                    name = NULL) +
  scale_y_continuous(labels = function(v) abs(v), name = "Weighted count") +
  scale_x_continuous(breaks = c(-binw, seq(0, 100, 20)),
                     labels = c("No\nIgG", seq(0, 100, 20)),
                     name = "Baseline IgG avidity index (%)") +
  theme_bw(base_size = 10) +
  theme(legend.position = c(0.98, 0.90), legend.justification = c(1, 1),
        legend.background = element_rect(fill = alpha("white", 0.7), colour = NA),
        panel.grid.minor = element_blank())

# ---- Panel B — reinfection fraction vs age (logistic fit) -------------------
# High-avidity (reinfection) among confirmed cases rises with age; a logistic fit
# + CI shows the trend, with a rug of the actual case ages (high-avidity on top,
# low-avidity on the bottom) so sparsity at older ages is visible. Unvaccinated
# only — in the vaccinated, high avidity can be vaccine-derived rather than a
# marker of prior natural infection.
reinf_cc <- dat |>
  filter(case == "HEV-Confirmed Case", doses_effective < 1,
         !is.na(high_avidity_baseline), !is.na(age)) |>
  mutate(hi = as.integer(high_avidity_baseline == "High"))
reinf_fit  <- glm(hi ~ age, data = reinf_cc, family = binomial())
reinf_grid <- tibble(age = seq(min(reinf_cc$age), max(reinf_cc$age), length = 200))
.rp <- predict(reinf_fit, reinf_grid, type = "link", se.fit = TRUE)
reinf_grid <- reinf_grid |>
  mutate(p = plogis(.rp$fit), lo = plogis(.rp$fit - 1.96 * .rp$se.fit),
         hi = plogis(.rp$fit + 1.96 * .rp$se.fit))

panel_B <- ggplot(reinf_grid, aes(age, p)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = col_case, alpha = 0.15) +
  geom_line(colour = col_case, linewidth = 1) +
  geom_rug(data = filter(reinf_cc, hi == 1), aes(age), inherit.aes = FALSE,
           sides = "t", length = unit(0.04, "npc"), alpha = .6, colour = col_case) +
  geom_rug(data = filter(reinf_cc, hi == 0), aes(age), inherit.aes = FALSE,
           sides = "b", length = unit(0.04, "npc"), alpha = .35, colour = "grey55") +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, NA)) +
  labs(x = "Age (years)", y = "Reinfection fraction\n(high-avidity among cases)") +
  theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank())

# ---- Panels C, D, E — severity markers by avidity and infection status ------
# Three panels (viral load / ALT / bilirubin), points coloured by infection status,
# with two crossbars per panel: the all-confirmed median (solid) and the
# PCR-positive-only median (dashed). The all-confirmed median falls with avidity
# because high-avidity cases are mostly IgM-only/aviraemic; the PCR-positive median
# does not — the composition effect. Aviraemic (IgM-only) cases have no viral load
# and sit at a not-detected floor.
vl_floor <- 20      # plotting position for "not detected" (below the lowest detected VL, 22 IU/mL)
vl_lod   <- 36.13   # ampliCube HEV 2.0 Quant limit of detection in plasma, IU/mL (kit insert, s. 11.2)
sev_base <- dat |>
  filter(case == "HEV-Confirmed Case", !is.na(high_avidity_baseline), !is.na(age)) |>
  mutate(inf  = ifelse(pcr_pos_any == "Positive", "PCR-positive", "IgM-only (PCR-negative)"),
         avid = factor(high_avidity_baseline, levels = c("Low", "High")),
         vl = ifelse(pcr_pos_any == "Positive" & !is.na(plasmapcr_mikrogen_vl_1_clean) &
                       plasmapcr_mikrogen_vl_1_clean <= 1e20, plasmapcr_mikrogen_vl_1_clean, NA_real_),
         `Viral load (IU/mL)`      = ifelse(pcr_pos_any == "Positive", vl, vl_floor),
         `ALT (U/L)`               = case_altresult,
         `Total bilirubin (mg/dL)`= ifelse(case_bilirb == 0, 0.5, case_bilirb))
sev_long <- sev_base |>
  dplyr::select(avid, inf, `Viral load (IU/mL)`, `ALT (U/L)`, `Total bilirubin (mg/dL)`) |>
  pivot_longer(-c(avid, inf), names_to = "marker", values_to = "val") |>
  filter(!is.na(val), val > 0) |>
  mutate(marker = factor(marker, levels = c("Viral load (IU/mL)", "ALT (U/L)", "Total bilirubin (mg/dL)")))

sev_med <- dplyr::bind_rows(
  sev_long |>
    dplyr::filter(marker != "Viral load (IU/mL)") |>
    dplyr::group_by(marker, avid) |>
    dplyr::summarise(m = median(val, na.rm = TRUE), .groups = "drop") |>
    dplyr::mutate(which = "All confirmed"),
  sev_long |>
    dplyr::filter(inf == "PCR-positive") |>
    dplyr::group_by(marker, avid) |>
    dplyr::summarise(m = median(val, na.rm = TRUE), .groups = "drop") |>
    dplyr::mutate(which = "PCR-positive only")
) |>
  dplyr::mutate(which = factor(which, levels = c("All confirmed", "PCR-positive only")))

# floor band + "not detected" label apply to the viral-load panel only
floor_df  <- tibble::tibble(marker = factor("Viral load (IU/mL)", levels = levels(sev_long$marker)))

fig_severity <- ggplot(sev_long, aes(avid, val)) +
  geom_rect(data = floor_df,
            # band = below-LoD zone (holds the not-detected floor and 3 detected VLs < LoD);
            # top stays below the LoD line; extended downward
            # (to vl_floor / 6) only to make room for its label under the points
            aes(xmin = -Inf, xmax = Inf, ymin = vl_floor / 6, ymax = vl_floor * 1.7),
            fill = "grey90", inherit.aes = FALSE) +
  geom_hline(data = floor_df, aes(yintercept = vl_lod),
             linetype = 2, colour = "grey45", linewidth = 0.35) +
  # both labels sit at x = 1.5, the empty gap between the Low and High columns
  geom_text(data = floor_df, aes(x = 1.5, y = vl_lod, label = sprintf("LoD %.0f IU/mL", vl_lod)),
            vjust = -0.5, size = 2.4, colour = "grey35", inherit.aes = FALSE) +
  geom_text(data = floor_df, aes(x = 1.5, y = vl_floor / 2.9,
                                 label = sprintf("Below LoD\n(not detected: plotted at %g IU/mL)", vl_floor)),
            size = 2.2, lineheight = 0.85, colour = "grey35", inherit.aes = FALSE) +
  # seeded so point positions are identical on every render
  geom_point(aes(colour = inf), size = 1.4, alpha = 0.8,
             position = position_jitter(width = 0.18, height = 0, seed = 20221231)) +
  geom_crossbar(data = dplyr::filter(sev_med, which == "All confirmed"),
                aes(x = avid, y = m, ymin = m, ymax = m, linetype = which),
                width = 0.65, colour = "grey40", linewidth = 0.35, inherit.aes = FALSE) +
  geom_crossbar(data = dplyr::filter(sev_med, which == "PCR-positive only"),
                aes(x = avid, y = m, ymin = m, ymax = m, linetype = which),
                width = 0.65, colour = scales::alpha("#2C7FB8", 2.0), linewidth = 0.70,
                inherit.aes = FALSE) +
  facet_wrap(~ marker, nrow = 1, scales = "free_y") +
  scale_x_discrete(limits = c("Low", "High")) +
  scale_y_log10() +
  scale_colour_manual(values = c("PCR-positive" = "#2C7FB8",
                                 "IgM-only (PCR-negative)" = col_case), name = NULL) +
  scale_linetype_manual(values = c("All confirmed" = "solid", "PCR-positive only" = "22"),
                        name = "Median") +
  labs(x = "Baseline IgG avidity", y = NULL) +
  theme_bw(base_size = 10) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())

# one bold C/D/E tag per facet, mapped by marker so the order can't drift
tag_df <- tibble::tibble(
  marker = factor(c("Viral load (IU/mL)", "ALT (U/L)", "Total bilirubin (mg/dL)"),
                  levels = levels(sev_long$marker)),
  lab = c("C", "D", "E"))
fig_severity <- fig_severity +
  geom_text(data = tag_df, aes(x = -Inf, y = Inf, label = lab),
            hjust = -0.6, vjust = 1.3, fontface = "bold", size = 4.2, inherit.aes = FALSE)

# ---- Assemble main Figure 2 (A + B on top, C-E below) -----------------------
figure_2 <- plot_grid(
  plot_grid(panel_A, panel_B, nrow = 1, labels = c("A", "B")),
  fig_severity,
  ncol = 1, rel_heights = c(1, 0.9))
ggsave(file.path(outdir, "figure_2.png"), figure_2, width = 12, height = 8, dpi = 300)

# =============================================================================
# SUPPLEMENT figures
# =============================================================================

# ---- Immune landscape by age among test-negatives ---------------------------
landscape_long <- immune_landscape |>
  transmute(age_group_simple, `Mature immunity` = mature_immunity, Susceptible = susceptible) |>
  pivot_longer(-age_group_simple, names_to = "state", values_to = "frac") |>
  mutate(state = factor(state, levels = c("Susceptible", "Mature immunity")))
m_overall <- with(immune_landscape, weighted.mean(mature_immunity, n))  # size-weighted overall mature fraction
fig_immune_landscape <- ggplot(landscape_long, aes(x = age_group_simple, y = frac, fill = state)) +
  geom_col(width = 0.75) +
  geom_point(data = immune_landscape, aes(x = age_group_simple, y = seroprev),
             inherit.aes = FALSE, shape = 21, fill = "white", size = 2) +
  geom_line(data = immune_landscape, aes(x = age_group_simple, y = seroprev, group = 1),
            inherit.aes = FALSE, linewidth = 0.5, linetype = 3) +
  annotate("text", x = 1, y = immune_landscape$seroprev[1], label = "Seroprevalence",
           hjust = -0.05, vjust = -0.8, size = 2.8, colour = "grey20") +
  # overall (size-weighted) mature-immunity fraction — the number the Discussion cites
  geom_hline(yintercept = m_overall, linetype = 2, colour = "grey15", linewidth = 0.4) +
  annotate("text", x = 5, y = m_overall,
           label = sprintf("Overall mature immunity: %.0f%%", 100 * m_overall),
           hjust = 1, vjust = -0.6, size = 2.8, colour = "grey15") +
  scale_fill_manual(values = c("Susceptible" = "grey80", "Mature immunity" = col_high), name = NULL) +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1), name = "Fraction of participants") +
  xlab("Age group") + theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "top",
        panel.grid.minor = element_blank())
ggsave(file.path(outdir, "supp_immune_landscape.png"), fig_immune_landscape, width = 7, height = 5)

# ---- Baseline IgG level (Luminex log10 MFI) vs viral load -------------------
# Unvaccinated confirmed cases with a resolvable MFI (>= 3 log10) and a viral load,
# coloured by where the sample sat relative to its plate standard-curve range.
mfi_vl_dat <- tab1_dat %>%
  filter(case == "HEV-Confirmed Case", doses_effective == 0,
         !is.na(avidity_mean_v1), !is.na(logmean_mfi_t1),
         logmean_mfi_t1 >= 3,
         !is.na(plasmapcr_mikrogen_vl_1_clean),
         !(plasmapcr_mikrogen_vl_1_clean > 1e20),
         !is.na(above_uloq)) %>%   # keep only samples with a standard-curve record
  mutate(range = case_when(
    above_uloq ~ "Above linear range (>ULOQ)",
    below_lloq ~ "Below linear range (<LLOQ)",
    TRUE       ~ "Within linear range") %>%
      factor(levels = c("Below linear range (<LLOQ)",
                        "Within linear range",
                        "Above linear range (>ULOQ)")))

rng_cols <- c("Below linear range (<LLOQ)" = "#999999",
              "Within linear range"        = "#559A2F",
              "Above linear range (>ULOQ)" = "#BB450D")

mfi_vl <- ggplot(mfi_vl_dat,
                 aes(x = logmean_mfi_t1, y = plasmapcr_mikrogen_vl_1_clean,
                     colour = range, shape = range)) +
  geom_point(size = 3, alpha = 0.85) +
  geom_smooth(data = mfi_vl_dat,
              aes(x = logmean_mfi_t1, y = plasmapcr_mikrogen_vl_1_clean,
                  linetype = "Overall (all cases)"),
              method = "loess", se = FALSE, span = 0.9,
              colour = scales::alpha("black", 0.75), linewidth = 0.8, inherit.aes = FALSE) +
  geom_smooth(data = filter(mfi_vl_dat, range == "Within linear range"),
              aes(x = logmean_mfi_t1, y = plasmapcr_mikrogen_vl_1_clean,
                  linetype = "Within linear range"),
              method = "loess", se = FALSE, span = 0.9,
              colour = scales::alpha("#559A2F", 2.0), linewidth = 0.9, inherit.aes = FALSE) +
  scale_y_log10() +
  scale_x_continuous(breaks = seq(3, 5, by = 0.25)) +
  scale_colour_manual(values = rng_cols, name = "Assay range") +
  scale_shape_manual(values = c("Below linear range (<LLOQ)" = 6,
                                "Within linear range"        = 16,
                                "Above linear range (>ULOQ)" = 2), name = "Assay range") +
  scale_linetype_manual(values = c("Overall (all cases)" = "solid",
                                   "Within linear range"  = "longdash"), name = "Fit") +
  labs(x = expression("Baseline [IgG] (log"[10]*" MFI)"),
       y = expression("Viral load (IU/mL, log"[10]*" scale)")) +
  theme_bw() +
  theme(legend.position = "bottom",
        legend.text  = element_text(size = 9),
        legend.title = element_text(size = 9))
ggsave(file.path(outdir, "supp_mfi_viral_load_final.png"), mfi_vl, width = 8.2, height = 6, dpi = 300)

message("02_figures.R: wrote figure_2.png + supp_immune_landscape.png + supp_mfi_viral_load_final.png")
