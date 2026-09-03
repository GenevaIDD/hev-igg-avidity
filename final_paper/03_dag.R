# =============================================================================
# 03_dag.R  —  Supplementary causal DAG, dagitty + ggdag
# =============================================================================
#
# Native dagitty d-separation checks + a ggdag figure.
# Sourced by supplement.qmd. Leaves in the environment:
#   hev_dag      the dagitty model
#   dag_checks   estimand -> adjustment-set results (a tibble)
#   dag_figure   the ggplot figure (also saved to outputs/)
#
# Structure (refined for ascertainment):
#   * Estimand = total effect of prior HEV infection on the OBSERVED outcome,
#     an ASCERTAINED case (PCR/IgM-confirmed). We split the true, unobserved
#     current INFECTION from the ASCERTAINED case, because prior immunity reaches
#     the observed outcome by TWO routes that observational data cannot separate:
#       - protection:  prior -> infection -> ascertained
#       - detection:   prior -> ascertained (immunity clears viremia, so a true
#                      reinfection is less likely to be PCR/IgM-detected — shown
#                      empirically: 29% vs 78% viremic at matched time since onset)
#     So the estimand is protection against DETECTED clinical disease; the detection
#     route is part of what "protection" measures and cannot be adjusted away.
#   * Prior infection is UNOBSERVED (latent); measured avidity is a specific-but-
#     insensitive MARKER of it (prior -> avidity). No arrow from infection into
#     avidity (secondary responses are memory-derived / high-avidity), so avidity
#     is not a descendant of the outcome -> exposure misclassification is
#     non-differential.
#   * Age is the only measured common cause of prior and current infection.
# =============================================================================

suppressPackageStartupMessages({
  library(dagitty)
  library(ggdag)
  library(ggplot2)
  library(dplyr)
})

hev_dag <- dagitty('dag {
  age         [pos="0,0.3"]
  prior       [latent, pos="1,-0.8"]
  avidity     [pos="2,0.6"]
  infection   [latent, pos="2.7,0.1"]
  ascertained [outcome, pos="4,-0.8"]
  age -> prior
  age -> infection
  prior -> avidity
  prior -> infection
  prior -> ascertained
  infection -> ascertained
  avidity -> ascertained
}')

# ---- d-separation checks ----------------------------------------------------
set1 <- adjustmentSets(hev_dag, exposure = "prior",   outcome = "ascertained", effect = "total")
set2 <- adjustmentSets(hev_dag, exposure = "avidity", outcome = "ascertained", effect = "direct")

fmt_set <- function(s) {
  if (length(s) == 0) return("none exists among observed")
  paste(sapply(s, function(x) paste0("{", paste(x, collapse = ", "), "}")), collapse = " or ")
}

dag_checks <- tibble::tibble(
  Estimand = c("Prior infection → ascertained case (total effect)",
               "Pre-infection avidity → ascertained case (direct)"),
  `Sufficient adjustment set` = c(fmt_set(set1), fmt_set(set2)),
  Note = c("Total effect on DETECTED disease; conflates protection (prior→infection→case) with detection (prior→case, via viral clearance) — not separable observationally.",
           "Not identified: the unobserved prior infection confounds it through non-avidity routes."))

# ---- figure -----------------------------------------------------------------
col_estimand <- "#E1A100"   # gold  — estimand endpoints (prior, ascertained)
col_marker   <- "#2C7FB8"   # blue  — measured avidity
col_latent   <- "#7B7B7B"   # grey  — unobserved current infection
col_cov      <- "grey55"    # measured covariate (age)

# One factor drives BOTH colour and shape, so the legend shows each node type with
# its true colour and shape (triangle = unobserved/latent, circle = observed).
role_levels <- c("Prior HEV infection (unobserved exposure)",
                 "Current infection (unobserved)",
                 "Measured avidity (marker)",
                 "Ascertained case (observed outcome)",
                 "Age (measured covariate)")
tg <- tidy_dagitty(hev_dag) |>
  dplyr::mutate(role = factor(dplyr::case_when(
    name == "prior"       ~ role_levels[1],
    name == "infection"   ~ role_levels[2],
    name == "avidity"     ~ role_levels[3],
    name == "ascertained" ~ role_levels[4],
    TRUE                  ~ role_levels[5]), levels = role_levels))

node_labels <- c(age = "Age", prior = "Prior HEV\ninfection",
                 avidity = "Measured\navidity", infection = "Current\ninfection",
                 ascertained = "Ascertained\ncase")
tg <- tg |> dplyr::mutate(lab = node_labels[name])

role_colours <- setNames(c(col_estimand, col_latent, col_marker, col_estimand, col_cov), role_levels)
role_shapes  <- setNames(c(17, 17, 16, 16, 16), role_levels)   # 17 = triangle (unobserved)

dag_figure <- ggplot(tg, aes(x = x, y = y, xend = xend, yend = yend)) +
  geom_dag_edges(edge_colour = "grey35") +
  # absent current-infection -> avidity edge (red dotted, no arrowhead), labelled clear of nodes
  annotate("segment", x = 2.6, y = 0.2, xend = 2.12, yend = 0.5,
           linetype = "dotted", colour = "#D7191C", linewidth = 0.6) +
  annotate("text", x = 2.33, y = 0.52, hjust = 0, vjust = 0.5, colour = "#D7191C",
           size = 2.6, fontface = "italic", lineheight = 0.95,
           label = "current infection does not\nlower measured avidity") +
  # detection route label, below the prior -> ascertained edge
  annotate("text", x = 2.5, y = -0.98, hjust = 0.5, colour = "#B2182B", size = 2.6, fontface = "italic",
           label = "detection route: prior immunity clears viremia, so fewer cases are ascertained") +
  geom_dag_point(aes(colour = role, shape = role), size = 24) +
  geom_dag_text(aes(label = lab), colour = "white", size = 2.7, lineheight = 0.9) +
  scale_colour_manual(values = role_colours, name = NULL) +
  scale_shape_manual(values = role_shapes, name = NULL) +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE, override.aes = list(size = 6)),
         shape  = guide_legend(nrow = 2, byrow = TRUE, override.aes = list(size = 6))) +
  theme_dag() +
  theme(legend.position = "bottom", legend.text = element_text(size = 8),
        legend.key.height = grid::unit(16, "pt"), plot.margin = margin(6, 12, 6, 12)) +
  expand_limits(x = c(-0.15, 4.35), y = c(-1.12, 1.08))

dir.create(here::here("R/final_paper/outputs"), showWarnings = FALSE, recursive = TRUE)
ggsave(here::here("R/final_paper/outputs/dag_supplement.pdf"), dag_figure, width = 9, height = 5.6)
ggsave(here::here("R/final_paper/outputs/dag_supplement.png"), dag_figure, width = 9, height = 5.6, dpi = 200)

if (!exists(".quiet_models")) {   # skip the console echo during document render
  message("03_dag.R: d-separation checks —")
  print(dag_checks)
  message("03_dag.R: wrote outputs/dag_supplement.{pdf,png}")
}
