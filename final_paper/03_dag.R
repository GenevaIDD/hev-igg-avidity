# =============================================================================
# 03_dag.R  —  Supplementary causal DAG, dagitty + ggdag
# =============================================================================
#
# Native dagitty d-separation checks + a ggdag figure.
# Sourced by supplement.qmd. Leaves in the environment:
#   hev_dag      the dagitty model (primary IgM-or-PCR case definition)
#   hev_dag_pcr  the same model under the PCR-confirmed case definition
#   dag_paths    open/blocked path table for both case definitions
#   dag_counts   open non-causal paths by graph (as drawn + each one-edge
#                sensitivity) and case definition; the supplement's summary table
#   (collider_sentence, psel_sentence and uoth_sentence below are computed but
#   not rendered in the supplement)
#   nondiff_primary / meas_open_primary / meas_open_pcr
#                is exposure misclassification non-differential (avidity
#                d-separated from the outcome given prior, age, selection), and
#                the open paths when it is not
#   dag_residual open, non-causal paths under each case definition
#   collider_sentence  one computed sentence about the collider paths
#   hev_dag_usel / hev_dag_usel_pcr / dag_paths_usel / dag_residual_usel /
#   n_open_usel_*
#                the U -> selection SENSITIVITY graph and its counts
#   hev_dag_psel / hev_dag_psel_pcr / dag_paths_psel / dag_residual_psel /
#   n_open_psel_* / psel_survivor / psel_sentence
#                the prior -> selection SENSITIVITY (immunity attenuates HEV
#                illness, so some reinfections never present) and its counts
#   hev_dag_uoth / hev_dag_uoth_pcr / dag_paths_uoth / dag_residual_uoth /
#   n_open_uoth_* / uoth_survivor / uoth_sentence
#                the U -> other_jaundice SENSITIVITY (shared exposure also
#                raises the risk of non-HEV jaundice, e.g. hepatitis A) and its
#                counts
#   dag_figure   the ggplot figure (also saved to outputs/)
#   n_collider_primary / n_collider_closed / collider_survivor
#                collider-path counts and the surviving path, used to build
#                collider_sentence
#
# -----------------------------------------------------------------------------
# The model
# -----------------------------------------------------------------------------
#   U               unmeasured shared exposure (water, sanitation, household and
#                   geographic exposure, duration of residence, mobility).
#                   Causes prior infection and current infection. It has NO
#                   edge into selection in the primary graph: the camp has one
#                   treatment centre, and the referral system brings residents
#                   who fall sick outside the camp to it.
#   other_jaundice  non-HEV causes of acute jaundice (malaria, HAV, HBV, ...).
#   selection       presented with acute jaundice and was enrolled. Conditioned
#                   on by design: everyone in the study has selection = 1.
#
# What follows from it:
#  1. `selection` is a descendant of `infection`, a mediator, so the total
#     effect in the source population is not identified. The estimand is the
#     effect among acute-jaundice presentations.
#  2. Conditioning on `selection` opens collider paths, all of which run through
#     other_jaundice -> ascertained (persistent IgM letting a non-HEV jaundice
#     count as a case). The PCR-confirmed definition deletes that edge, leaving
#     one back-door, prior <- U -> infection -> ascertained, which is what the
#     E-value in 04_reviewer_checks.R addresses. This holds for the graph as
#     drawn; see the sensitivity graphs below for edges that would change it.
#  3. The back-door is toward the null if U raises both prior and current
#     infection. The collider paths have no determined sign, so no overall
#     direction of bias is claimed.
# =============================================================================

suppressPackageStartupMessages({
  library(dagitty)
  library(ggdag)
  library(ggplot2)
  library(dplyr)
})

# ---- node declarations shared by both case definitions ----------------------
# Positions are cosmetic only: dagitty ignores them when enumerating paths.
# ggdag renders larger y upward.
dag_decl <- '
  avidity        [pos="1.9,3.0"]
  U              [latent, pos="0,1.9"]
  prior          [latent, exposure, pos="1.9,1.7"]
  age            [pos="0,-0.5"]
  infection      [latent, pos="3.6,0.1"]
  ascertained    [outcome, pos="6.3,1.5"]
  selection      [pos="5.5,-1.3"]
  other_jaundice [latent, pos="3.0,-1.5"]
'
dag_edges <- '
  age -> prior
  age -> infection
  age -> other_jaundice
  U -> prior
  U -> infection
  prior -> avidity
  prior -> infection
  prior -> ascertained
  infection -> ascertained
  infection -> selection
  other_jaundice -> selection
'
# Current infection affects the measured index: a primary infection produces
# the low-avidity IgG the assay reads. It leaves the open paths from
# `prior` to `ascertained` unchanged, because `avidity` is then a collider that
# is not conditioned on; what it changes is the measurement check below.
dag_edges <- paste0(dag_edges, '  infection -> avidity\n')
# Present only under the primary (IgM-or-PCR) case definition: persistent IgM
# lets jaundice from another cause be ascertained as an HEV case.
edge_igm <- '  other_jaundice -> ascertained\n'

# SENSITIVITY ONLY: unmeasured exposure also drives presentation. Not in the
# primary graph (see the header).
edge_usel <- '  U -> selection\n'

# SENSITIVITY ONLY: prior immunity attenuates HEV illness, so some reinfections
# never present. This is an exposure -> selection edge, not an edge out of the
# measured avidity index.
edge_psel <- '  prior -> selection\n'

# SENSITIVITY ONLY: shared exposure also raises the risk of other causes of
# jaundice (hepatitis A is faecal-oral). With this edge a collider path survives
# the PCR restriction. The competing-cause table in 04_reviewer_checks.R does
# not test it: prior and other_jaundice are already d-connected given selection.
edge_uoth <- '  U -> other_jaundice\n'

hev_dag     <- dagitty(paste0('dag {', dag_decl, dag_edges, edge_igm, '}'))
hev_dag_pcr <- dagitty(paste0('dag {', dag_decl, dag_edges, '}'))
hev_dag_usel     <- dagitty(paste0('dag {', dag_decl, dag_edges, edge_igm, edge_usel, '}'))
hev_dag_usel_pcr <- dagitty(paste0('dag {', dag_decl, dag_edges, edge_usel, '}'))
hev_dag_psel     <- dagitty(paste0('dag {', dag_decl, dag_edges, edge_igm, edge_psel, '}'))
hev_dag_psel_pcr <- dagitty(paste0('dag {', dag_decl, dag_edges, edge_psel, '}'))
hev_dag_uoth     <- dagitty(paste0('dag {', dag_decl, dag_edges, edge_igm, edge_uoth, '}'))
hev_dag_uoth_pcr <- dagitty(paste0('dag {', dag_decl, dag_edges, edge_uoth, '}'))

# =============================================================================
# Path analysis
# =============================================================================
# `selection` is conditioned on BY DESIGN (the study enrolled only acute-jaundice
# presentations), so it belongs in the conditioning set for every check; `age` is
# the measured covariate we adjust for.

Z_design <- c("age", "selection")

path_tbl <- function(g, label) {
  pp <- paths(g, "prior", "ascertained", Z = Z_design)
  tibble::tibble(`Case definition` = label,
                 Path = pp$paths,
                 Status = ifelse(pp$open, "open", "blocked")) |>
    mutate(Kind = case_when(
      grepl("^prior ->", Path) & !grepl("<-", Path) ~ "causal (part of the estimand)",
      # Blocked rows. Paths through the measured index are blocked there:
      # `avidity` is a collider (prior -> avidity <- infection) with no
      # descendant, and it is not in the conditioning set.
      Status == "blocked" & grepl("-> avidity <-", Path) ~
        "blocked at measured avidity, a collider that is not conditioned on",
      # No OTHER path is blocked by an unconditioned collider: `selection` is in
      # the conditioning set, and `infection` always has the conditioned
      # `selection` as a descendant, so neither can close a path. For those,
      # adjustment for age is the only thing that blocks.
      Status == "blocked" ~ "blocked by adjustment for age",
      # Open rows. Note that conditioning on `selection` also opens a collider
      # at `infection`, because selection is a DESCENDANT of infection.
      grepl("infection <-", Path) ~
        "collider at current infection, opened by conditioning on its descendant (selection)",
      grepl("<- U ->", Path) & grepl("selection <-", Path) ~
        "back-door via U, through the selection collider",
      grepl("<- U ->", Path)      ~ "back-door via unmeasured shared exposure U",
      grepl("selection <-", Path) ~ "collider opened by selection",
      TRUE                        ~ "back-door via age"))
}

dag_paths <- bind_rows(path_tbl(hev_dag,     "Primary (IgM or PCR)"),
                       path_tbl(hev_dag_pcr, "PCR-confirmed only"))

# The same enumeration under each sensitivity graph.
dag_paths_usel <- bind_rows(
  path_tbl(hev_dag_usel,     "Primary (IgM or PCR)"),
  path_tbl(hev_dag_usel_pcr, "PCR-confirmed only"))
dag_paths_psel <- bind_rows(
  path_tbl(hev_dag_psel,     "Primary (IgM or PCR)"),
  path_tbl(hev_dag_psel_pcr, "PCR-confirmed only"))
dag_paths_uoth <- bind_rows(
  path_tbl(hev_dag_uoth,     "Primary (IgM or PCR)"),
  path_tbl(hev_dag_uoth_pcr, "PCR-confirmed only"))

# Residual (open, non-causal) paths under each case definition.
dag_residual <- dag_paths |>
  filter(Status == "open",
         !grepl("^causal", Kind))

dag_residual_usel <- dag_paths_usel |>
  filter(Status == "open",
         !grepl("^causal", Kind))

dag_residual_psel <- dag_paths_psel |>
  filter(Status == "open",
         !grepl("^causal", Kind))

dag_residual_uoth <- dag_paths_uoth |>
  filter(Status == "open",
         !grepl("^causal", Kind))

# =============================================================================
# Measurement of the exposure
# =============================================================================
# Misclassification of prior infection by the avidity index is non-differential
# if, given true prior infection (and what the analysis conditions on), the
# index carries no further information about case status: avidity _||_
# ascertained | prior, age, selection. With infection -> avidity in the graph
# this does not hold. Computed so the statement tracks the model.
Z_meas <- c("prior", Z_design)
meas_paths <- function(g) {
  pp <- paths(g, "avidity", "ascertained", Z = Z_meas)
  pp$paths[pp$open]
}
nondiff_primary <- dseparated(hev_dag, "avidity", "ascertained", Z_meas)
meas_open_primary <- meas_paths(hev_dag)
meas_open_pcr     <- meas_paths(hev_dag_pcr)

n_resid <- function(lab) sum(dag_residual$`Case definition` == lab)

# Collider paths among the residual ones. A collider is a node with two
# arrowheads into it, i.e. "-> X <-" anywhere in the path string. Computed here
# rather than typed, so they track the graph.
has_collider <- function(p) grepl("->[^<>]*<-", p)
n_collider <- function(lab)
  sum(dag_residual$`Case definition` == lab & has_collider(dag_residual$Path))

n_collider_primary <- n_collider("Primary (IgM or PCR)")
n_collider_pcr     <- n_collider("PCR-confirmed only")
n_collider_closed  <- n_collider_primary - n_collider_pcr

# Sensitivity counts, for the supplement's statement of what the edge would cost.
n_resid_usel <- function(lab) sum(dag_residual_usel$`Case definition` == lab)
n_open_usel_primary <- n_resid_usel("Primary (IgM or PCR)")
n_open_usel_pcr     <- n_resid_usel("PCR-confirmed only")

n_resid_psel <- function(lab) sum(dag_residual_psel$`Case definition` == lab)
n_open_psel_primary <- n_resid_psel("Primary (IgM or PCR)")
n_open_psel_pcr     <- n_resid_psel("PCR-confirmed only")

n_resid_uoth <- function(lab) sum(dag_residual_uoth$`Case definition` == lab)
n_open_uoth_primary <- n_resid_uoth("Primary (IgM or PCR)")
n_open_uoth_pcr     <- n_resid_uoth("PCR-confirmed only")

# Open non-causal paths by graph and case definition: the supplement's summary
# table. One row for the graph as drawn, one for each single-edge sensitivity.
dag_counts <- tibble::tibble(
  Graph = c("Graph as drawn",
            "With U -> selection",
            "With prior infection -> selection",
            "With U -> other causes of jaundice"),
  `Primary (IgM or PCR)` = c(n_resid("Primary (IgM or PCR)"), n_open_usel_primary,
                             n_open_psel_primary, n_open_uoth_primary),
  `PCR-confirmed only`   = c(n_resid("PCR-confirmed only"), n_open_usel_pcr,
                             n_open_psel_pcr, n_open_uoth_pcr))

# Figure-bound strings must stay ASCII: the pdf device warns on U+2192/U+2190.
# md_arrows() is for prose only, where the surrounding text uses real arrows.
md_arrows <- function(x) {
  if (length(x) == 0 || is.na(x)) return(x)
  gsub("<-", "\u2190", gsub("->", "\u2192", x))
}

pretty_path <- function(p) {
  p <- gsub("\\bascertained\\b", "case", p)
  p <- gsub("\\binfection\\b", "current infection", p)
  p <- gsub("\\bother_jaundice\\b", "other jaundice", p)
  p
}
# May legitimately be empty: with no U -> selection edge every collider path
# runs through other_jaundice -> ascertained, and the PCR restriction closes all
# of them. Guarded, because an unguarded [1] on an empty vector yields NA, and
# that NA reached both the figure annotation and the supplement's caption.
.surv <- dag_residual$Path[dag_residual$`Case definition` == "PCR-confirmed only" &
                             has_collider(dag_residual$Path)]
collider_survivor <- if (length(.surv)) pretty_path(.surv[1]) else NA_character_

# The path the prior -> selection sensitivity adds that the PCR restriction does
# NOT close -- the reason that edge would matter if it were real.
psel_survivor <- {
  v <- setdiff(dag_residual_psel$Path[dag_residual_psel$`Case definition` == "PCR-confirmed only"],
               dag_residual$Path[dag_residual$`Case definition` == "PCR-confirmed only"])
  if (length(v)) pretty_path(v[1]) else NA_character_
}

# One computed clause (not rendered in the supplement), guarded like collider_sentence so an
# empty setdiff cannot print "is NA" into the deliverable.
psel_sentence <- if (is.na(psel_survivor)) {
  sprintf(paste0("the counts become %d and %d, and no additional path survives ",
                 "the PCR restriction"), n_open_psel_primary, n_open_psel_pcr)
} else {
  sprintf(paste0("the counts become %d and %d, and the path the PCR restriction ",
                 "then fails to close is %s"),
          n_open_psel_primary, n_open_psel_pcr, md_arrows(psel_survivor))
}

# The same for the U -> other_jaundice sensitivity: the path it adds that the
# PCR restriction does not close.
uoth_survivor <- {
  v <- setdiff(dag_residual_uoth$Path[dag_residual_uoth$`Case definition` == "PCR-confirmed only"],
               dag_residual$Path[dag_residual$`Case definition` == "PCR-confirmed only"])
  if (length(v)) pretty_path(v[1]) else NA_character_
}
uoth_sentence <- if (is.na(uoth_survivor)) {
  sprintf(paste0("the counts become %d and %d, and no additional path survives ",
                 "the PCR restriction"), n_open_uoth_primary, n_open_uoth_pcr)
} else {
  sprintf(paste0("the counts become %d and %d, and a collider path then survives ",
                 "the PCR restriction, %s"),
          n_open_uoth_primary, n_open_uoth_pcr, md_arrows(uoth_survivor))
}

# One sentence, computed from the counts. Not drawn on the figure, so it may
# carry real arrow glyphs; md_arrows() is applied at the end.
# Lower-case start so it can be embedded in a sentence.
collider_sentence <- if (n_collider_primary == 0) {
  "conditioning on selection opens no collider path"
} else if (n_collider_pcr == 0) {
  sprintf(paste0("conditioning on selection opens %d collider path%s, and all of ",
                 "them close under the PCR-confirmed case definition, leaving ",
                 "only the ordinary back-door through U"),
          n_collider_primary, if (n_collider_primary == 1) "" else "s")
} else {
  sprintf(paste0("conditioning on selection opens %d collider path%s; %d close%s ",
                 "under the PCR-confirmed case definition, and the one that ",
                 "survives is %s"),
          n_collider_primary, if (n_collider_primary == 1) "" else "s",
          n_collider_closed,  if (n_collider_closed == 1) "s" else "",
          collider_survivor)
}
collider_sentence <- md_arrows(collider_sentence)

# =============================================================================
# Figure
# =============================================================================
col_estimand <- "#E1A100"   # gold  — estimand endpoints (prior, ascertained)
col_marker   <- "#2C7FB8"   # blue  — measured avidity
col_latent   <- "#8A8A8A"   # mid grey   — unobserved
col_cov      <- "#CFCFCF"   # light grey — measured covariate (age). Distinct
                            # from col_latent on purpose: the previous pair
                            # (#7B7B7B / grey55) differed by about 8% lightness,
                            # so "unobserved" and "measured" were separated by
                            # node shape alone. Light enough to need dark text.
col_sel      <- "#3D3D3D"   # conditioned-on selection node

role_levels <- c("Prior HEV infection (unobserved exposure)",
                 "Unobserved (current infection, other jaundice causes, shared exposure U)",
                 "Measured avidity (marker)",
                 "Ascertained case (observed outcome)",
                 "Age (measured covariate)",
                 "Selection into surveillance (conditioned on by design)")

tg <- tidy_dagitty(hev_dag) |>
  mutate(role = factor(case_when(
    name == "prior"       ~ role_levels[1],
    name %in% c("infection", "other_jaundice", "U") ~ role_levels[2],
    name == "avidity"     ~ role_levels[3],
    name == "ascertained" ~ role_levels[4],
    name == "selection"   ~ role_levels[6],
    TRUE                  ~ role_levels[5]), levels = role_levels))

node_labels <- c(age = "Age", U = "Shared\nexposure",
                 prior = "Prior HEV\ninfection", avidity = "Measured\navidity",
                 infection = "Current\ninfection", other_jaundice = "Other\njaundice\ncauses",
                 selection = "Selection\n(acute\njaundice)",
                 ascertained = "Ascertained\ncase")
# Triangles need more marker area than circles to hold the same label, and a
# triangle's centroid sits below the visual centre of its glyph, so triangle
# labels are nudged up. `ty` is a label-only y: the node itself stays at `y`.
.tri <- c("U", "prior", "infection", "other_jaundice")
tg <- tg |> mutate(lab = node_labels[name],
                   sz  = case_when(name %in% .tri   ~ 25,
                                   name == "selection" ~ 21,
                                   TRUE                ~ 22),
                   ty  = ifelse(name %in% .tri, y + 0.10, y))

role_colours <- setNames(c(col_estimand, col_latent, col_marker, col_estimand, col_cov, col_sel),
                         role_levels)
role_shapes  <- setNames(c(17, 17, 16, 16, 16, 15), role_levels)  # 17 triangle, 15 square

# White on the light grey `age` node would be unreadable, so node labels are
# drawn in two layers rather than one.
tg_light <- tg |> filter(name == "age")
tg_dark  <- tg |> filter(name != "age")

dag_figure <- ggplot(tg, aes(x = x, y = y, xend = xend, yend = yend)) +
  # ggdag's default edge cap is circle(8, "mm"), which is right for its default
  # node size but not for markers this large: age -> prior finished UNDER the
  # gold triangle. The cap is a circle while the binding glyphs are triangles,
  # whose boundary runs from the inradius (R/2, edge midpoint) out to the
  # circumradius (R, vertex) depending on where an edge arrives, so the value
  # that matters is the largest boundary distance over ARRIVING edges, not the
  # largest glyph. Measured on the rendered panel (235.7 x 148.7 mm; 30.71 mm
  # per x-unit, 26.24 per y-unit) that worst case is age -> prior at 10.4 mm.
  # 10.8 clears every arrowhead and leaves ~2.5 mm at the circles, which reads
  # as a deliberate gap rather than a misfit.
  # ggraph is a hard Import of ggdag, so ggraph::circle needs no new dependency.
  geom_dag_edges(edge_colour = "grey45",
                 start_cap = ggraph::circle(10.8, "mm"),
                 end_cap   = ggraph::circle(10.8, "mm")) +
  geom_dag_point(aes(colour = role, shape = role, size = sz)) +
  geom_dag_text(data = tg_dark,  aes(y = ty, label = lab),
                colour = "white",  size = 2.35, lineheight = 0.92) +
  geom_dag_text(data = tg_light, aes(y = ty, label = lab),
                colour = "grey15", size = 2.35, lineheight = 0.92) +
  scale_colour_manual(values = role_colours, name = NULL) +
  scale_shape_manual(values = role_shapes, name = NULL) +
  scale_size_identity() +
  # Default 5% expansion left a visible empty band above and below the graph.
  scale_x_continuous(expand = ggplot2::expansion(mult = 0.015)) +
  scale_y_continuous(expand = ggplot2::expansion(mult = 0.015)) +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE, override.aes = list(size = 4.5)),
         shape  = guide_legend(nrow = 2, byrow = TRUE)) +
  theme_dag() +
  theme(legend.position = "bottom", legend.text = element_text(size = 7),
        legend.key.height = grid::unit(13, "pt"),
        legend.box.spacing = grid::unit(2, "pt"),
        plot.margin = margin(4, 8, 4, 8)) +
  # Just past the node glyphs on each side; the graph fills the panel.
  expand_limits(x = c(-0.55, 6.90), y = c(-2.05, 3.45))

dir.create(here::here("final_paper/outputs"), showWarnings = FALSE, recursive = TRUE)
# Keep these in step with the fig.width / fig.height of supplement.qmd's
# `dag-figure` chunk, which re-renders the same object rather than reading these.
ggsave(here::here("final_paper/outputs/dag_supplement.pdf"), dag_figure, width = 9.5, height = 6.6)
ggsave(here::here("final_paper/outputs/dag_supplement.png"), dag_figure, width = 9.5, height = 6.6, dpi = 200)

if (!exists(".quiet_models")) {   # skip the console echo during document render
  message("03_dag.R: open non-causal path counts —")
  print(as.data.frame(dag_counts), right = FALSE)
  message("\n03_dag.R: open non-causal paths —")
  print(as.data.frame(dag_residual), right = FALSE)
  message("\n03_dag.R: wrote outputs/dag_supplement.{pdf,png}")
}
