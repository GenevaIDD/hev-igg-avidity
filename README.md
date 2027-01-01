# HEV IgG Avidity: analysis code and data

Reproducible code and de-identified data for the main-text results and
supplementary material of the Bentiu, South Sudan anti-HEV IgG avidity study.

Rendering the two Quarto documents reproduces every table, figure, and in-text
estimate in the paper from the minimal data alone, except three static figures
(participant flow, dilution factor, assay QC), which are included as image files.

## Contents

```
final_paper/
├── SESSION_INFO.md        — R, Quarto and package versions
├── 00_prep.R              — loads the data, restores factor levels + labels,
│                            builds `dat`, `tab1_dat`, `fmt_p()`; also holds
│                            the supplementary figure/table numbering
│                            (`supp_items`, `s_lab()`, `s_num()`)
├── 01_models.R            — sampling weights + all fitted models and estimates
├── 02_figures.R           — main Figure 2 (five-panel) + supplementary figures
├── 03_dag.R               — causal DAG and d-separation checks (supplement).
│                            The primary graph has NO U -> selection edge; that
│                            edge is built and reported as a sensitivity.
│                            Current infection -> measured avidity IS in the
│                            primary graph
├── 04_reviewer_checks.R   — test-negative representativeness checks and the
│                            E-values, and the grid for exposure
│                            misclassification that differs by case status
│                            (supplement)
├── paper_results.qmd      — MAIN-TEXT results --> paper_results.html
├── supplement.qmd         — SUPPLEMENTARY material --> supplement.html, supplement.docx
├── data/
│   ├── dat.csv               — de-identified analysis dataset
│   ├── plates.csv            — de-identified avidity ELISA plate data (replicate ODs;
│   │                           assay-variability figure in the supplement)
│   └── DATA_DICTIONARY.md    — codebook
├── figures/                  — TRACKED figures (unlike outputs/, these survive a clone)
│   ├── figure_dilution.png   — static dilution-factor figure (Fig S1; not code-generated)
│   ├── figure_assay_qc.svg   — static assay-QC figure (Fig S3; not code-generated)
│   ├── figure_assay_qc.png   — the same figure as PNG, for the Word render
│   └── flow_avidity.png      — static participant-flow figure (main-text Figure 1)
└── outputs/                  — rendered tables & figures (.docx/.png/.pdf), written on render
```

## How the pipeline fits together

Both documents `source()` the numbered scripts in order in their setup chunk:

```
00_prep.R: dat (N=1007), tab1_dat (N=366), fmt_p(), supp_items, s_lab(), s_num()
01_models.R: weights (`w`), analytic population, protection models,
               threshold sweep, severity, immune landscape, competing-cause analyses
02_figures.R: figure_2 (+ supplement: fig_immune_landscape, mfi_vl)
03_dag.R: dag_figure, dag_counts, dag_paths, dag_residual,
               nondiff_primary, meas_open_primary/_pcr (is exposure
               misclassification non-differential),
               n_collider_primary/_closed, collider_survivor, plus the
               three SENSITIVITY graphs and their counts: U -> selection
               (hev_dag_usel, n_open_usel_*), prior -> selection
               (hev_dag_psel, n_open_psel_*, psel_survivor),
               U -> other jaundice (hev_dag_uoth, n_open_uoth_*,
               uoth_survivor)
               (supplement only)
04_reviewer_checks.R: control_composition_bands, control_composition,
               control_age_by_band, control_altcause_models, case_fractions,
               evalue_tbl, misclass_obs, misclass_grid,
               misclass_tip (supplement only)
```

`paper_results.qmd` sources 00, 01, 02; `supplement.qmd` sources 00, 01, 03, 04,
02.

## Figure and table numbering

Main text: Figure 1 is the participant-flow diagram (`figures/flow_avidity.png`),
Figure 2 the five-panel figure (`figure_2`, saved as `outputs/figure_2.png`), and
Table 1 the study population.

Supplement: figures and tables have separate sequences, each starting at S1 --
Figures S1-S8 and Tables S1-S14 -- with all figures before all tables, each
group in order of first mention in the manuscript. The document has a
"Supplementary Figures" section and a "Supplementary Tables" section to match.
Since the two sequences collide, give the kind with the number
("Supplementary Table S5", never "S5"). The order is the vector `supp_items` in
`00_prep.R`; every heading, caption and cross-reference in both documents takes
its label from `s_lab()` or `s_num()`. To move or add an item, edit `supp_items`
and move the section in `supplement.qmd` to match, rather than typing a number.

## Requirements

- R (≥ 4.1, for the native `|>` pipe) and [Quarto](https://quarto.org).
- R packages: `here`, `tidyverse`, `table1`, `flextable`, `officer`,
  `cowplot`, `scales`, `survey`, `lme4`, `dagitty`, `ggdag`
  (`splines` from base R).

The exact R and package versions the released analysis was rendered with are in
[`final_paper/SESSION_INFO.md`](final_paper/SESSION_INFO.md).

```r
install.packages(c("here","tidyverse","table1","flextable","officer",
                   "cowplot","scales","survey","lme4","dagitty","ggdag"))
```

## How to render

Run from the **repository root**;
paths are resolved with `here::here()` against that root.

```bash
quarto render final_paper/paper_results.qmd
quarto render final_paper/supplement.qmd
```

On a bare command line, set a UTF-8 locale so accented labels read correctly:

```bash
LANG=en_US.UTF-8 quarto render final_paper/paper_results.qmd
```

Exported tables/figures (`.docx`, `.png`, `.pdf`) are written to `final_paper/outputs/`.


## Data

`final_paper/data/dat.csv` and `final_paper/data/plates.csv` are de-identified.
Review [`final_paper/data/DATA_DICTIONARY.md`](final_paper/data/DATA_DICTIONARY.md) for the variable codebook.
