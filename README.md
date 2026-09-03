# HEV IgG Avidity: analysis code and data

Reproducible code and de-identified data for the main-text results and
supplementary material of the Bentiu, South Sudan anti-HEV IgG avidity study.

Rendering the two Quarto documents reproduces every table, figure, and in-text
estimates in the paper from the minimal data alone.

## Contents

```
R/final_paper/
├── README.md              — this file
├── 00_prep.R              — loads the data, restores factor levels + labels,
│                            builds `dat`, `tab1_dat`, `fmt_p()`
├── 01_models.R            — sampling weights + all fitted models and estimates
├── 02_figures.R           — main Figure 1 + supplementary figures
├── 03_dag.R               — causal DAG and d-separation checks (supplement)
├── paper_results.qmd      — MAIN-TEXT results --> paper_results.html
├── supplement.qmd         — SUPPLEMENTARY material --> supplement.html
├── data/
│   ├── dat.csv               — de-identified analysis dataset
│   └── DATA_DICTIONARY.md    — codebook
├── figures/
│   └── figure_S1.svg         — static assay-QC figure (Fig S1; not code-generated)
└── outputs/                  — rendered tables & figures (.docx/.png/.pdf), written on render
```

## How the pipeline fits together

Both documents `source()` the numbered scripts in order in their setup chunk:

```
00_prep.R: dat (N=1007), tab1_dat (N=366), fmt_p()
01_models.R: weights (`w`), analytic population, protection models,
               threshold sweep, severity, immune landscape, competing-cause analyses
02_figures.R: figure_1_v1 (+ supplement: fig_immune_landscape, mfi_vl)
03_dag.R: dag_figure, dag_checks (supplement only)
```

`paper_results.qmd` sources 00, 01, 02; `supplement.qmd` sources 00, 01, 03, 02.

## Requirements

- R (≥ 4.1, for the native `|>` pipe) and [Quarto](https://quarto.org).
- R packages: `here`, `tidyverse`, `table1`, `flextable`, `officer`,
  `cowplot`, `scales`, `survey`, `lme4`, `dagitty`, `ggdag`
  (`splines` from base R).

```r
install.packages(c("here","tidyverse","table1","flextable","officer",
                   "cowplot","scales","survey","lme4","dagitty","ggdag"))
```

## How to render

Run from the **repository root**;
paths are resolved with `here::here()` against that root.

```bash
quarto render R/final_paper/paper_results.qmd
quarto render R/final_paper/supplement.qmd
```

On a bare command line, set a UTF-8 locale so accented labels read correctly:

```bash
LANG=en_US.UTF-8 quarto render R/final_paper/paper_results.qmd
```

Exported tables/figures (`.docx`, `.png`, `.pdf`) are written to `R/final_paper/outputs/`.


## Data

`data/dat.csv` is de-identified
Review [`data/DATA_DICTIONARY.md`](data/DATA_DICTIONARY.md) for variable codebook.
