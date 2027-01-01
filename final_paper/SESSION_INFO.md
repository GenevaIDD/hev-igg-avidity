# Software environment

The versions the released analysis was rendered with. Recorded 2026-12-21 from
the session that rendered both documents. The rendered files are not tracked here.

Quarto renders both documents from the scripts in this directory; nothing is
cached between runs, so a reader with these versions reproduces every number
from `data/dat.csv` and `data/plates.csv`.

## R

| | |
|---|---|
| R | 4.5.1 (2025-06-13), "Great Square Root" |
| Platform | aarch64-apple-darwin20 |
| Quarto | 1.7.31 |

R ≥ 4.1 is required for the native `|>` pipe.

## Packages

| Package | Version |
|---|---|
| `cowplot` | 1.2.0 |
| `dagitty` | 0.3.4 |
| `dplyr` | 1.1.4 |
| `flextable` | 0.9.9 |
| `forcats` | 1.0.0 |
| `ggdag` | 0.2.13 |
| `ggplot2` | 4.0.2 |
| `ggraph` | 2.2.2 |
| `here` | 1.0.2 |
| `knitr` | 1.50 |
| `lme4` | 1.1.37 |
| `officer` | 0.6.10 |
| `purrr` | 1.2.2 |
| `readr` | 2.1.5 |
| `scales` | 1.4.0 |
| `survey` | 4.5 |
| `table1` | 1.5.1 |
| `tibble` | 3.3.0 |
| `tidyr` | 1.3.1 |
| `tidyverse` | 2.0.0 |

`splines`, `stats` and `grid` come with base R; `grid` is called directly in
`03_dag.R` for the DAG figure's legend spacing.

`ggraph` is a dependency of `ggdag`; it is called directly in `03_dag.R` for the
DAG figure.

## Reproducibility notes

See [`README.md`](../README.md) for how to render (run from the repository root, in
a UTF-8 locale).

- The jitter in Figure 2 panels C–E is seeded in `02_figures.R`, so repeated
  renders give identical figures. No model in `01_models.R`, `03_dag.R` or
  `04_reviewer_checks.R` simulates or resamples.
- One stochastic fallback exists and is **not** seeded: the Table 1 p-values in
  `paper_results.qmd` fall back to `fisher.test(simulate.p.value = TRUE,
  B = 5000)` if the exact test fails. It does not fire on the current data
  (the exact test succeeds with `workspace = 2e8`), so the released numbers are
  deterministic; a future dataset that triggers it would not be.
