
<!-- README.md is generated from README.Rmd. Please edit that file -->

# metaSurvMissCI

<!-- badges: start -->

<!-- badges: end -->

`metaSurvMissCI` imputes missing standard errors (SEs) for meta-analysis
of survival probabilities at a specified time.

- `impute_se_surv()` derives SEs from reported confidence intervals and
  imputes missing SEs from aggregate data. By default, it applies a
  fractional pseudo-event correction to survival estimates of 1 and uses
  weighted borrowing of time-specific event information to estimate
  missing risk-set sizes. See [Maruo et
  al. (2026)](https://arxiv.org/abs/2611.33600).
- `impute_se_surv_legacy()` reproduces the original implementation of
  [Maruo et al. (2025)](https://doi.org/10.1017/rsm.2025.10024).
- `forest_surv()` draws a forest plot of pooled survival probabilities.

For usage and examples, see `?impute_se_surv`, `?impute_se_surv_legacy`,
and `?forest_surv`.

## Installation

You can install the development version of metaSurvMissCI from
[GitHub](https://github.com/) with:

``` r
# install.packages("devtools")
devtools::install_github("kzkzmr/metaSurvMissCI")
```

## Example

``` r
library(metaSurvMissCI)
library(meta)
```

``` r
data("metadata_chordoma")
impdata <- impute_se_surv(data = metadata_chordoma, St = "PFS5y",
                          LCL = "PFSL5y", UCL = "PFSU5y", n = "n",
                          nt = "n_5yPFS", ne = "ne_PFS", p = "pr_PFS")
meta_imp <- metagen(TE = tr_St, seTE = tr_SE, studlab = Study,
                     data = impdata, method.tau = "REML")
forest_surv(meta_imp, xlim = c(30, 100), estlab = "5-year PFS (%)",
           addrows.below.overall = 2)
```

<img src="man/figures/README-example-1.png" alt="" width="100%" />
