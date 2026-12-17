# reddPrec <a href="https://rsnotivoli.github.io/reddPrec/"><img src="man/figures/logo.png" align="right" height="139" alt="reddPrec website" /></a>

<!-- badges: start -->
[![CRAN status](https://www.r-pkg.org/badges/version/reddPrec)](https://CRAN.R-project.org/package=reddPrec)
[![CRAN downloads](https://cranlogs.r-pkg.org/badges/grand-total/reddPrec)](https://CRAN.R-project.org/package=reddPrec)
[![Website](https://img.shields.io/badge/docs-website-2a6fa8)](https://rsnotivoli.github.io/reddPrec/)
<!-- badges: end -->

**reddPrec** (*Reconstruction of Daily Data - Precipitation*) reconstructs
daily precipitation records from station observations. It:

1. applies a **quality control** to the raw observations (`qcPrec()`);
2. **fills the gaps** of every series, producing serially complete records
   with an uncertainty estimate for each value (`gapFilling()`);
3. creates **gridded datasets** of daily precipitation and their uncertainty
   (`gridPcp()`).

All estimates are computed day by day with a hybrid model (wet-day
probability plus amount) fitted to the nearest observations, with
environmental variables as predictors. The model can be a generalised linear
model, a machine-learning algorithm or a function of your own. The package
also includes tools for long series: enhanced quality control (`eqc_*()`)
and automatic homogenization (`hmg_Ts()`).

**Documentation, tutorials with synthetic data and the full function
reference: <https://rsnotivoli.github.io/reddPrec/>**

<img src="man/figures/workflow.svg" alt="reddPrec workflow" width="100%" />

## Installation

Install the released version from CRAN:

``` r
install.packages("reddPrec")
```

or the development version from GitHub:

``` r
# install.packages("remotes")
remotes::install_github("rsnotivoli/reddPrec")
```

## Getting started

The [Get started](https://rsnotivoli.github.io/reddPrec/articles/reddPrec.html)
tutorial runs the whole workflow (quality control, gap filling and gridding)
on a synthetic dataset, so it works without downloading any data. Other
articles cover the
[method](https://rsnotivoli.github.io/reddPrec/articles/methodology.html),
[enhanced quality control](https://rsnotivoli.github.io/reddPrec/articles/enhanced-qc.html),
[homogenization](https://rsnotivoli.github.io/reddPrec/articles/homogenization.html),
the available [learners](https://rsnotivoli.github.io/reddPrec/articles/learners.html)
and an example with
[real AEMET data](https://rsnotivoli.github.io/reddPrec/articles/real-data-aemet.html).

## Citation

To cite the original package and method:

> Serrano-Notivoli R, de Luis M, Beguería S (2017). An R package for daily
> precipitation climate series reconstruction. *Environmental Modelling &
> Software* 89: 190-195. <https://doi.org/10.1016/j.envsoft.2016.11.005>

To cite version 3.0 and its new functions:

> Huerta A, Brönnimann S, de Luis M, Beguería S, Serrano-Notivoli R (2025).
> Enhancing daily precipitation reconstruction: an improved version of the
> reddPrec R package. *Environmental Modelling & Software* 195: 106717.
> <https://doi.org/10.1016/j.envsoft.2025.106717>
