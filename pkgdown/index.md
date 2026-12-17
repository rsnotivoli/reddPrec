# reddPrec <img src="man/figures/logo.png" align="right" height="160" alt="reddPrec logo" />

**reddPrec** (*Reconstruction of Daily Data - Precipitation*) is an R package
for the complete reconstruction of daily precipitation records. Starting from
raw station observations, it:

1. applies a **quality control** that removes suspect values by comparing
   each observation with its neighbours on the same day;
2. **fills the gaps** of every series, producing serially complete records
   with an uncertainty estimate for each value;
3. creates **gridded datasets** of daily precipitation and their uncertainty
   from the station data.

<img src="man/figures/workflow.svg" alt="reddPrec workflow" width="100%" />

All the estimates are computed day by day with a hybrid model (probability of
a wet day plus amount) fitted to the nearest observations, using environmental
variables such as elevation or coordinates as predictors. The model can be a
generalised linear model (the original method), a machine-learning algorithm,
or a function of your own. Version 3.0 adds tools for long series: enhanced
quality control of systematic problems and automatic homogenization.

The package was used to build, among others, the SPREAD dataset for Spain
(Serrano-Notivoli et al., 2017) and SC-PREC4SA for South America. The functions are designed for daily data, but they
also work with monthly and annual values.

## Installation

The stable version is on CRAN:

``` r
install.packages("reddPrec")
```

The development version, with the latest fixes, can be installed from GitHub:

``` r
# install.packages("remotes")
remotes::install_github("rsnotivoli/reddPrec")
```

## Where to start

* [**Get started**](articles/reddPrec.html): the full workflow (quality
  control, gap filling and gridding) with synthetic data that you can run
  without downloading anything.
* [**How the method works**](articles/methodology.html): the neighbour-based
  hybrid model and the QC criteria.
* [**Enhanced quality control**](articles/enhanced-qc.html) and
  [**Homogenization**](articles/homogenization.html): tools for long series.
* [**Learners**](articles/learners.html): available models, how to compare
  them and how to write your own.
* [**Working with real data**](articles/real-data-aemet.html): the workflow
  with AEMET observations for Spain.

## Functions

| Function | What it does |
|----------|--------------|
| [`qcPrec()`](reference/qcPrec.html) | Quality control of daily observations with five criteria; returns the cleaned data and the codes of the removed values. |
| [`gapFilling()`](reference/gapFilling.html) | Estimates every day and station from its neighbours, fills the gaps and optionally standardises the estimates. |
| [`gridPcp()`](reference/gridPcp.html) | Creates daily grids of precipitation and uncertainty (GeoTIFF), with fixed and optional daily-varying predictors. |
| [`learner_glm()`](reference/learner_glm.html), [`learner_rf()`](reference/learner_rf.html), [`learner_xgboost()`](reference/learner_xgboost.html), [`learner_svm()`](reference/learner_svm.html), [`learner_nn()`](reference/learner_nn.html) | Hybrid models (occurrence + amount) passed to the core functions through `model_fun`. |
| [`eqc_Ts()`](reference/eqc_Ts.html) | Runs the four enhanced QC tests on many stations at once. |
| [`eqc_Truncation()`](reference/eqc_Truncation.html), [`eqc_SmallGaps()`](reference/eqc_SmallGaps.html), [`eqc_WeeklyCycle()`](reference/eqc_WeeklyCycle.html), [`eqc_PrecisionRounding()`](reference/eqc_PrecisionRounding.html) | Individual tests for truncation, unreported small amounts, weekly cycles and precision or rounding changes (levels 0-2). |
| [`eqc_Plot()`](reference/eqc_Plot.html) | Six-panel visual summary of the enhanced QC tests for one series. |
| [`hmg_Ts()`](reference/hmg_Ts.html) | Automatic detection and adjustment of breakpoints (relative or absolute approach). |

## Citation

To cite the original package and method:

> Serrano-Notivoli R, de Luis M, Beguería S (2017). An R package for daily
> precipitation climate series reconstruction. *Environmental Modelling &
> Software* 89: 190-195. <https://doi.org/10.1016/j.envsoft.2016.11.005>

To cite version 3.0 and its new functions (machine-learning learners,
enhanced quality control and homogenization):

> Huerta A, Brönnimann S, de Luis M, Beguería S, Serrano-Notivoli R (2025).
> Enhancing daily precipitation reconstruction: an improved version of the
> reddPrec R package. *Environmental Modelling & Software* 195: 106717.
> <https://doi.org/10.1016/j.envsoft.2025.106717>
