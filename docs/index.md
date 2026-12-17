# reddPrec

**reddPrec** (*Reconstruction of Daily Data - Precipitation*) is an R
package for the complete reconstruction of daily precipitation records.
Starting from raw station observations, it:

1.  applies a **quality control** that removes suspect values by
    comparing each observation with its neighbours on the same day;
2.  **fills the gaps** of every series, producing serially complete
    records with an uncertainty estimate for each value;
3.  creates **gridded datasets** of daily precipitation and their
    uncertainty from the station data.

![reddPrec workflow](reference/figures/workflow.svg)

All the estimates are computed day by day with a hybrid model
(probability of a wet day plus amount) fitted to the nearest
observations, using environmental variables such as elevation or
coordinates as predictors. The model can be a generalised linear model
(the original method), a machine-learning algorithm, or a function of
your own. Version 3.0 adds tools for long series: enhanced quality
control of systematic problems and automatic homogenization.

The package was used to build, among others, the SPREAD dataset for
Spain (Serrano-Notivoli et al., 2017) and SC-PREC4SA for South America.
The functions are designed for daily data, but they also work with
monthly and annual values.

## Installation

The stable version is on CRAN:

\
[`install.packages`](https://rdrr.io/r/utils/install.packages.html)`(``"reddPrec"``)`

The development version, with the latest fixes, can be installed from
GitHub:

\
`# install.packages("remotes")`\
`remotes``::``install_github``(``"rsnotivoli/reddPrec"``)`

## Where to start

- [**Get
  started**](https://rsnotivoli.github.io/reddPrec/articles/reddPrec.md):
  the full workflow (quality control, gap filling and gridding) with
  synthetic data that you can run without downloading anything.
- [**How the method
  works**](https://rsnotivoli.github.io/reddPrec/articles/methodology.md):
  the neighbour-based hybrid model and the QC criteria.
- [**Enhanced quality
  control**](https://rsnotivoli.github.io/reddPrec/articles/enhanced-qc.md)
  and
  [**Homogenization**](https://rsnotivoli.github.io/reddPrec/articles/homogenization.md):
  tools for long series.
- [**Learners**](https://rsnotivoli.github.io/reddPrec/articles/learners.md):
  available models, how to compare them and how to write your own.
- [**Working with real
  data**](https://rsnotivoli.github.io/reddPrec/articles/real-data-aemet.md):
  the workflow with AEMET observations for Spain.

## Functions

| Function | What it does |
|----|----|
| [`qcPrec()`](https://rsnotivoli.github.io/reddPrec/reference/qcPrec.md) | Quality control of daily observations with five criteria; returns the cleaned data and the codes of the removed values. |
| [`gapFilling()`](https://rsnotivoli.github.io/reddPrec/reference/gapFilling.md) | Estimates every day and station from its neighbours, fills the gaps and optionally standardises the estimates. |
| [`gridPcp()`](https://rsnotivoli.github.io/reddPrec/reference/gridPcp.md) | Creates daily grids of precipitation and uncertainty (GeoTIFF), with fixed and optional daily-varying predictors. |
| [`learner_glm()`](https://rsnotivoli.github.io/reddPrec/reference/learner_glm.md), [`learner_rf()`](https://rsnotivoli.github.io/reddPrec/reference/learner_rf.md), [`learner_xgboost()`](https://rsnotivoli.github.io/reddPrec/reference/learner_xgboost.md), [`learner_svm()`](https://rsnotivoli.github.io/reddPrec/reference/learner_svm.md), [`learner_nn()`](https://rsnotivoli.github.io/reddPrec/reference/learner_nn.md) | Hybrid models (occurrence + amount) passed to the core functions through `model_fun`. |
| [`eqc_Ts()`](https://rsnotivoli.github.io/reddPrec/reference/eqc_Ts.md) | Runs the four enhanced QC tests on many stations at once. |
| [`eqc_Truncation()`](https://rsnotivoli.github.io/reddPrec/reference/eqc_Truncation.md), [`eqc_SmallGaps()`](https://rsnotivoli.github.io/reddPrec/reference/eqc_SmallGaps.md), [`eqc_WeeklyCycle()`](https://rsnotivoli.github.io/reddPrec/reference/eqc_WeeklyCycle.md), [`eqc_PrecisionRounding()`](https://rsnotivoli.github.io/reddPrec/reference/eqc_PrecisionRounding.md) | Individual tests for truncation, unreported small amounts, weekly cycles and precision or rounding changes (levels 0-2). |
| [`eqc_Plot()`](https://rsnotivoli.github.io/reddPrec/reference/eqc_Plot.md) | Six-panel visual summary of the enhanced QC tests for one series. |
| [`hmg_Ts()`](https://rsnotivoli.github.io/reddPrec/reference/hmg_Ts.md) | Automatic detection and adjustment of breakpoints (relative or absolute approach). |

## Citation

To cite the original package and method:

> Serrano-Notivoli R, de Luis M, Beguería S (2017). An R package for
> daily precipitation climate series reconstruction. *Environmental
> Modelling & Software* 89: 190-195.
> <https://doi.org/10.1016/j.envsoft.2016.11.005>

To cite version 3.0 and its new functions (machine-learning learners,
enhanced quality control and homogenization):

> Huerta A, Brönnimann S, de Luis M, Beguería S, Serrano-Notivoli R
> (2025). Enhancing daily precipitation reconstruction: an improved
> version of the reddPrec R package. *Environmental Modelling &
> Software* 195: 106717. <https://doi.org/10.1016/j.envsoft.2025.106717>
