# Package index

## Core workflow

The three steps of the reconstruction. Each one can be run on its own.

- [`qcPrec()`](https://rsnotivoli.github.io/reddPrec/reference/qcPrec.md)
  : Quality Control of daily precipitation observations
- [`gapFilling()`](https://rsnotivoli.github.io/reddPrec/reference/gapFilling.md)
  : Estimating new values in original missing values data series of
  daily precipitation
- [`gridPcp()`](https://rsnotivoli.github.io/reddPrec/reference/gridPcp.md)
  : Gridded dataset creation

## Learners

Hybrid models (wet/dry classification + amount regression) passed to the
core functions through the `model_fun` argument.

- [`learner_glm()`](https://rsnotivoli.github.io/reddPrec/reference/learner_glm.md)
  : Function of the generalized linear model (glm)
- [`learner_nn()`](https://rsnotivoli.github.io/reddPrec/reference/learner_nn.md)
  : Function of the neural network model (nn)
- [`learner_rf()`](https://rsnotivoli.github.io/reddPrec/reference/learner_rf.md)
  : Function of the random forest model (rf)
- [`learner_svm()`](https://rsnotivoli.github.io/reddPrec/reference/learner_svm.md)
  : Function of the support vector machine model (svm)
- [`learner_xgboost()`](https://rsnotivoli.github.io/reddPrec/reference/learner_xgboost.md)
  : Function of the eXtreme Gradient Boosting model (xgboost)

## Enhanced quality control

Station-level tests for systematic problems in long daily series
(truncation, small gaps, weekly cycles, precision and rounding).

- [`eqc_Ts()`](https://rsnotivoli.github.io/reddPrec/reference/eqc_Ts.md)
  : Automatic enhanced quality control for daily precipitation time
  series
- [`eqc_Truncation()`](https://rsnotivoli.github.io/reddPrec/reference/eqc_Truncation.md)
  : Truncation level of daily precipitation
- [`eqc_SmallGaps()`](https://rsnotivoli.github.io/reddPrec/reference/eqc_SmallGaps.md)
  : Small gaps level of daily precipitation
- [`eqc_WeeklyCycle()`](https://rsnotivoli.github.io/reddPrec/reference/eqc_WeeklyCycle.md)
  : Weekly cycle level of daily precipitation
- [`eqc_PrecisionRounding()`](https://rsnotivoli.github.io/reddPrec/reference/eqc_PrecisionRounding.md)
  : Precision and rounding patterns of daily precipitation
- [`eqc_Plot()`](https://rsnotivoli.github.io/reddPrec/reference/eqc_Plot.md)
  : Enhanced quality control plots for daily precipitation

## Homogenization

- [`hmg_Ts()`](https://rsnotivoli.github.io/reddPrec/reference/hmg_Ts.md)
  : Homogenization of daily precipitation time series
