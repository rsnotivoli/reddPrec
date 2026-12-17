# How the method works

This page summarises the method behind the three core functions. Full
details are in Serrano-Notivoli et al. (2017a, 2017b) and, for version
3.0, in Huerta et al. (2025).

## One idea behind all the steps: a local reference value

Quality control, gap filling and gridding all rest on the same
operation. For a target location (a station on a given day, or a grid
cell), reddPrec estimates a **reference value** using only the
observations of that day at the `neibs` nearest stations. The estimate
is computed independently for each day and each target, so there is no
assumption of temporal stationarity and no need for long overlapping
series.

The steps for one target and one day are:

1.  **Neighbour selection.** The `neibs` closest stations with data that
    day are selected using great-circle distances. If `thres` is set,
    only stations within `thres` km are considered; when fewer than
    `neibs` are available, the target is not estimated.
2.  **Trivial cases.** If all neighbours are dry the estimate is 0. If
    all neighbours report the same value, the estimate is that value.
3.  **Hybrid model.** Otherwise a two-part model is fitted to the
    neighbours, using the columns of `sts` (and the coordinates, if
    `coords_as_preds = TRUE`) as predictors:
    - a **classification** model gives the probability of a wet day
      (`wd_pred`);
    - a **regression** model gives the amount (`raw_pred`). Amounts are
      rescaled to 0-1 using the range of the neighbours, slightly
      widened by the interquartile spread, and transformed back after
      prediction.
4.  **Combination.** If the wet probability is 0.5 or lower the final
    estimate (`mod_pred`) is 0; otherwise it is the predicted amount.
5.  **Uncertainty.** The standard error of the regression (`err`), in
    the original units, quantifies the uncertainty of the estimate.

The model in step 3 is supplied by the `model_fun` argument. The
original method uses generalised linear models (`learner_glm`: binomial
for occurrence, quasibinomial for the rescaled amount), and version 3.0
added random forests, gradient boosting, support vector machines and
neural networks. See
[Learners](https://rsnotivoli.github.io/reddPrec/articles/learners.md).

Because the model is fitted to very few points, the number of neighbours
must be at least twice the number of predictors. All functions stop with
an error otherwise.

![Neighbour selection for one target station (red): its 10 nearest
stations with data (blue) are used to fit the model; other stations
(grey) are ignored that
day.](methodology_files/figure-html/neighbours-1.png)

Neighbour selection for one target station (red): its 10 nearest
stations with data (blue) are used to fit the model; other stations
(grey) are ignored that day.

## Quality control (`qcPrec`)

For each day, every observation is compared with the reference value
computed from its neighbours (the observation itself is left out). An
observation is removed when it meets one of five criteria:

| Code | Name | Condition |
|:--:|----|----|
| 1 | Suspect value | observation \> 0 while all neighbours are 0 |
| 2 | Suspect zero | observation = 0 while all neighbours are \> 0 |
| 3 | Suspect outlier | observation is more than `qc3` times higher or lower than the estimate (0.1 is added to both to avoid divisions by zero) |
| 4 | Suspect wet | observation = 0, wet probability \> `qc4[1]` and estimate \> `qc4[2]` |
| 5 | Suspect dry | observation \> `qc5[3]`, wet probability \< `qc5[1]` and estimate \< `qc5[2]` |

The process is iterative. After each pass the flagged values are removed
and the day is checked again with the cleaned data, until no new suspect
values appear. A final pass compares every original observation against
the cleaned neighbours, which produces the returned `codes`.

## Gap filling (`gapFilling`)

A reference value is computed for every station and every day, including
the days with observations. This gives two things at once: estimates for
the missing values, and a leave-one-out prediction for the observed
values that can be used to validate the reconstruction.

The predictions can then be **standardised** against the observations of
the same station (`stmethod`), within a moving window of `window` days
centred on each calendar day and pooled across years:

- `"ratio"` multiplies the predictions by the ratio between the observed
  and predicted totals of that window;
- `"quant"` applies an empirical quantile mapping (package qmap).

Standardisation corrects systematic biases of the estimates at a
station, but it needs enough paired data. With short series or very dry
windows it can produce unrealistic values, so `mod_pred` (no
standardisation) is often the safer choice.

## Gridding (`gridPcp`)

The same estimation is applied to every cell of the predictor raster
`grid`. The candidate is the cell, the neighbours are the stations with
data that day, and the predictors are the raster values at the cell.
Each day produces two GeoTIFF files, the estimate (`pred/`) and its
standard error (`err/`). Daily-varying predictors (for example,
reanalysis fields) can be supplied with `dyncovars`.

Using **serially complete** series (output of `gapFilling`) as input is
recommended: the set of neighbours of each cell then stays the same
every day, which avoids artificial inhomogeneities in the grid.

## Enhanced quality control and homogenization

Version 3.0 added two station-level procedures for long series,
developed for the SC-PREC4SA dataset and described in Huerta et
al. (2025):

- **Enhanced QC** (`eqc_*`) looks for systematic problems that daily
  checks cannot see, following Hunziker et al. (2017): truncation of
  high values, missing small amounts, weekly cycles and inconsistent
  precision or rounding. Each test returns a level from 0 (no problem)
  to 2 (severe). See [Enhanced quality
  control](https://rsnotivoli.github.io/reddPrec/articles/enhanced-qc.md).
- **Homogenization** (`hmg_Ts`) detects breakpoints with five tests on
  annual and seasonal indices, using neighbouring series when possible
  (relative approach) and the series alone otherwise (absolute
  approach), and corrects them with quantile matching. See
  [Homogenization](https://rsnotivoli.github.io/reddPrec/articles/homogenization.md).

## References

- Serrano-Notivoli R, de Luis M, Beguería S (2017a). An R package for
  daily precipitation climate series reconstruction. *Environmental
  Modelling & Software* 89: 190-195.
  <https://doi.org/10.1016/j.envsoft.2016.11.005>
- Serrano-Notivoli R, Beguería S, Saz MÁ, Longares LA, de Luis M
  (2017b). SPREAD: a high-resolution daily gridded precipitation dataset
  for Spain, an extreme events frequency and intensity overview. *Earth
  System Science Data* 9: 721-738.
  <https://doi.org/10.5194/essd-9-721-2017>
- Huerta A, Brönnimann S, de Luis M, Beguería S, Serrano-Notivoli R
  (2025). Enhancing daily precipitation reconstruction: an improved
  version of the reddPrec R package. *Environmental Modelling &
  Software* 195: 106717. <https://doi.org/10.1016/j.envsoft.2025.106717>
- Hunziker S, Gubler S, Calle J, et al. (2017). Identifying,
  attributing, and overcoming common data quality issues of manned
  station observations. *International Journal of Climatology* 37:
  4131-4145. <https://doi.org/10.1002/joc.5037>
- Squintu AA, van der Schrier G, Brugnara Y, Klein Tank A (2019).
  Homogenization of daily temperature series in the European Climate
  Assessment & Dataset. *International Journal of Climatology* 39:
  1243-1261.
