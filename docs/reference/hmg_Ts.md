# Homogenization of daily precipitation time series

The function applies the homogenization procedure (detection and
adjustment) for daily precipitation based on Huerta et al. (2024).

## Usage

``` r
hmg_Ts(
  prec,
  sts,
  neibs_max = 8,
  neibs_min = 3,
  thres = 1e+06,
  cor_neibs = 0.5,
  cleaning = FALSE,
  perc_break = 7,
  wet_day = 0,
  window_c = 15,
  apply_qc = 1,
  mm_apply_qc = 0,
  ncpu = 2
)
```

## Arguments

- prec:

  xts matrix containing the daily precipitation data (quality-controlled
  and gap-filled: missing values are not allowed). Each column
  represents one station. The names of columns must coincide with the
  names of the stations.

- sts:

  data.frame. A column "ID" (unique ID of stations), "LON" (decimal
  degree), and "LAT" (decimal degree) are required.

- neibs_max:

  integer. Number of maximum nearest neighbors to use. NA or Null value
  uses the whole number of stations

- neibs_min:

  integer. Number of minimum nearest neighbors to use. This value
  represent the option to use the absolute or relative approach on the
  homogenization.

- thres:

  numeric. Maximum radius (in metres, unlike the other functions of the
  package) where neighboring stations will be searched. NA or NULL value
  uses the whole spatial domain. Default is 1e+6 (1000 km).

- cor_neibs:

  numeric. Minimum value of temporal correlation to define nearest
  neighbors.

- cleaning:

  logical. Set to FALSE as default. TRUE if the time series should be
  cleaned (trends and autocorrelation removed) before the detection
  test, as in Lund et al. (2023).

- perc_break:

  numeric. Value that define the percentage of time series that are
  statistically significant in the detection test in order to define a
  break point (year).

- wet_day:

  numeric. Value that define if the adjustment should be only performed
  on wet day (\> 0 mm). Negative value mean that the adjustment will be
  also applied on zeros.

- window_c:

  integer. Window size of the application of the quantile matching
  adjustment.

- apply_qc:

  numeric. Maximum threshold (cubic difference) in which the adjusted
  data be considered corrected. Set to 1 as default. If the difference
  of the root cubic between the adjusted and raw data is above 1, the
  adjusted value will be corrected to be not above (or below) 1.

- mm_apply_qc:

  numeric. Precipitation threshold in which apply_qc would be applied.
  Set to 0 as default, meaning that only the adjustment will be on wet
  days (\> 0 mm)

- ncpu:

  number of processor cores used to parallel computing.

## Value

A list with two elements:

- adj_data:

  xts matrix with the homogenized series (same dimensions as "prec").

- det_data:

  data.frame with the detection results for each station: year of the
  break (NA if none was found), number of nearby stations used in the
  relative approach (0 means that the absolute approach was used) and
  ID.

## Details

The homogenization procedure uses an automatic algorithm for both
detection and adjustment without metadata information. In addition,
relative and absolute approaches are combined for situations in which
relative homogenization can not be performed. The absolute test, which
has a lower power of detection than the relative tests, is thus intended
as a backup test for when a relative test is hardly possible. To ensure
high confidence in breakpoint detection, a combination of different
statistical tests and intercomparison of their results was used. Five
univariate breakpoint tests were applied: Student's, Mann-Whitney,
Buishand-R, Pettit, and the Standard Normal Homogeneity Test. Depending
on the availability of nearby stations for a target time series:
relative and absolute. For the relative approach, the algorithm searches
for up to neibs_max well-correlated (\> cor_neibs) nearby stations
within a three radius. Later, the five tests are applied to difference
series (target minus nearby) created with three different temporal
aggregations. Finally, the breakpoint is set to a certain year if it is
found in at least perc_break (%) of the number of difference time series
that are significant (p-value \< 0.05), using a tolerance of +/- 1 year.
The absolute approach is used if the algorithm detects fewer than
neibs_min nearby stations or none at all. In the adjustment, it was
adapted to the quantile-matching technique outlined in Squintu et al.
(2018). It should be mentioned that this algorithm was created for
temperature data; therefore, we made some changes to be used for
precipitation. Dry values (wet_day parameter) cannot be corrected, and
wet values were transformed twice (square root and log) before the
algorithm execution to force a normal distribution. Based on this
consideration, the correction was applied in two ways: relative and
absolute. For the relative approach, the adjustment factor was computed
using the target and nearby time series of the detection stage. It is
assumed that the data after the break is correct; thus, the correction
is backward. For the absolute case, the adjustment factor was computed
using the target time series. This can be seen as an application of
quantile mapping as there are no nearby stations. Adjustment of daily
precipitation can influence the extreme tails. Therefore, adjusted
values can be set to not exceed a limit (apply_qc - difference of the
root cubic) with the raw data. The apply_qc can be applied to all
precipitation values or above a specific threshold: mm_apply_qc. This
procedure still keeps the extreme adjustment while preventing the
creation of extremely excessive values. The output of the function is a
list that contains: the detection results and the adjusted time series
for each station.

## References

Huerta, A., Serrano-Notivoli, R., & Brönnimann, S. (2024). SC-PREC4SA: A
serially complete daily precipitation dataset for South America.
https://doi.org/10.31223/X57D8R

Lund, R. B., Beaulieu, C., Killick, R., Lu, Q., & Shi, X. (2023). Good
practices and common pitfalls in climate time series changepoint
techniques: A review. Journal of Climate, 36(23), 8041-8057.

Squintu, A. A., van der Schrier, G., Brugnara, Y., & Klein Tank, A.
(2018). Homogenization of daily ECA&D temperature series. International
journal of climatology, 39(3), 1243-1261.

## Examples

``` r
if (FALSE) { # \dontrun{
set.seed(99)
dates <- seq(as.Date("1980-01-01"), as.Date("2015-12-31"), by = "day")
n <- length(dates)
sts <- data.frame(ID = paste0("sts_", 1:10),
                  LON = runif(10, -1, 0), LAT = runif(10, 41, 42))
regional <- rnorm(n)
amount <- rgamma(n, shape = 0.8, scale = 10)
prec <- sapply(1:10, function(i) {
  wet <- 0.9 * regional + 0.3 * rnorm(n) > 0.6
  round(ifelse(wet, amount * exp(rnorm(n, 0, 0.25)), 0), 1)
})
colnames(prec) <- sts$ID
# artificial break: 25% less precipitation before 1996 in sts_1
prec[dates < as.Date("1996-01-01"), 1] <- prec[dates < as.Date("1996-01-01"), 1] * 0.75
prec <- xts::xts(prec, dates)
hmg <- hmg_Ts(prec = prec, sts = sts, perc_break = 25, ncpu = 2)
hmg$det_data
} # }
```
