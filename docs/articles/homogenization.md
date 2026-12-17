# Homogenization

Changes in the instruments, the location or the surroundings of a
station introduce artificial shifts (breakpoints) in its series.
[`hmg_Ts()`](https://rsnotivoli.github.io/reddPrec/reference/hmg_Ts.md),
added in reddPrec 3.0, detects and corrects them automatically, without
metadata, following the procedure described in Huerta et al. (2025).

\
[`library`](https://rdrr.io/r/base/library.html)`(``reddPrec``)`\
[`library`](https://rdrr.io/r/base/library.html)`(`[`xts`](https://joshuaulrich.github.io/xts/)`)`

## How `hmg_Ts()` works

For each station (the *target*):

1.  **Neighbours.** Up to `neibs_max` nearest stations within `thres`
    (in **metres**) are selected, and only those whose annual totals
    correlate with the target above `cor_neibs` are kept.
2.  **Relative or absolute approach.** If more than `neibs_min`
    neighbours remain, the tests are applied to the difference series
    between the target and each neighbour (relative approach). Otherwise
    the target series is tested alone (absolute approach), which is less
    powerful and acts as a backup.
3.  **Detection.** Five breakpoint tests (Student, Mann-Whitney,
    Buishand R, Pettitt and SNHT) are applied to six annual indices:
    total precipitation and number of wet days, for the whole year,
    April-September and October-March. With `cleaning = TRUE`, trend and
    lag-1 autocorrelation are removed first (Lund et al., 2023). A break
    year is accepted when at least `perc_break`% of the significant
    tests (p \< 0.05) agree on it, with a tolerance of ±1 year.
4.  **Adjustment.** The data before the break are corrected with an
    adapted quantile-matching method (Squintu et al., 2019), applied in
    moving windows of `window_c` days on the transformed wet-day values.
    Only values above `wet_day` are adjusted. The data after the break
    are taken as correct.
5.  **Limiting the adjustment.** To avoid unrealistic extremes, the
    difference between the cube roots of the adjusted and raw values is
    limited to `apply_qc`, for values above `mm_apply_qc`.

The input must be an **xts matrix without missing values** (for example,
the output of
[`gapFilling()`](https://rsnotivoli.github.io/reddPrec/reference/gapFilling.md)),
and `sts` must contain the columns `ID`, `LON` and `LAT` (upper case,
decimal degrees).

## A synthetic network with one inhomogeneous station

We simulate 36 years of daily precipitation for 12 nearby stations that
share a common regional signal, and introduce a break in `ST01`: before
1996 its gauge caught 25% less precipitation.

\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``99``)`\
`dates`` ``<-`` `[`seq`](https://rdrr.io/r/base/seq.html)`(`[`as.Date`](https://rdrr.io/pkg/zoo/man/yearmon.html)`(``"1980-01-01"``)``, `[`as.Date`](https://rdrr.io/pkg/zoo/man/yearmon.html)`(``"2015-12-31"``)``, by ``=`` ``"day"``)`\
`n`` ``<-`` `[`length`](https://rdrr.io/r/base/length.html)`(``dates``)``; ``nst`` ``<-`` ``12`\
`sts`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``ID ``=`` `[`sprintf`](https://rdrr.io/r/base/sprintf.html)`(``"ST%02d"``, ``1``:``nst``)``,`\
`                  LON ``=`` `[`round`](https://rdrr.io/r/base/Round.html)`(`[`runif`](https://rdrr.io/r/stats/Uniform.html)`(``nst``, ``-``1``, ``0``)``, ``3``)``,`\
`                  LAT ``=`` `[`round`](https://rdrr.io/r/base/Round.html)`(`[`runif`](https://rdrr.io/r/stats/Uniform.html)`(``nst``, ``41``, ``42``)``, ``3``)``)`\
\
`regional`` ``<-`` `[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``n``)``                                  ``# common daily signal`\
`amount`` ``<-`` `[`rgamma`](https://rdrr.io/r/stats/GammaDist.html)`(``n``, shape ``=`` ``0.8``, scale ``=`` ``10``)``          ``# common storm size`\
`truth`` ``<-`` `[`sapply`](https://rdrr.io/r/base/lapply.html)`(``1``:``nst``, ``function``(``i``)`` ``{`\
`  ``wet`` ``<-`` ``0.9`` ``*`` ``regional`` ``+`` ``0.3`` ``*`` `[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``n``)`` ``>`` ``0.6`\
`  `[`round`](https://rdrr.io/r/base/Round.html)`(`[`ifelse`](https://rdrr.io/r/base/ifelse.html)`(``wet``, ``amount`` ``*`` `[`exp`](https://rdrr.io/r/base/Log.html)`(`[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``n``, ``0``, ``0.25``)``)``, ``0``)``, ``1``)`\
`}``)`\
[`colnames`](https://rdrr.io/r/base/colnames.html)`(``truth``)`` ``<-`` ``sts``$``ID`\
\
`prec`` ``<-`` ``truth`\
`year`` ``<-`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(`[`format`](https://rdrr.io/r/base/format.html)`(``dates``, ``"%Y"``)``)`\
`prec``[``year`` ``<`` ``1996``, ``"ST01"``]`` ``<-`` `[`round`](https://rdrr.io/r/base/Round.html)`(``prec``[``year`` ``<`` ``1996``, ``"ST01"``]`` ``*`` ``0.75``, ``1``)`\
`prec`` ``<-`` `[`xts`](https://rdrr.io/pkg/xts/man/xts.html)`(``prec``, order.by ``=`` ``dates``)`

## Running the homogenization

We first run
[`hmg_Ts()`](https://rsnotivoli.github.io/reddPrec/reference/hmg_Ts.md)
with the default parameters.

\
`hmg0`` ``<-`` `[`hmg_Ts`](https://rsnotivoli.github.io/reddPrec/reference/hmg_Ts.md)`(``prec ``=`` ``prec``, sts ``=`` ``sts``, neibs_max ``=`` ``8``, neibs_min ``=`` ``3``,`\
`               thres ``=`` ``1e+6``, cor_neibs ``=`` ``0.5``, cleaning ``=`` ``FALSE``,`\
`               perc_break ``=`` ``7``, wet_day ``=`` ``0``, window_c ``=`` ``15``,`\
`               apply_qc ``=`` ``1``, mm_apply_qc ``=`` ``0``, ncpu ``=`` ``2``)`\
[`names`](https://rdrr.io/r/base/names.html)`(``hmg0``)`\
`#> [1] "adj_data" "det_data"`

The result is a list with:

- `adj_data`: xts matrix with the homogenized series, same dimensions as
  the input;
- `det_data`: data.frame with the year of the break found for each
  station (`NA` if none) and the number of neighbours used (0 means that
  the absolute approach was applied).

\
`hmg0``$``det_data`\
`#>    year_of_break n_stations   ID`\
`#> 1           1996          8 ST01`\
`#> 2           1995          8 ST02`\
`#> 3           1997          8 ST03`\
`#> 4             NA          8 ST04`\
`#> 5           1997          8 ST05`\
`#> 6           1992          8 ST06`\
`#> 7           1991          8 ST07`\
`#> 8           1996          8 ST08`\
`#> 9           1996          8 ST09`\
`#> 10          1995          8 ST10`\
`#> 11          1996          8 ST11`\
`#> 12          1993          8 ST12`

The break of `ST01` is found in the right year, but several other
stations are also flagged around 1996. In the relative approach each
station is compared with its neighbours, and the difference series with
`ST01` carries the break of `ST01`. With `perc_break = 7`, agreement
among a small fraction of the significant tests is enough to accept a
break. Requiring more agreement between tests solves it:

\
`hmg`` ``<-`` `[`hmg_Ts`](https://rsnotivoli.github.io/reddPrec/reference/hmg_Ts.md)`(``prec ``=`` ``prec``, sts ``=`` ``sts``, neibs_max ``=`` ``8``, neibs_min ``=`` ``3``,`\
`              thres ``=`` ``1e+6``, cor_neibs ``=`` ``0.5``, cleaning ``=`` ``FALSE``,`\
`              perc_break ``=`` ``25``, wet_day ``=`` ``0``, window_c ``=`` ``15``,`\
`              apply_qc ``=`` ``1``, mm_apply_qc ``=`` ``0``, ncpu ``=`` ``2``)`\
`hmg``$``det_data`\
`#>    year_of_break n_stations   ID`\
`#> 1           1996          8 ST01`\
`#> 2             NA          8 ST02`\
`#> 3             NA          8 ST03`\
`#> 4             NA          8 ST04`\
`#> 5             NA          8 ST05`\
`#> 6             NA          8 ST06`\
`#> 7             NA          8 ST07`\
`#> 8             NA          8 ST08`\
`#> 9             NA          8 ST09`\
`#> 10            NA          8 ST10`\
`#> 11            NA          8 ST11`\
`#> 12            NA          8 ST12`

Now only `ST01` is adjusted. A good value of `perc_break` depends on the
density of the network and on the number of neighbours, so it is worth
checking the detected breaks (and, when available, the station metadata)
before using the adjusted series.

\
`annual`` ``<-`` ``function``(``x``)`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(`[`apply.yearly`](https://rdrr.io/pkg/xts/man/apply.monthly.html)`(``x``, ``sum``)``)`\
`others`` ``<-`` `[`rowMeans`](https://rdrr.io/r/base/colSums.html)`(`[`sapply`](https://rdrr.io/r/base/lapply.html)`(``2``:``nst``, ``function``(``i``)`` ``annual``(``prec``[``, ``i``]``)``)``)`\
`yrs`` ``<-`` ``1980``:``2015`\
`r_raw`` ``<-`` ``annual``(``prec``[``, ``"ST01"``]``)`` ``/`` ``others`\
`r_hmg`` ``<-`` ``annual``(``hmg``$``adj_data``[``, ``"ST01"``]``)`` ``/`` ``others`\
`r_true`` ``<-`` ``annual``(`[`xts`](https://rdrr.io/pkg/xts/man/xts.html)`(``truth``[``, ``"ST01"``]``, ``dates``)``)`` ``/`` ``others`\
`op`` ``<-`` `[`par`](https://rdrr.io/r/graphics/par.html)`(``mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``4.5``, ``1``, ``1``)``)`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``yrs``, ``r_raw``, type ``=`` ``"b"``, pch ``=`` ``16``, col ``=`` ``"grey60"``, las ``=`` ``1``,`\
`     ylim ``=`` `[`range`](https://rdrr.io/r/base/range.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``r_raw``, ``r_hmg``, ``r_true``)``)``, xlab ``=`` ``""``,`\
`     ylab ``=`` ``"ST01 / mean of other stations"``)`\
[`lines`](https://rdrr.io/r/graphics/lines.html)`(``yrs``, ``r_true``, lty ``=`` ``2``, col ``=`` ``"black"``)`\
[`lines`](https://rdrr.io/r/graphics/lines.html)`(``yrs``, ``r_hmg``, type ``=`` ``"b"``, pch ``=`` ``16``, col ``=`` ``"#2a6fa8"``)`\
[`abline`](https://rdrr.io/r/graphics/abline.html)`(``v ``=`` ``1995.5``, col ``=`` ``"#c0392b"``, lty ``=`` ``3``)`\
[`legend`](https://rdrr.io/r/graphics/legend.html)`(``"bottomright"``, bty ``=`` ``"n"``, lty ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``1``, ``2``)``, pch ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``16``, ``16``, ``NA``)``,`\
`       col ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"grey60"``, ``"#2a6fa8"``, ``"black"``)``,`\
`       legend ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"Raw"``, ``"Homogenized"``, ``"True"``)``)`

![Ratio between the annual totals of ST01 and the mean of the other
stations: raw series with the artificial break (grey), homogenized
series (blue) and true series
(dashed).](homogenization_files/figure-html/annual-1.png)

Ratio between the annual totals of ST01 and the mean of the other
stations: raw series with the artificial break (grey), homogenized
series (blue) and true series (dashed).

\
[`par`](https://rdrr.io/r/graphics/par.html)`(``op``)`

## Choosing the parameters

- `thres` is a distance in **metres** (the default, `1e+6`, is 1000 km),
  unlike the `thres` of the core functions, which is in km.
- `neibs_min` sets the switch between relative and absolute approaches.
  Raising it makes the procedure fall back to the absolute test more
  often.
- `perc_break` controls how many significant tests must agree. Low
  values detect more breaks, including false ones propagated from
  inhomogeneous neighbours, as shown above.
- `apply_qc = NA` disables the limit on the adjustment.

## References

- Huerta A, Brönnimann S, de Luis M, Beguería S, Serrano-Notivoli R
  (2025). Enhancing daily precipitation reconstruction: an improved
  version of the reddPrec R package. *Environmental Modelling &
  Software* 195: 106717. <https://doi.org/10.1016/j.envsoft.2025.106717>
- Lund RB, Beaulieu C, Killick R, Lu Q, Shi X (2023). Good practices and
  common pitfalls in climate time series changepoint techniques: a
  review. *Journal of Climate* 36: 8041-8057.
- Squintu AA, van der Schrier G, Brugnara Y, Klein Tank A (2019).
  Homogenization of daily temperature series in the European Climate
  Assessment & Dataset. *International Journal of Climatology* 39:
  1243-1261.
