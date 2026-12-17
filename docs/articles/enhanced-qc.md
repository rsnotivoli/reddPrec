# Enhanced quality control of long series

[`qcPrec()`](https://rsnotivoli.github.io/reddPrec/reference/qcPrec.md)
checks each daily value against its neighbours. Some problems, however,
only become visible when a whole series is examined: a rain gauge that
overflows above a certain amount, an observer who does not record small
amounts or rounds all values to whole millimetres, or a station where
weekend days are systematically dry. The **enhanced quality control**
(EQC) functions, added in reddPrec 3.0, detect these problems following
Hunziker et al. (2017), as implemented in Huerta et al. (2025).

| Function | Problem detected |
|----|----|
| [`eqc_Truncation()`](https://rsnotivoli.github.io/reddPrec/reference/eqc_Truncation.md) | high values cut above a threshold |
| [`eqc_SmallGaps()`](https://rsnotivoli.github.io/reddPrec/reference/eqc_SmallGaps.md) | small amounts (0-5 mm) not reported |
| [`eqc_WeeklyCycle()`](https://rsnotivoli.github.io/reddPrec/reference/eqc_WeeklyCycle.md) | wet-day frequency that changes with the day of the week |
| [`eqc_PrecisionRounding()`](https://rsnotivoli.github.io/reddPrec/reference/eqc_PrecisionRounding.md) | changes in precision or rounding of the values |
| [`eqc_Ts()`](https://rsnotivoli.github.io/reddPrec/reference/eqc_Ts.md) | runs the four tests on many stations at once |
| [`eqc_Plot()`](https://rsnotivoli.github.io/reddPrec/reference/eqc_Plot.md) | visual summary of the four tests for one series |

Each test returns a **level**: 0 (no problem), 1 (possible problem) or 2
(clear problem). The tests do not modify the data: they are meant to
decide which stations to inspect, correct or discard before the
reconstruction.

\
[`library`](https://rdrr.io/r/base/library.html)`(``reddPrec``)`\
[`library`](https://rdrr.io/r/base/library.html)`(`[`xts`](https://joshuaulrich.github.io/xts/)`)`

## Synthetic series with known problems

We simulate 36 years (1980-2015) of daily precipitation for one station
and then create four degraded copies, each with one of the problems.

\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``2024``)`\
`dates`` ``<-`` `[`seq`](https://rdrr.io/r/base/seq.html)`(`[`as.Date`](https://rdrr.io/pkg/zoo/man/yearmon.html)`(``"1980-01-01"``)``, `[`as.Date`](https://rdrr.io/pkg/zoo/man/yearmon.html)`(``"2015-12-31"``)``, by ``=`` ``"day"``)`\
`doy`` ``<-`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(`[`format`](https://rdrr.io/r/base/format.html)`(``dates``, ``"%j"``)``)`\
`p_wet`` ``<-`` ``0.30`` ``+`` ``0.12`` ``*`` `[`cos`](https://rdrr.io/r/base/Trig.html)`(``2`` ``*`` ``pi`` ``*`` ``(``doy`` ``-`` ``15``)`` ``/`` ``365``)``        ``# wetter in winter`\
`good`` ``<-`` `[`ifelse`](https://rdrr.io/r/base/ifelse.html)`(`[`runif`](https://rdrr.io/r/stats/Uniform.html)`(`[`length`](https://rdrr.io/r/base/length.html)`(``dates``)``)`` ``<`` ``p_wet``,`\
`               `[`round`](https://rdrr.io/r/base/Round.html)`(`[`rgamma`](https://rdrr.io/r/stats/GammaDist.html)`(`[`length`](https://rdrr.io/r/base/length.html)`(``dates``)``, shape ``=`` ``0.7``, scale ``=`` ``12``)``, ``1``)``, ``0``)`\
`year`` ``<-`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(`[`format`](https://rdrr.io/r/base/format.html)`(``dates``, ``"%Y"``)``)`\
`wday`` ``<-`` `[`format`](https://rdrr.io/r/base/format.html)`(``dates``, ``"%u"``)``                                   ``# 1 = Monday, 7 = Sunday`\
\
`# 1. truncation: values above 20 mm recorded as 20 mm between 1995 and 2004`\
`truncated`` ``<-`` ``good`\
`truncated``[``year`` `[`%in%`](https://rdrr.io/r/base/match.html)` ``1995``:``2004`` ``&`` ``truncated`` ``>`` ``20``]`` ``<-`` ``20`\
\
`# 2. small gaps: amounts below 2 mm not recorded (set to 0) from 1990 to 2005`\
`smallgaps`` ``<-`` ``good`\
`smallgaps``[``year`` `[`%in%`](https://rdrr.io/r/base/match.html)` ``1990``:``2005`` ``&`` ``smallgaps`` ``>`` ``0`` ``&`` ``smallgaps`` ``<`` ``2``]`` ``<-`` ``0`\
\
`# 3. weekly cycle: Sunday rain added to Monday (observer absent on Sundays)`\
`weekly`` ``<-`` ``good`\
`sun`` ``<-`` `[`which`](https://rdrr.io/r/base/which.html)`(``wday`` ``==`` ``"7"``)``; ``sun`` ``<-`` ``sun``[``sun`` ``<`` `[`length`](https://rdrr.io/r/base/length.html)`(``weekly``)``]`\
`weekly``[``sun`` ``+`` ``1``]`` ``<-`` ``weekly``[``sun`` ``+`` ``1``]`` ``+`` ``weekly``[``sun``]`\
`weekly``[``sun``]`` ``<-`` ``0`\
\
`# 4. precision and rounding: values rounded to whole mm before 1998`\
`rounded`` ``<-`` ``good`\
`rounded``[``year`` ``<`` ``1998``]`` ``<-`` `[`round`](https://rdrr.io/r/base/Round.html)`(``rounded``[``year`` ``<`` ``1998``]``)`\
\
`prec`` ``<-`` `[`xts`](https://rdrr.io/pkg/xts/man/xts.html)`(`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``good``, ``truncated``, ``smallgaps``, ``weekly``, ``rounded``)``, order.by ``=`` ``dates``)`\
[`colnames`](https://rdrr.io/r/base/colnames.html)`(``prec``)`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"ST_good"``, ``"ST_trunc"``, ``"ST_small"``, ``"ST_week"``, ``"ST_round"``)`\
[`head`](https://rdrr.io/r/utils/head.html)`(``prec``)`\
`#>            ST_good ST_trunc ST_small ST_week ST_round`\
`#> 1980-01-01     0.0      0.0      0.0     0.0        0`\
`#> 1980-01-02    16.6     16.6     16.6    16.6       17`\
`#> 1980-01-03     0.0      0.0      0.0     0.0        0`\
`#> 1980-01-04     0.0      0.0      0.0     0.0        0`\
`#> 1980-01-05     0.0      0.0      0.0     0.0        0`\
`#> 1980-01-06     0.0      0.0      0.0     0.0        0`

The EQC functions need **xts** objects: a single column for the
individual tests and
[`eqc_Plot()`](https://rsnotivoli.github.io/reddPrec/reference/eqc_Plot.md),
or one column per station for
[`eqc_Ts()`](https://rsnotivoli.github.io/reddPrec/reference/eqc_Ts.md).

## Visual inspection with `eqc_Plot()`

[`eqc_Plot()`](https://rsnotivoli.github.io/reddPrec/reference/eqc_Plot.md)
draws six panels for one series: the series itself, the truncation line,
the series above 5 mm, the small-gaps counts, the decimal patterns by
year and the wet-day frequency by day of the week.

\
[`eqc_Plot`](https://rsnotivoli.github.io/reddPrec/reference/eqc_Plot.md)`(``prec``[``, ``"ST_good"``]``)`

![eqc_Plot() for the series without
problems.](enhanced-qc_files/figure-html/plot-good-1.png)

eqc_Plot() for the series without problems.

The same plot for the series with rounded values before 1998 shows the
change of decimal pattern (only `.0` values in the first years):

\
[`eqc_Plot`](https://rsnotivoli.github.io/reddPrec/reference/eqc_Plot.md)`(``prec``[``, ``"ST_round"``]``)`

![eqc_Plot() for the series rounded to whole millimetres before
1998.](enhanced-qc_files/figure-html/plot-round-1.png)

eqc_Plot() for the series rounded to whole millimetres before 1998.

## The individual tests

### Truncation

The upper envelope of the series is computed with moving windows
(maximum over 180 and 90 days, then median over 180 days, rounded to
tens of mm). A truncation is suspected when this envelope remains
constant for several years: level 1 for 3-5 years and level 2 for 5
years or more (argument `ths`).

\
[`eqc_Truncation`](https://rsnotivoli.github.io/reddPrec/reference/eqc_Truncation.md)`(``prec``[``, ``"ST_good"``]``)`\
`#> [1] 0`\
[`eqc_Truncation`](https://rsnotivoli.github.io/reddPrec/reference/eqc_Truncation.md)`(``prec``[``, ``"ST_trunc"``]``)`\
`#> [1] 2`

### Small gaps

For each complete year (at least `lmn_yday` days with data, 80% by
default), the number of values in the intervals 0-1, 1-2, 2-3, 3-4 and
4-5 mm is counted. Years with an empty interval point to unreported
small amounts. The level depends on the percentage of such years: 0 if
none, 1 up to 20% and 2 above 20%.

\
[`eqc_SmallGaps`](https://rsnotivoli.github.io/reddPrec/reference/eqc_SmallGaps.md)`(``prec``[``, ``"ST_good"``]``)`\
`#> [1] 0`\
[`eqc_SmallGaps`](https://rsnotivoli.github.io/reddPrec/reference/eqc_SmallGaps.md)`(``prec``[``, ``"ST_small"``]``)`\
`#> [1] 2`

### Weekly cycle

The fraction of wet days (≥ 0.1 mm) is calculated for each day of the
week and compared with the overall fraction through a two-sided binomial
test (95%). The level is 1 when up to two days differ significantly and
2 when more days differ, or when the difference between days exceeds 10
percentage points.

\
[`eqc_WeeklyCycle`](https://rsnotivoli.github.io/reddPrec/reference/eqc_WeeklyCycle.md)`(``prec``[``, ``"ST_good"``]``)`\
`#> [1] 0`\
[`eqc_WeeklyCycle`](https://rsnotivoli.github.io/reddPrec/reference/eqc_WeeklyCycle.md)`(``prec``[``, ``"ST_week"``]``)`\
`#> [1] 2`

### Precision and rounding

For each year, the set of decimals used (`.0` to `.9`) defines a decimal
pattern. The level depends on how dominant the most frequent pattern is:
0 if it covers at least 70% of the years, 1 between 50% and 70%, and 2
below 50%.

\
[`eqc_PrecisionRounding`](https://rsnotivoli.github.io/reddPrec/reference/eqc_PrecisionRounding.md)`(``prec``[``, ``"ST_good"``]``)`\
`#> [1] 0`\
[`eqc_PrecisionRounding`](https://rsnotivoli.github.io/reddPrec/reference/eqc_PrecisionRounding.md)`(``prec``[``, ``"ST_round"``]``)`\
`#> [1] 1`

## Many stations at once: `eqc_Ts()`

[`eqc_Ts()`](https://rsnotivoli.github.io/reddPrec/reference/eqc_Ts.md)
runs the four tests on all columns of an xts matrix, in parallel, and
returns one row per station. The thresholds of each test can be changed
through the lists `ths_trc`, `ths_sgs`, `ths_wcc` and `ths_prp`, which
have the same structure as the `ths` argument of the individual
functions.

\
`sts`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``ID ``=`` `[`colnames`](https://rdrr.io/r/base/colnames.html)`(``prec``)``)`\
`res`` ``<-`` `[`eqc_Ts`](https://rsnotivoli.github.io/reddPrec/reference/eqc_Ts.md)`(``prec ``=`` ``prec``, sts ``=`` ``sts``, ncpu ``=`` ``2``)`\
`res`\
`#>         ID Truncation Small_Gaps Weekly_Cycle Precision_Rounding`\
`#> 1  ST_good          0          0            0                  0`\
`#> 2 ST_trunc          2          0            0                  0`\
`#> 3 ST_small          0          2            0                  0`\
`#> 4  ST_week          0          0            2                  0`\
`#> 5 ST_round          1          2            0                  1`

\
`m`` ``<-`` `[`as.matrix`](https://rdrr.io/r/base/matrix.html)`(``res``[``, ``-``1``]``)``; `[`rownames`](https://rdrr.io/r/base/colnames.html)`(``m``)`` ``<-`` ``res``$``ID`\
`op`` ``<-`` `[`par`](https://rdrr.io/r/graphics/par.html)`(``mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``7``, ``1``, ``6``)``, xpd ``=`` ``NA``)`\
[`image`](https://rdrr.io/r/graphics/image.html)`(``1``:`[`ncol`](https://rdrr.io/r/base/nrow.html)`(``m``)``, ``1``:`[`nrow`](https://rdrr.io/r/base/nrow.html)`(``m``)``, `[`t`](https://rdrr.io/r/base/t.html)`(``m``)``, col ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"#d5ecd4"``, ``"#f9d79a"``, ``"#e8846f"``)``,`\
`      breaks ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``-``0.5``, ``0.5``, ``1.5``, ``2.5``)``, axes ``=`` ``FALSE``, xlab ``=`` ``""``, ylab ``=`` ``""``)`\
[`axis`](https://rdrr.io/r/graphics/axis.html)`(``1``, at ``=`` ``1``:`[`ncol`](https://rdrr.io/r/base/nrow.html)`(``m``)``, labels ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"Truncation"``, ``"Small gaps"``, ``"Weekly cycle"``, ``"Precision /\nrounding"``)``,`\
`     tick ``=`` ``FALSE``, cex.axis ``=`` ``0.8``, padj ``=`` ``0.5``)`\
[`axis`](https://rdrr.io/r/graphics/axis.html)`(``2``, at ``=`` ``1``:`[`nrow`](https://rdrr.io/r/base/nrow.html)`(``m``)``, labels ``=`` `[`rownames`](https://rdrr.io/r/base/colnames.html)`(``m``)``, las ``=`` ``1``, tick ``=`` ``FALSE``)`\
[`text`](https://rdrr.io/r/graphics/text.html)`(`[`rep`](https://rdrr.io/r/base/rep.html)`(``1``:`[`ncol`](https://rdrr.io/r/base/nrow.html)`(``m``)``, each ``=`` `[`nrow`](https://rdrr.io/r/base/nrow.html)`(``m``)``)``, `[`rep`](https://rdrr.io/r/base/rep.html)`(``1``:`[`nrow`](https://rdrr.io/r/base/nrow.html)`(``m``)``, `[`ncol`](https://rdrr.io/r/base/nrow.html)`(``m``)``)``, ``m``)`\
[`legend`](https://rdrr.io/r/graphics/legend.html)`(`[`ncol`](https://rdrr.io/r/base/nrow.html)`(``m``)`` ``+`` ``0.6``, `[`nrow`](https://rdrr.io/r/base/nrow.html)`(``m``)``, fill ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"#d5ecd4"``, ``"#f9d79a"``, ``"#e8846f"``)``,`\
`       legend ``=`` `[`paste`](https://rdrr.io/r/base/paste.html)`(``"level"``, ``0``:``2``)``, bty ``=`` ``"n"``, border ``=`` ``NA``)`

![Levels of the four tests for each synthetic
station.](enhanced-qc_files/figure-html/eqc-ts-plot-1.png)

Levels of the four tests for each synthetic station.

\
[`par`](https://rdrr.io/r/graphics/par.html)`(``op``)`

The series without problems gets level 0 in all tests, and each degraded
copy is flagged by the test that corresponds to its problem. The tests
are not independent, though: rounding to whole millimetres also leaves
the 0-1, 1-2… mm intervals empty, so `ST_round` is flagged by the
small-gaps test too, and its smoother upper envelope gives a level 1 in
the truncation test. When a station gets several flags,
[`eqc_Plot()`](https://rsnotivoli.github.io/reddPrec/reference/eqc_Plot.md)
helps to identify the underlying cause before deciding whether to
correct, cut or discard the series.

## References

- Hunziker S, Gubler S, Calle J, et al. (2017). Identifying,
  attributing, and overcoming common data quality issues of manned
  station observations. *International Journal of Climatology* 37:
  4131-4145. <https://doi.org/10.1002/joc.5037>
- Huerta A, Brönnimann S, de Luis M, Beguería S, Serrano-Notivoli R
  (2025). Enhancing daily precipitation reconstruction: an improved
  version of the reddPrec R package. *Environmental Modelling &
  Software* 195: 106717. <https://doi.org/10.1016/j.envsoft.2025.106717>
