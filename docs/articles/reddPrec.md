# Get started: the full workflow

**reddPrec** reconstructs daily precipitation series in three steps:

1.  **Quality control** of the raw observations
    ([`qcPrec()`](https://rsnotivoli.github.io/reddPrec/reference/qcPrec.md));
2.  **Gap filling** of the missing values
    ([`gapFilling()`](https://rsnotivoli.github.io/reddPrec/reference/gapFilling.md));
3.  **Gridding** of the reconstructed series
    ([`gridPcp()`](https://rsnotivoli.github.io/reddPrec/reference/gridPcp.md)).

Each step can be used on its own. This tutorial runs the whole sequence
on a small **synthetic** dataset, so it works on any computer without
downloading data or requesting API keys. Because the data are simulated,
we know the true values and can check what each step does. The same
workflow with real AEMET observations is in [Working with real
data](https://rsnotivoli.github.io/reddPrec/articles/real-data-aemet.md),
and the method is explained in [How the method
works](https://rsnotivoli.github.io/reddPrec/articles/methodology.md).

\
[`library`](https://rdrr.io/r/base/library.html)`(``reddPrec``)`\
[`library`](https://rdrr.io/r/base/library.html)`(`[`terra`](https://rspatial.org/)`)`

## Building a synthetic dataset

### A terrain and its predictors

We create a 0.05° grid over a fictitious region (4° × 3°) with two
mountain ranges. Elevation, longitude and latitude will be the
predictors of the models, both at the stations and on the grid. Any
other variable (distance to the coast, topographic indices, reanalysis
fields…) can be added as an extra layer.

\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``123``)`\
`dem`` ``<-`` `[`rast`](https://rdrr.io/pkg/terra/man/rast.html)`(``xmin ``=`` ``-``2``, xmax ``=`` ``2``, ymin ``=`` ``40``, ymax ``=`` ``43``, res ``=`` ``0.05``,`\
`            crs ``=`` ``"EPSG:4326"``)`\
`xy`` ``<-`` `[`crds`](https://rdrr.io/pkg/terra/man/crds.html)`(``dem``)`\
[`values`](https://rdrr.io/pkg/terra/man/values.html)`(``dem``)`` ``<-`` `[`pmax`](https://rdrr.io/r/base/Extremes.html)`(``0``,`\
`  ``2200`` ``*`` `[`exp`](https://rdrr.io/r/base/Log.html)`(``-``(``(``xy``[``, ``1``]`` ``+`` ``0.8``)``^``2`` ``/`` ``0.25`` ``+`` ``(``xy``[``, ``2``]`` ``-`` ``42.3``)``^``2`` ``/`` ``0.12``)``)`` ``+`\
`  ``1400`` ``*`` `[`exp`](https://rdrr.io/r/base/Log.html)`(``-``(``(``xy``[``, ``1``]`` ``-`` ``1.0``)``^``2`` ``/`` ``0.50`` ``+`` ``(``xy``[``, ``2``]`` ``-`` ``41.0``)``^``2`` ``/`` ``0.20``)``)`` ``+`\
`  ``150`` ``*`` ``(``43`` ``-`` ``xy``[``, ``2``]``)`` ``+`` `[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(`[`nrow`](https://rdrr.io/pkg/terra/man/dimensions.html)`(``xy``)``, ``0``, ``15``)``)`\
\
`grid`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``dem``, `[`init`](https://rdrr.io/pkg/terra/man/init.html)`(``dem``, ``"x"``)``, `[`init`](https://rdrr.io/pkg/terra/man/init.html)`(``dem``, ``"y"``)``)`\
[`names`](https://rdrr.io/pkg/terra/man/names.html)`(``grid``)`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"alt"``, ``"lon"``, ``"lat"``)`\
`grid`\
`#> class       : SpatRaster`\
`#> size        : 60, 80, 3  (nrow, ncol, nlyr)`\
`#> resolution  : 0.05, 0.05  (x, y)`\
`#> extent      : -2, 2, 40, 43  (xmin, xmax, ymin, ymax)`\
`#> coord. ref. : lon/lat WGS 84 (EPSG:4326)`\
`#> source(s)   : memory`\
`#> names       :         alt,    lon,    lat`\
`#> min values  :           0, -1.975, 40.025`\
`#> max values  : 2299.905355,  1.975, 42.975`

### Stations

We place 50 stations at random. The `sts` data.frame needs a unique `ID`
column; **every other column is used as a predictor**, so it must
contain the same variables (with the same names) as the layers of
`grid`.

\
`sts`` ``<-`` `[`spatSample`](https://rdrr.io/pkg/terra/man/sample.html)`(``grid``, ``50``, method ``=`` ``"random"``, na.rm ``=`` ``TRUE``)`\
`sts`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``ID ``=`` `[`sprintf`](https://rdrr.io/r/base/sprintf.html)`(``"ST%02d"``, ``1``:``50``)``, ``sts``)`\
`sts``$``alt`` ``<-`` `[`round`](https://rdrr.io/pkg/terra/man/math-generics.html)`(``sts``$``alt``)`\
[`head`](https://rdrr.io/pkg/terra/man/headtail.html)`(``sts``)`\
`#>     ID  alt    lon    lat`\
`#> 1 ST01  313 -1.325 40.775`\
`#> 2 ST02 1841 -0.775 42.125`\
`#> 3 ST03  426  0.975 41.625`\
`#> 4 ST04  432 -0.525 40.125`\
`#> 5 ST05  455  0.625 40.175`\
`#> 6 ST06  403 -1.525 40.425`

### Daily precipitation

Precipitation is simulated for 90 days (January to March 2024). Each day
has a large-scale random field (a few random waves) that controls where
it rains and a storm intensity shared by all stations; occurrence and
amounts increase with elevation and towards the north, and a small local
noise is added.

\
`dates`` ``<-`` `[`seq`](https://rdrr.io/r/base/seq.html)`(`[`as.Date`](https://rdrr.io/pkg/zoo/man/yearmon.html)`(``"2024-01-01"``)``, by ``=`` ``"day"``, length.out ``=`` ``90``)`\
\
`simulate_day`` ``<-`` ``function``(``lon``, ``lat``, ``alt``)`` ``{`\
`  ``f`` ``<-`` `[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``1``, ``0.3``, ``1``)`\
`  ``for`` ``(``k`` ``in`` ``1``:``3``)`` ``{`\
`    ``f`` ``<-`` ``f`` ``+`` `[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``1``, ``0``, ``0.6``)`` ``*`\
`      `[`cos`](https://rdrr.io/r/base/Trig.html)`(`[`runif`](https://rdrr.io/r/stats/Uniform.html)`(``1``, ``0.5``, ``2``)`` ``*`` ``lon`` ``+`` `[`runif`](https://rdrr.io/r/stats/Uniform.html)`(``1``, ``0.5``, ``2``)`` ``*`` ``lat`` ``+`` `[`runif`](https://rdrr.io/r/stats/Uniform.html)`(``1``, ``0``, ``2`` ``*`` ``pi``)``)`\
`  ``}`\
`  ``occurrence`` ``<-`` ``f`` ``+`` ``0.0006`` ``*`` ``alt`` ``-`` ``0.15`` ``*`` ``(``lat`` ``-`` ``40``)`` ``+`` `[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(`[`length`](https://rdrr.io/r/base/length.html)`(``lon``)``, ``0``, ``0.15``)`\
`  ``intensity`` ``<-`` `[`rgamma`](https://rdrr.io/r/stats/GammaDist.html)`(``1``, shape ``=`` ``1.5``, rate ``=`` ``0.5``)`\
`  ``amount`` ``<-`` ``intensity`` ``*`` `[`exp`](https://rdrr.io/r/base/Log.html)`(``0.4`` ``*`` ``f`` ``+`` ``0.0004`` ``*`` ``alt`` ``+`` `[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(`[`length`](https://rdrr.io/r/base/length.html)`(``lon``)``, ``0``, ``0.25``)``)`\
`  `[`round`](https://rdrr.io/pkg/terra/man/math-generics.html)`(`[`ifelse`](https://rdrr.io/r/base/ifelse.html)`(``occurrence`` ``>`` ``0.9``, ``amount``, ``0``)``, ``1``)`\
`}`\
\
`truth`` ``<-`` `[`t`](https://rdrr.io/pkg/terra/man/transpose.html)`(`[`replicate`](https://rdrr.io/r/base/lapply.html)`(`[`length`](https://rdrr.io/r/base/length.html)`(``dates``)``, ``simulate_day``(``sts``$``lon``, ``sts``$``lat``, ``sts``$``alt``)``)``)`\
[`colnames`](https://rdrr.io/r/base/colnames.html)`(``truth``)`` ``<-`` ``sts``$``ID`\
[`dim`](https://rdrr.io/r/base/dim.html)`(``truth``)``    ``# days x stations`\
`#> [1] 90 50`

The precipitation data must be a **matrix with one row per day and one
column per station**, with column names matching `sts$ID`.

### Adding errors and gaps

Real series contain errors and missing values. We introduce three types
of errors (eight of each) and remove about 5% of the data at random,
plus two long gaps.

\
`obs`` ``<-`` ``truth`\
`pick`` ``<-`` ``function``(``cond``, ``n``)`` ``{`` ``w`` ``<-`` `[`which`](https://rdrr.io/r/base/which.html)`(``cond``, arr.ind ``=`` ``TRUE``)``; ``w``[`[`sample`](https://rdrr.io/r/base/sample.html)`(`[`nrow`](https://rdrr.io/pkg/terra/man/dimensions.html)`(``w``)``, ``n``)``, ``]`` ``}`\
\
`e1`` ``<-`` ``pick``(``obs`` ``==`` ``0``, ``8``)``;               ``obs``[``e1``]`` ``<-`` `[`round`](https://rdrr.io/pkg/terra/man/math-generics.html)`(`[`runif`](https://rdrr.io/r/stats/Uniform.html)`(``8``, ``40``, ``120``)``, ``1``)`` ``# spurious rain on dry days`\
`e2`` ``<-`` ``pick``(``obs`` ``>`` ``8``, ``8``)``;                ``obs``[``e2``]`` ``<-`` ``0``                          ``# false zeros`\
`e3`` ``<-`` ``pick``(``obs`` ``>`` ``2`` ``&`` ``obs`` ``<`` ``15``, ``8``)``;     ``obs``[``e3``]`` ``<-`` ``obs``[``e3``]`` ``*`` ``10``               ``# decimal-point errors`\
\
`obs``[`[`sample`](https://rdrr.io/r/base/sample.html)`(`[`length`](https://rdrr.io/r/base/length.html)`(``obs``)``, `[`round`](https://rdrr.io/pkg/terra/man/math-generics.html)`(``0.05`` ``*`` `[`length`](https://rdrr.io/r/base/length.html)`(``obs``)``)``)``]`` ``<-`` ``NA`\
`obs``[``30``:``70``, ``"ST05"``]`` ``<-`` ``NA`\
`obs``[``50``:``85``, ``"ST17"``]`` ``<-`` ``NA`\
\
`errors`` ``<-`` `[`rbind`](https://rdrr.io/r/base/cbind.html)`(`[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``e1``, type ``=`` ``"spurious rain"``)``,`\
`                `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``e2``, type ``=`` ``"false zero"``)``,`\
`                `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``e3``, type ``=`` ``"x10 value"``)``)`\
[`round`](https://rdrr.io/pkg/terra/man/math-generics.html)`(``100`` ``*`` `[`mean`](https://rdrr.io/pkg/terra/man/summarize-generics.html)`(`[`is.na`](https://rdrr.io/r/base/NA.html)`(``obs``)``)``, ``1``)``   ``# % missing`\
`#> [1] 6.7`

\
`cols_dem`` ``<-`` `[`colorRampPalette`](https://rdrr.io/r/grDevices/colorRamp.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``"#e8f1e4"``, ``"#b9d6a8"``, ``"#7fae74"``, ``"#8c7a5b"``, ``"#f4f1ec"``)``)``(``50``)`\
[`layout`](https://rdrr.io/r/graphics/layout.html)`(`[`matrix`](https://rdrr.io/r/base/matrix.html)`(``1``:``2``, ``1``)``, widths ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1.15``, ``1``)``)`\
[`par`](https://rdrr.io/r/graphics/par.html)`(``mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``3``, ``3``, ``2``, ``4``)``)`\
[`plot`](https://rdrr.io/pkg/terra/man/plot.html)`(``dem``, col ``=`` ``cols_dem``, main ``=`` ``"Elevation (m) and stations"``, mar ``=`` ``NA``)`\
[`points`](https://rdrr.io/pkg/terra/man/lines.html)`(``sts``$``lon``, ``sts``$``lat``, pch ``=`` ``21``, bg ``=`` ``"#2a6fa8"``, col ``=`` ``"white"``,`\
`       cex ``=`` ``0.5`` ``+`` ``1.5`` ``*`` `[`colSums`](https://rdrr.io/pkg/terra/man/rowSums.html)`(``truth``)`` ``/`` `[`max`](https://rdrr.io/r/base/Extremes.html)`(`[`colSums`](https://rdrr.io/pkg/terra/man/rowSums.html)`(``truth``)``)``)`\
[`text`](https://rdrr.io/pkg/terra/man/text.html)`(``sts``$``lon``[``5``]``, ``sts``$``lat``[``5``]``, ``"ST05"``, pos ``=`` ``3``, cex ``=`` ``0.8``, font ``=`` ``2``)`\
[`par`](https://rdrr.io/r/graphics/par.html)`(``mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``3``, ``4``, ``2``, ``1``)``)`\
[`plot`](https://rdrr.io/pkg/terra/man/plot.html)`(``dates``, ``obs``[``, ``"ST05"``]``, type ``=`` ``"h"``, col ``=`` ``"#2a6fa8"``, lwd ``=`` ``2``, las ``=`` ``1``,`\
`     xlab ``=`` ``""``, ylab ``=`` ``"Precipitation (mm)"``, main ``=`` ``"ST05 (observed, with a gap)"``)`

![Synthetic terrain, stations (circle size proportional to the total
precipitation of the period) and the series of one
station.](reddPrec_files/figure-html/map-stations-1.png)

Synthetic terrain, stations (circle size proportional to the total
precipitation of the period) and the series of one station.

## Quality control

[`qcPrec()`](https://rsnotivoli.github.io/reddPrec/reference/qcPrec.md)
compares each observation with an estimate computed from its nearest
neighbours on the same day, and removes those that meet any of five
criteria (see the table in [How the method
works](https://rsnotivoli.github.io/reddPrec/articles/methodology.html#quality-control-qcprec)).
The main arguments are:

- `neibs`: number of neighbours used for each estimate. It must be at
  least twice the number of predictors (here 3 predictors, so at least
  6).
- `thres`: maximum search radius in km (`NA` = no limit).
- `qc`: criteria to apply, `"all"` or a vector such as `c("1", "3")`.
- `qc3`, `qc4`, `qc5`: thresholds of criteria 3 to 5.
- `model_fun`: the model used for the estimates (see
  [Learners](https://rsnotivoli.github.io/reddPrec/articles/learners.md)).
- `ncpu`: number of cores for parallel computing.

This step takes a few minutes with two cores.

\
`qcdata`` ``<-`` `[`qcPrec`](https://rsnotivoli.github.io/reddPrec/reference/qcPrec.md)`(``prec ``=`` ``obs``, sts ``=`` ``sts``, model_fun ``=`` ``learner_glm``,`\
`                 crs ``=`` ``"EPSG:4326"``, coords ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"lon"``, ``"lat"``)``,`\
`                 coords_as_preds ``=`` ``TRUE``, neibs ``=`` ``10``, thres ``=`` ``NA``,`\
`                 qc ``=`` ``"all"``, qc3 ``=`` ``10``, qc4 ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.99``, ``5``)``,`\
`                 qc5 ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.01``, ``0.1``, ``5``)``, ncpu ``=`` ``2``)`

The result is a list with two matrices of the same size as the input:

- `cleaned`: the observations after removing the suspect values;
- `codes`: the reason for each removal (1 to 5), `NA` for values kept.

\
[`table`](https://rdrr.io/r/base/table.html)`(``qcdata``$``codes``, useNA ``=`` ``"no"``)`\
`#> `\
`#>   1   2   3   4   5 `\
`#> 118  28 100  19   9`\
\
`# were the errors we introduced detected?`\
`errors``$``code`` ``<-`` ``qcdata``$``codes``[`[`as.matrix`](https://rdrr.io/pkg/terra/man/coerce.html)`(``errors``[``, ``1``:``2``]``)``]`\
[`table`](https://rdrr.io/r/base/table.html)`(``errors``$``type``, detected ``=`` ``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``errors``$``code``)``)`\
`#>                detected`\
`#>                 FALSE TRUE`\
`#>   false zero        2    6`\
`#>   spurious rain     1    7`\
`#>   x10 value         1    7`

\
`codes`` ``<-`` ``qcdata``$``codes`\
`pal_qc`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"1"`` ``=`` ``"#e67e22"``, ``"2"`` ``=`` ``"#8e44ad"``, ``"3"`` ``=`` ``"#c0392b"``, ``"4"`` ``=`` ``"#16a085"``, ``"5"`` ``=`` ``"#2c3e50"``)`\
[`par`](https://rdrr.io/r/graphics/par.html)`(``mfrow ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``2``)``, mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``4``, ``2``, ``1``)``)`\
[`plot`](https://rdrr.io/pkg/terra/man/plot.html)`(``truth``, ``obs``, pch ``=`` ``16``, cex ``=`` ``0.4``, col ``=`` ``"grey70"``, las ``=`` ``1``,`\
`     xlab ``=`` ``"True value (mm)"``, ylab ``=`` ``"Observed value (mm)"``, main ``=`` ``"Flagged observations"``)`\
`f`` ``<-`` `[`which`](https://rdrr.io/r/base/which.html)`(``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``codes``)``)`\
[`points`](https://rdrr.io/pkg/terra/man/lines.html)`(``truth``[``f``]``, ``obs``[``f``]``, pch ``=`` ``21``, bg ``=`` ``pal_qc``[`[`as.character`](https://rdrr.io/r/base/character.html)`(``codes``[``f``]``)``]``, col ``=`` ``"white"``, cex ``=`` ``1.2``)`\
[`legend`](https://rdrr.io/r/graphics/legend.html)`(``"bottomright"``, bty ``=`` ``"n"``, pt.bg ``=`` ``pal_qc``, pch ``=`` ``21``, col ``=`` ``"white"``,`\
`       legend ``=`` `[`paste`](https://rdrr.io/r/base/paste.html)`(``"code"``, `[`names`](https://rdrr.io/pkg/terra/man/names.html)`(``pal_qc``)``)``, cex ``=`` ``0.8``)`\
`nflags`` ``<-`` `[`table`](https://rdrr.io/r/base/table.html)`(`[`factor`](https://rdrr.io/r/base/factor.html)`(``codes``, levels ``=`` ``1``:``5``)``)`\
[`barplot`](https://rdrr.io/pkg/terra/man/barplot.html)`(``nflags``, col ``=`` ``pal_qc``, border ``=`` ``NA``, las ``=`` ``1``, ylim ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``1.15`` ``*`` `[`max`](https://rdrr.io/r/base/Extremes.html)`(``nflags``)``)``,`\
`        names.arg ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"value"``, ``"zero"``, ``"outlier"``, ``"wet"``, ``"dry"``)``, cex.names ``=`` ``0.8``,`\
`        xlab ``=`` ``"QC code"``, ylab ``=`` ``"Number of values"``, main ``=`` ``"Flags per QC code"``)`

![Left: observed values against the true (simulated) values; flagged
observations are coloured by QC code. Right: number of flags per
code.](reddPrec_files/figure-html/qc-plot-1.png)

Left: observed values against the true (simulated) values; flagged
observations are coloured by QC code. Right: number of flags per code.

Some correct observations are also flagged, mostly at the edges of rain
areas (a wet station whose neighbours are all dry, code 1) and as
outliers (code 3) where the neighbours cannot reproduce the observed
value. The thresholds control this trade-off: a larger `qc3` removes
fewer values. The removed values become gaps that are filled in the next
step.

## Gap filling

[`gapFilling()`](https://rsnotivoli.github.io/reddPrec/reference/gapFilling.md)
estimates a value for **every station and every day**, using the same
neighbour-based model. For observed days the estimate is computed
without the station’s own value (leave-one-out), so it doubles as a
validation of the method.

\
`gf`` ``<-`` `[`gapFilling`](https://rsnotivoli.github.io/reddPrec/reference/gapFilling.md)`(``prec ``=`` ``qcdata``$``cleaned``, sts ``=`` ``sts``, model_fun ``=`` ``learner_glm``,`\
`                 dates ``=`` ``dates``, stmethod ``=`` ``"ratio"``, window ``=`` ``15``,`\
`                 thres ``=`` ``NA``, neibs ``=`` ``10``, coords ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"lon"``, ``"lat"``)``,`\
`                 crs ``=`` ``"EPSG:4326"``, coords_as_preds ``=`` ``TRUE``, ncpu ``=`` ``2``)`\
[`head`](https://rdrr.io/pkg/terra/man/headtail.html)`(``gf``)`\
`#>         date   ID obs wd_pred raw_pred mod_pred st_pred err neibs`\
`#> 1 2024-01-01 ST01   0       0        0        0       0   0    NA`\
`#> 2 2024-01-01 ST02   0       0        0        0       0   0    NA`\
`#> 3 2024-01-01 ST03   0       0        0        0       0   0    NA`\
`#> 4 2024-01-01 ST04   0       0        0        0       0   0    NA`\
`#> 5 2024-01-01 ST05   0       0        0        0       0   0    NA`\
`#> 6 2024-01-01 ST06   0       0        0        0       0   0    NA`

The output is a data.frame with one row per day and station:

| Column | Content |
|----|----|
| `date`, `ID` | day and station |
| `obs` | observation after QC (`NA` if missing or removed) |
| `wd_pred` | probability of wet day (0 to 1) |
| `raw_pred` | predicted amount, from the regression model |
| `mod_pred` | final prediction: 0 if `wd_pred` ≤ 0.5, otherwise `raw_pred` |
| `st_pred` | `mod_pred` standardised against the observations (`stmethod`) |
| `err` | standard error of the prediction, in mm |
| `neibs` | number of neighbours used |

With `stmethod = "ratio"`, the predictions of each station are rescaled
so that, within a moving `window` of days, their total matches the
observed total. With `"quant"`, a quantile mapping is used instead. Use
`stmethod = NULL` to skip this step (for monthly or annual data, for
example); `st_pred` is then `NA`.

\
`v`` ``<-`` ``gf``[``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``gf``$``obs``)``, ``]`\
[`par`](https://rdrr.io/r/graphics/par.html)`(``mfrow ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``2``)``, mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``4``, ``2``, ``1``)``)`\
[`plot`](https://rdrr.io/pkg/terra/man/plot.html)`(``v``$``obs``, ``v``$``mod_pred``, pch ``=`` ``16``, cex ``=`` ``0.4``, col ``=`` `[`adjustcolor`](https://rdrr.io/r/grDevices/adjustcolor.html)`(``"#2a6fa8"``, ``0.4``)``,`\
`     asp ``=`` ``1``, las ``=`` ``1``, xlab ``=`` ``"Observed (mm)"``, ylab ``=`` ``"Predicted, mod_pred (mm)"``,`\
`     main ``=`` `[`sprintf`](https://rdrr.io/r/base/sprintf.html)`(``"Daily values, r = %.2f"``, `[`cor`](https://rdrr.io/r/stats/cor.html)`(``v``$``obs``, ``v``$``mod_pred``)``)``)`\
[`abline`](https://rdrr.io/r/graphics/abline.html)`(``0``, ``1``, col ``=`` ``"#c0392b"``)`\
\
`s`` ``<-`` ``gf``[``gf``$``ID`` ``==`` ``"ST05"``, ``]`\
`gap`` ``<-`` `[`is.na`](https://rdrr.io/r/base/NA.html)`(``obs``[``, ``"ST05"``]``)`\
[`plot`](https://rdrr.io/pkg/terra/man/plot.html)`(``dates``, ``truth``[``, ``"ST05"``]``, type ``=`` ``"h"``, lwd ``=`` ``3``, col ``=`` ``"grey80"``, las ``=`` ``1``,`\
`     xlab ``=`` ``""``, ylab ``=`` ``"Precipitation (mm)"``, main ``=`` ``"ST05: filling the gap"``)`\
[`lines`](https://rdrr.io/pkg/terra/man/lines.html)`(``dates``[``gap``]``, ``s``$``mod_pred``[``gap``]``, type ``=`` ``"h"``, lwd ``=`` ``1.5``, col ``=`` ``"#2a6fa8"``)`\
[`points`](https://rdrr.io/pkg/terra/man/lines.html)`(``dates``[``gap``]``, ``s``$``mod_pred``[``gap``]``, pch ``=`` ``16``, cex ``=`` ``0.5``, col ``=`` ``"#2a6fa8"``)`\
[`legend`](https://rdrr.io/r/graphics/legend.html)`(``"topright"``, bty ``=`` ``"n"``, lwd ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``3``, ``1.5``)``, col ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"grey80"``, ``"#2a6fa8"``)``,`\
`       legend ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"True value"``, ``"Estimate (gap)"``)``, cex ``=`` ``0.8``)`

![Leave-one-out validation on observed days (left) and reconstruction of
the long gap of ST05, compared with the true values that were removed
(right).](reddPrec_files/figure-html/gapfill-validation-1.png)

Leave-one-out validation on observed days (left) and reconstruction of
the long gap of ST05, compared with the true values that were removed
(right).

A serially complete series is built by keeping the observations and
using an estimate (here `mod_pred`) only where they are missing:

\
`filled`` ``<-`` `[`ifelse`](https://rdrr.io/r/base/ifelse.html)`(`[`is.na`](https://rdrr.io/r/base/NA.html)`(``gf``$``obs``)``, ``gf``$``mod_pred``, ``gf``$``obs``)`\
`rec`` ``<-`` ``reshape2``::`[`dcast`](https://rdrr.io/pkg/reshape2/man/cast.html)`(`[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``date ``=`` ``gf``$``date``, ID ``=`` ``gf``$``ID``, val ``=`` ``filled``)``,`\
`                       ``date`` ``~`` ``ID``, value.var ``=`` ``"val"``)`\
`rec`` ``<-`` `[`as.matrix`](https://rdrr.io/pkg/terra/man/coerce.html)`(``rec``[``, ``sts``$``ID``]``)`\
[`sum`](https://rdrr.io/r/base/sum.html)`(`[`is.na`](https://rdrr.io/r/base/NA.html)`(``rec``)``)`\
`#> [1] 0`

Which estimate to use (`mod_pred` or `st_pred`) is your choice. The
standardisation corrects biases at each station, but with short series
or dry windows it can produce unrealistic values, so check both.

## Gridding

[`gridPcp()`](https://rsnotivoli.github.io/reddPrec/reference/gridPcp.md)
applies the same model to each cell of `grid`. It needs:

- `prec`: the precipitation matrix (days × stations), or a numeric
  vector when gridding a single day;
- `grid`: a `SpatRaster` with one layer per predictor, named as the
  predictor columns of `sts`;
- `dates`: the dates to grid, one per row of `prec`.

For each day it writes two GeoTIFF files in the working directory: the
estimates in `pred/` and the standard errors in `err/` (or
`pred_<dir_name>/` and `err_<dir_name>/` if `dir_name` is given).
Nothing is returned in R.

Using reconstructed (serially complete) series is recommended: the
neighbours of each cell are then the same every day, which avoids
artificial changes in the grid when stations appear or disappear. Here
we grid the two wettest days of the period.

\
`wettest`` ``<-`` `[`order`](https://rdrr.io/r/base/order.html)`(`[`rowMeans`](https://rdrr.io/pkg/terra/man/rowSums.html)`(``rec``)``, decreasing ``=`` ``TRUE``)``[``1``:``2``]`\
[`gridPcp`](https://rsnotivoli.github.io/reddPrec/reference/gridPcp.md)`(``prec ``=`` ``rec``[``wettest``, ``]``, grid ``=`` ``grid``, dyncovars ``=`` ``NULL``, sts ``=`` ``sts``,`\
`        model_fun ``=`` ``learner_glm``, dates ``=`` ``dates``[``wettest``]``, ncpu ``=`` ``2``,`\
`        thres ``=`` ``NA``, neibs ``=`` ``10``, coords ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"lon"``, ``"lat"``)``,`\
`        crs ``=`` ``"EPSG:4326"``, coords_as_preds ``=`` ``TRUE``)`\
\
[`list.files`](https://rdrr.io/r/base/list.files.html)`(``"pred"``)`\
`#> [1] "20240116.tif" "20240220.tif"`

\
`brks`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``0.1``, ``1``, ``2``, ``3``, ``5``, ``10``, ``15``, ``20``, ``25``, ``30``, ``40``, ``50``, ``60``, ``80``, ``100``, ``150``, ``300``)`\
`cols`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"#ffffff"``, ``"#ffd576"``, ``"#ffe685"``, ``"#fff0b0"``, ``"#fffecf"``, ``"#b2fdad"``,`\
`          ``"#a2eda6"``, ``"#61cf87"``, ``"#00c56a"``, ``"#b2f1fe"``, ``"#72f0fe"``, ``"#1cdefe"``,`\
`          ``"#31c3fe"``, ``"#6e90fe"``, ``"#b77dff"``, ``"#ca8eff"``, ``"#f4a1f3"``)`\
`pcol`` ``<-`` ``function``(``v``)`` ``cols``[`[`findInterval`](https://rdrr.io/r/base/findInterval.html)`(``v``, ``brks``, all.inside ``=`` ``TRUE``)``]`\
[`par`](https://rdrr.io/r/graphics/par.html)`(``mfrow ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``2``, ``2``)``)`\
`for`` ``(``d`` ``in`` `[`sort`](https://rdrr.io/pkg/terra/man/sort.html)`(``wettest``)``)`` ``{`\
`  ``f`` ``<-`` `[`gsub`](https://rdrr.io/r/base/grep.html)`(``"-"``, ``""``, ``dates``[``d``]``)`\
`  ``p`` ``<-`` `[`rast`](https://rdrr.io/pkg/terra/man/rast.html)`(`[`file.path`](https://rdrr.io/r/base/file.path.html)`(``"pred"``, `[`paste0`](https://rdrr.io/r/base/paste.html)`(``f``, ``".tif"``)``)``)`\
`  `[`plot`](https://rdrr.io/pkg/terra/man/plot.html)`(``p``, breaks ``=`` ``brks``, col ``=`` ``cols``, main ``=`` `[`paste`](https://rdrr.io/r/base/paste.html)`(``dates``[``d``]``, ``"precipitation (mm)"``)``,`\
`       plg ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``cex ``=`` ``0.6``)``, mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``2``, ``2``, ``2``, ``4.5``)``)`\
`  `[`points`](https://rdrr.io/pkg/terra/man/lines.html)`(``sts``$``lon``, ``sts``$``lat``, pch ``=`` ``21``, bg ``=`` ``pcol``(``rec``[``d``, ``]``)``, col ``=`` ``"black"``, cex ``=`` ``1``)`\
`}`\
`for`` ``(``d`` ``in`` `[`sort`](https://rdrr.io/pkg/terra/man/sort.html)`(``wettest``)``)`` ``{`\
`  ``f`` ``<-`` `[`gsub`](https://rdrr.io/r/base/grep.html)`(``"-"``, ``""``, ``dates``[``d``]``)`\
`  ``e`` ``<-`` `[`rast`](https://rdrr.io/pkg/terra/man/rast.html)`(`[`file.path`](https://rdrr.io/r/base/file.path.html)`(``"err"``, `[`paste0`](https://rdrr.io/r/base/paste.html)`(``f``, ``".tif"``)``)``)`\
`  `[`plot`](https://rdrr.io/pkg/terra/man/plot.html)`(``e``, col ``=`` `[`hcl.colors`](https://rdrr.io/r/grDevices/palettes.html)`(``30``, ``"YlOrBr"``, rev ``=`` ``TRUE``)``,`\
`       main ``=`` `[`paste`](https://rdrr.io/r/base/paste.html)`(``dates``[``d``]``, ``"standard error (mm)"``)``, mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``2``, ``2``, ``2``, ``4.5``)``)`\
`  `[`points`](https://rdrr.io/pkg/terra/man/lines.html)`(``sts``$``lon``, ``sts``$``lat``, pch ``=`` ``3``, cex ``=`` ``0.5``)`\
`}`

![Gridded precipitation (top) and its uncertainty (bottom) for the two
wettest days. Circles are the station values used as
input.](reddPrec_files/figure-html/grid-maps-1.png)

Gridded precipitation (top) and its uncertainty (bottom) for the two
wettest days. Circles are the station values used as input.

### Daily-varying predictors

Besides the fixed predictors in `grid`, `dyncovars` accepts a
`SpatRasterDataset` (built with
[`terra::sds()`](https://rdrr.io/pkg/terra/man/sds.html)) with variables
that change every day, such as reanalysis fields. Each variable must
have one layer per date to grid. For each day,
[`gridPcp()`](https://rsnotivoli.github.io/reddPrec/reference/gridPcp.md)
takes the layer of that day, extracts its values at the stations and
adds it to the predictors.

\
`# one layer per day for each dynamic variable (here random fields, as an example)`\
`v1`` ``<-`` `[`rep`](https://rdrr.io/r/base/rep.html)`(``dem``, ``2``)``; `[`values`](https://rdrr.io/pkg/terra/man/values.html)`(``v1``)`` ``<-`` `[`runif`](https://rdrr.io/r/stats/Uniform.html)`(`[`ncell`](https://rdrr.io/pkg/terra/man/dimensions.html)`(``v1``)`` ``*`` ``2``)`\
`v2`` ``<-`` ``v1`` ``*`` ``0.5`\
[`names`](https://rdrr.io/pkg/terra/man/names.html)`(``v1``)`` ``<-`` `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"dynvar1.day_"``, ``1``:``2``)``   ``# avoid blank spaces in names`\
[`names`](https://rdrr.io/pkg/terra/man/names.html)`(``v2``)`` ``<-`` `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"dynvar2.day_"``, ``1``:``2``)`\
`dyn`` ``<-`` `[`sds`](https://rdrr.io/pkg/terra/man/sds.html)`(``v1``, ``v2``)`\
\
[`gridPcp`](https://rsnotivoli.github.io/reddPrec/reference/gridPcp.md)`(``prec ``=`` ``rec``[``wettest``, ``]``, grid ``=`` ``grid``, dyncovars ``=`` ``dyn``, sts ``=`` ``sts``,`\
`        model_fun ``=`` ``learner_glm``, dates ``=`` ``dates``[``wettest``]``, ncpu ``=`` ``2``,`\
`        thres ``=`` ``NA``, neibs ``=`` ``10``, coords ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"lon"``, ``"lat"``)``,`\
`        crs ``=`` ``"EPSG:4326"``, coords_as_preds ``=`` ``TRUE``, dir_name ``=`` ``"dyn"``)`

Remember that `neibs` must be at least twice the total number of
predictors, fixed and dynamic.

## Practical tips

- **Computing time** grows with the number of days, stations, neighbours
  and grid cells. All three functions are parallelised by day (`ncpu`);
  the gridding is parallelised by cell within each day.
- **Neighbours and predictors.** With *p* predictors, `neibs` must be at
  least 2*p*. More neighbours give more stable models but smoother
  estimates.
- **Search radius.** `thres` (km) avoids using distant stations in dense
  networks. If fewer than `neibs` stations fall within the radius, the
  value is not estimated.
- **Other timescales.** The functions also work with monthly or annual
  data; in
  [`gapFilling()`](https://rsnotivoli.github.io/reddPrec/reference/gapFilling.md)
  use `stmethod = NULL`.
- **Long series.** Before reconstructing long series, the [enhanced
  quality
  control](https://rsnotivoli.github.io/reddPrec/articles/enhanced-qc.md)
  and
  [homogenization](https://rsnotivoli.github.io/reddPrec/articles/homogenization.md)
  tools help to detect station-level problems.
