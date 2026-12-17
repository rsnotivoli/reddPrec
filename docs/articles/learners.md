# Learners: models and custom functions

All estimates in reddPrec (in
[`qcPrec()`](https://rsnotivoli.github.io/reddPrec/reference/qcPrec.md),
[`gapFilling()`](https://rsnotivoli.github.io/reddPrec/reference/gapFilling.md)
and
[`gridPcp()`](https://rsnotivoli.github.io/reddPrec/reference/gridPcp.md))
come from a **learner**: a function that fits a hybrid model to the
neighbouring observations of one day and predicts the target location.
The learner is chosen with the `model_fun` argument.

\
[`library`](https://rdrr.io/r/base/library.html)`(``reddPrec``)`\
[`library`](https://rdrr.io/r/base/library.html)`(`[`terra`](https://rspatial.org/)`)`

## Available learners

| Learner | Model | Package | Reference |
|----|----|----|----|
| `learner_glm` (default) | Generalised linear models: binomial (occurrence) and quasibinomial (amount) | stats | Serrano-Notivoli et al. (2017) |
| `learner_rf` | Random forest (classification and regression) | randomForest | Huerta et al. (2025) |
| `learner_xgboost` | Extreme gradient boosting (5 rounds) | xgboost | Huerta et al. (2025) |
| `learner_svm` | Support vector machines, radial kernel (C-classification and nu-regression) | e1071 | Huerta et al. (2025) |
| `learner_nn` | Neural network, two hidden layers (4 and 2 neurons) | neuralnet | Huerta et al. (2025) |

All of them share the same structure:

- **Arguments**: `ref` (the neighbours, with their predictors and the
  precipitation in a column called `val`), `can` (the target location
  with its predictors) and `covars` (names of the predictors).
- **Occurrence**: `val` is converted to 0/1 and a classification model
  gives the probability of a wet day.
- **Amount**: `val` is rescaled to 0-1 using the range of the
  neighbours, slightly extended by the interquartile spread, and a
  regression model predicts the rescaled amount, which is transformed
  back.
- **Output**: a numeric vector of length 3: wet-day probability, amount
  and standard error of the amount (both in the original units).

The core functions handle all the special cases (no data, all neighbours
dry, all neighbours with the same value…) before calling the learner, so
a learner only needs to deal with the normal case.

## Calling a learner directly

Learners are not meant to be used on their own, but calling one directly
shows what it does. Here 30 neighbours with three predictors are used to
predict a target point:

\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``123``)`\
`nb`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``lon ``=`` `[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``30``, ``0``, ``1``)``, lat ``=`` `[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``30``, ``40``, ``1``)``,`\
`                 alt ``=`` `[`runif`](https://rdrr.io/r/stats/Uniform.html)`(``30``, ``0``, ``1500``)``)`\
`nb``$``val`` ``<-`` `[`ifelse`](https://rdrr.io/r/base/ifelse.html)`(``nb``$``alt`` ``+`` `[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``30``, ``0``, ``400``)`` ``>`` ``600``, `[`round`](https://rdrr.io/pkg/terra/man/math-generics.html)`(``0.02`` ``*`` ``nb``$``alt`` ``+`` `[`rexp`](https://rdrr.io/r/stats/Exponential.html)`(``30``, ``0.2``)``, ``1``)``, ``0``)`\
\
`target`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``lon ``=`` ``0``, lat ``=`` ``40``, alt ``=`` ``1200``)`\
`out`` ``<-`` `[`learner_glm`](https://rsnotivoli.github.io/reddPrec/reference/learner_glm.md)`(``ref ``=`` ``nb``, can ``=`` ``target``, covars ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"lon"``, ``"lat"``, ``"alt"``)``)`\
[`setNames`](https://rdrr.io/r/stats/setNames.html)`(`[`round`](https://rdrr.io/pkg/terra/man/math-generics.html)`(``out``, ``2``)``, `[`c`](https://rdrr.io/r/base/c.html)`(``"wet_prob"``, ``"amount"``, ``"error"``)``)`\
`#> wet_prob   amount    error `\
`#>     1.00    30.92     5.20`

## Comparing learners

The leave-one-out estimates returned by
[`gapFilling()`](https://rsnotivoli.github.io/reddPrec/reference/gapFilling.md)
for the observed days are a convenient way to compare learners on your
own data. We use a small synthetic network of 40 stations and one month
of data.

\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``1``)`\
`dem`` ``<-`` `[`rast`](https://rdrr.io/pkg/terra/man/rast.html)`(``xmin ``=`` ``-``2``, xmax ``=`` ``2``, ymin ``=`` ``40``, ymax ``=`` ``43``, res ``=`` ``0.05``, crs ``=`` ``"EPSG:4326"``)`\
`xy`` ``<-`` `[`crds`](https://rdrr.io/pkg/terra/man/crds.html)`(``dem``)`\
[`values`](https://rdrr.io/pkg/terra/man/values.html)`(``dem``)`` ``<-`` `[`pmax`](https://rdrr.io/r/base/Extremes.html)`(``0``, ``2200`` ``*`` `[`exp`](https://rdrr.io/r/base/Log.html)`(``-``(``(``xy``[``, ``1``]`` ``+`` ``0.8``)``^``2`` ``/`` ``0.25`` ``+`` ``(``xy``[``, ``2``]`` ``-`` ``42.3``)``^``2`` ``/`` ``0.12``)``)`` ``+`\
`                       ``1400`` ``*`` `[`exp`](https://rdrr.io/r/base/Log.html)`(``-``(``(``xy``[``, ``1``]`` ``-`` ``1``)``^``2`` ``/`` ``0.5`` ``+`` ``(``xy``[``, ``2``]`` ``-`` ``41``)``^``2`` ``/`` ``0.2``)``)`` ``+`\
`                       ``150`` ``*`` ``(``43`` ``-`` ``xy``[``, ``2``]``)``)`\
`grid`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``dem``, `[`init`](https://rdrr.io/pkg/terra/man/init.html)`(``dem``, ``"x"``)``, `[`init`](https://rdrr.io/pkg/terra/man/init.html)`(``dem``, ``"y"``)``)``; `[`names`](https://rdrr.io/pkg/terra/man/names.html)`(``grid``)`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"alt"``, ``"lon"``, ``"lat"``)`\
`sts`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``ID ``=`` `[`sprintf`](https://rdrr.io/r/base/sprintf.html)`(``"ST%02d"``, ``1``:``40``)``, `[`spatSample`](https://rdrr.io/pkg/terra/man/sample.html)`(``grid``, ``40``, na.rm ``=`` ``TRUE``)``)`\
\
`sim`` ``<-`` ``function``(``lon``, ``lat``, ``alt``)`` ``{`\
`  ``f`` ``<-`` `[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``1``, ``0.3``, ``1``)`\
`  ``for`` ``(``k`` ``in`` ``1``:``3``)`` ``f`` ``<-`` ``f`` ``+`` `[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``1``, ``0``, ``0.6``)`` ``*`` `[`cos`](https://rdrr.io/r/base/Trig.html)`(`[`runif`](https://rdrr.io/r/stats/Uniform.html)`(``1``, ``.5``, ``2``)`` ``*`` ``lon`` ``+`` `[`runif`](https://rdrr.io/r/stats/Uniform.html)`(``1``, ``.5``, ``2``)`` ``*`` ``lat`` ``+`` `[`runif`](https://rdrr.io/r/stats/Uniform.html)`(``1``, ``0``, ``2`` ``*`` ``pi``)``)`\
`  ``occ`` ``<-`` ``f`` ``+`` ``0.0006`` ``*`` ``alt`` ``-`` ``0.15`` ``*`` ``(``lat`` ``-`` ``40``)`` ``+`` `[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(`[`length`](https://rdrr.io/r/base/length.html)`(``lon``)``, ``0``, ``0.15``)`\
`  ``amount`` ``<-`` `[`rgamma`](https://rdrr.io/r/stats/GammaDist.html)`(``1``, ``1.5``, ``0.5``)`` ``*`` `[`exp`](https://rdrr.io/r/base/Log.html)`(``0.4`` ``*`` ``f`` ``+`` ``0.0004`` ``*`` ``alt`` ``+`` `[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(`[`length`](https://rdrr.io/r/base/length.html)`(``lon``)``, ``0``, ``0.25``)``)`\
`  `[`round`](https://rdrr.io/pkg/terra/man/math-generics.html)`(`[`ifelse`](https://rdrr.io/r/base/ifelse.html)`(``occ`` ``>`` ``0.9``, ``amount``, ``0``)``, ``1``)`\
`}`\
`dates`` ``<-`` `[`seq`](https://rdrr.io/r/base/seq.html)`(`[`as.Date`](https://rdrr.io/pkg/zoo/man/yearmon.html)`(``"2024-01-01"``)``, by ``=`` ``"day"``, length.out ``=`` ``31``)`\
`prec`` ``<-`` `[`t`](https://rdrr.io/pkg/terra/man/transpose.html)`(`[`replicate`](https://rdrr.io/r/base/lapply.html)`(``31``, ``sim``(``sts``$``lon``, ``sts``$``lat``, ``sts``$``alt``)``)``)`\
[`colnames`](https://rdrr.io/r/base/colnames.html)`(``prec``)`` ``<-`` ``sts``$``ID`

\
`run`` ``<-`` ``function``(``fun``)`` ``{`\
`  ``gf`` ``<-`` `[`gapFilling`](https://rsnotivoli.github.io/reddPrec/reference/gapFilling.md)`(``prec ``=`` ``prec``, sts ``=`` ``sts``, model_fun ``=`` ``fun``, dates ``=`` ``dates``,`\
`                   stmethod ``=`` ``NULL``, window ``=`` ``NULL``, thres ``=`` ``NA``, neibs ``=`` ``10``,`\
`                   coords ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"lon"``, ``"lat"``)``, crs ``=`` ``"EPSG:4326"``,`\
`                   coords_as_preds ``=`` ``TRUE``, ncpu ``=`` ``2``)`\
`  ``gf``[``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``gf``$``obs``)`` ``&`` ``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``gf``$``mod_pred``)``, ``]`\
`}`\
`learners`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(``glm ``=`` ``learner_glm``, rf ``=`` ``learner_rf``, svm ``=`` ``learner_svm``)`\
`res`` ``<-`` `[`lapply`](https://rdrr.io/r/base/lapply.html)`(``learners``, ``run``)`\
\
`scores`` ``<-`` `[`t`](https://rdrr.io/pkg/terra/man/transpose.html)`(`[`sapply`](https://rdrr.io/r/base/lapply.html)`(``res``, ``function``(``d``)`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`  r ``=`` `[`cor`](https://rdrr.io/r/stats/cor.html)`(``d``$``obs``, ``d``$``mod_pred``)``,`\
`  MAE ``=`` `[`mean`](https://rdrr.io/pkg/terra/man/summarize-generics.html)`(`[`abs`](https://rdrr.io/r/base/MathFun.html)`(``d``$``obs`` ``-`` ``d``$``mod_pred``)``)``,`\
`  bias ``=`` `[`mean`](https://rdrr.io/pkg/terra/man/summarize-generics.html)`(``d``$``mod_pred`` ``-`` ``d``$``obs``)``,`\
`  wet_dry_hits ``=`` `[`mean`](https://rdrr.io/pkg/terra/man/summarize-generics.html)`(``(``d``$``obs`` ``>`` ``0``)`` ``==`` ``(``d``$``mod_pred`` ``>`` ``0``)``)``)``)``)`\
[`round`](https://rdrr.io/pkg/terra/man/math-generics.html)`(``scores``, ``3``)`\
`#>         r   MAE   bias wet_dry_hits`\
`#> glm 0.760 1.152 -0.492        0.896`\
`#> rf  0.767 1.094 -0.570        0.900`\
`#> svm 0.669 1.311 -0.737        0.871`

\
[`par`](https://rdrr.io/r/graphics/par.html)`(``mfrow ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``3``)``, mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``4``, ``2``, ``1``)``)`\
`lim`` ``<-`` `[`range`](https://rdrr.io/r/base/range.html)`(``prec``)`\
`for`` ``(``k`` ``in`` `[`names`](https://rdrr.io/pkg/terra/man/names.html)`(``res``)``)`` ``{`\
`  ``d`` ``<-`` ``res``[[``k``]``]`\
`  `[`plot`](https://rdrr.io/pkg/terra/man/plot.html)`(``d``$``obs``, ``d``$``mod_pred``, pch ``=`` ``16``, cex ``=`` ``0.5``, col ``=`` `[`adjustcolor`](https://rdrr.io/r/grDevices/adjustcolor.html)`(``"#2a6fa8"``, ``0.4``)``,`\
`       xlim ``=`` ``lim``, ylim ``=`` ``lim``, las ``=`` ``1``, xlab ``=`` ``"Observed (mm)"``, ylab ``=`` ``"Estimated (mm)"``,`\
`       main ``=`` `[`sprintf`](https://rdrr.io/r/base/sprintf.html)`(``"%s  (r = %.2f)"``, ``k``, ``scores``[``k``, ``"r"``]``)``)`\
`  `[`abline`](https://rdrr.io/r/graphics/abline.html)`(``0``, ``1``, col ``=`` ``"#c0392b"``)`\
`}`

![Observed values against leave-one-out estimates (mod_pred) for three
learners on the same synthetic
data.](learners_files/figure-html/compare-plot-1.png)

Observed values against leave-one-out estimates (mod_pred) for three
learners on the same synthetic data.

The ranking depends on the data and on the number of neighbours, so it
is worth repeating this comparison with your own network. `learner_glm`
is the fastest and has been used to build SPREAD and other datasets.
Machine-learning learners are slower (random forests and, above all,
neural networks) and may need more neighbours to be stable.

`learner_nn` is not included above because it is much slower. Note also
that `learner_xgboost` uses the interface of xgboost 1.x; with xgboost
3.0 or later it stops with an error about the `binary:logistic`
objective.

## Writing your own learner

Any function with the arguments `ref`, `can` and `covars` that returns
the three values described above can be passed to `model_fun`. Inside
the core functions, `ref` and `can` are `SpatVector` objects (terra), so
the learner can also use distances. As an example, this learner
implements inverse distance weighting and ignores the predictors:

\
`learner_idw`` ``<-`` ``function``(``ref``, ``can``, ``covars``)`` ``{`\
`  ``d`` ``<-`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``terra``::`[`distance`](https://rdrr.io/pkg/terra/man/distance.html)`(``can``, ``ref``)``)`` ``/`` ``1000``     ``# km`\
`  ``w`` ``<-`` ``1`` ``/`` `[`pmax`](https://rdrr.io/r/base/Extremes.html)`(``d``, ``0.1``)``^``2`\
`  ``v`` ``<-`` ``ref``$``val`\
`  ``wet_prob`` ``<-`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``w`` ``*`` ``(``v`` ``>`` ``0``)``)`` ``/`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``w``)`\
`  ``wet`` ``<-`` ``v`` ``>`` ``0`\
`  ``amount`` ``<-`` ``if`` ``(`[`any`](https://rdrr.io/r/base/any.html)`(``wet``)``)`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``w``[``wet``]`` ``*`` ``v``[``wet``]``)`` ``/`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``w``[``wet``]``)`` ``else`` ``0`\
`  ``error`` ``<-`` `[`sqrt`](https://rdrr.io/r/base/MathFun.html)`(`[`sum`](https://rdrr.io/r/base/sum.html)`(``w`` ``*`` ``(``v`` ``-`` ``amount``)``^``2``)`` ``/`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``w``)``)`\
`  `[`c`](https://rdrr.io/r/base/c.html)`(``wet_prob``, ``amount``, ``error``)`\
`}`\
\
`idw`` ``<-`` ``run``(``learner_idw``)`\
[`round`](https://rdrr.io/pkg/terra/man/math-generics.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``r ``=`` `[`cor`](https://rdrr.io/r/stats/cor.html)`(``idw``$``obs``, ``idw``$``mod_pred``)``, MAE ``=`` `[`mean`](https://rdrr.io/pkg/terra/man/summarize-generics.html)`(`[`abs`](https://rdrr.io/r/base/MathFun.html)`(``idw``$``obs`` ``-`` ``idw``$``mod_pred``)``)``)``, ``3``)`\
`#>     r   MAE `\
`#> 0.747 1.149`

Before using a new learner on a large dataset, test it on a few days. A
learner must always return three finite numbers; a failure inside it
stops the whole process.

## References

- Serrano-Notivoli R, Beguería S, Saz MÁ, Longares LA, de Luis M (2017).
  SPREAD: a high-resolution daily gridded precipitation dataset for
  Spain, an extreme events frequency and intensity overview. *Earth
  System Science Data* 9: 721-738.
  <https://doi.org/10.5194/essd-9-721-2017>
- Huerta A, Brönnimann S, de Luis M, Beguería S, Serrano-Notivoli R
  (2025). Enhancing daily precipitation reconstruction: an improved
  version of the reddPrec R package. *Environmental Modelling &
  Software* 195: 106717. <https://doi.org/10.1016/j.envsoft.2025.106717>
