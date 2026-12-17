# Working with real data (AEMET)

The tutorials on this site use synthetic data so that anyone can run
them. This article shows the same workflow with real observations from
the Spanish Meteorological Agency (AEMET), which is how the package is
used in practice. The code is not run when the site is built, because it
needs an AEMET API key and internet access.

## Downloading the observations

The [climaemet](https://ropenspain.github.io/climaemet/) package
downloads AEMET data. You need an API key, which can be requested for
free [here](https://opendata.aemet.es/centrodedescargas/altaUsuario?).

\
[`library`](https://rdrr.io/r/base/library.html)`(``climaemet``)`\
\
`# replace "MY_API_KEY" by your personal key and run once:`\
`# aemet_api_key("MY_API_KEY", install = TRUE)`\
\
`data_daily`` ``<-`` ``aemet_daily_clim``(``station ``=`` ``"all"``,`\
`                               start ``=`` ``"2025-03-01"``,`\
`                               end ``=`` ``"2025-03-31"``,`\
`                               return_sf ``=`` ``TRUE``)`

We keep the Iberian Peninsula and the Balearic Islands, using the
regional boundaries from [giscoR](https://ropengov.github.io/giscoR/).

\
[`library`](https://rdrr.io/r/base/library.html)`(``sf``)`\
[`library`](https://rdrr.io/r/base/library.html)`(``giscoR``)`\
`spain`` ``<-`` ``gisco_get_nuts``(``country ``=`` ``"Spain"``, nuts_level ``=`` ``"2"``)`\
`spain`` ``<-`` ``spain``[``-`[`which`](https://rdrr.io/r/base/which.html)`(``spain``$``NAME_LATN`` ``==`` ``"Canarias"``)``, ``]`\
`data_daily`` ``<-`` ``st_crop``(``data_daily``, ``spain``)`

## Reshaping to the format required by reddPrec

All core functions expect a matrix with one row per day and one column
per station, with the station codes as column names.

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`reshape`](http://had.co.nz/reshape)`)`\
`dd`` ``<-`` `[`cbind`](https://rdrr.io/r/base/cbind.html)`(`[`as.data.frame`](https://rdrr.io/pkg/terra/man/as.data.frame.html)`(``data_daily``)``, ``st_coordinates``(``data_daily``)``)`\
`obs_pr`` ``<-`` `[`cast`](https://rdrr.io/pkg/reshape/man/cast-9g.html)`(``dd``[``, `[`c`](https://rdrr.io/r/base/c.html)`(``"fecha"``, ``"indicativo"``, ``"prec"``)``]``, ``fecha`` ``~`` ``indicativo``)`

AEMET uses a comma as decimal mark and codes trace precipitation (\< 0.1
mm) as `"Ip"`. Only numeric values are accepted, so `"Ip"` is set to
`NA` (it could also be set to 0, depending on your criterion).

\
`obs_pr`` ``<-`` `[`apply`](https://rdrr.io/r/base/apply.html)`(``obs_pr``, ``2``, ``function``(``x``)`` ``{`\
`  ``x`` ``<-`` `[`gsub`](https://rdrr.io/r/base/grep.html)`(``","``, ``"."``, ``x``)`\
`  ``x``[``x`` ``==`` ``"Ip"``]`` ``<-`` ``NA`\
`  `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``x``)`\
`}``)`\
\
`stations`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``ID ``=`` ``dd``$``indicativo``, alt ``=`` ``dd``$``altitud``,`\
`                       lon ``=`` ``dd``$``X``, lat ``=`` ``dd``$``Y``)`\
`stations`` ``<-`` ``stations``[``!`[`duplicated`](https://rdrr.io/r/base/duplicated.html)`(``stations``$``ID``)``, ``]`

## Environmental predictors

The models use environmental variables as predictors, both at the
stations and on the grid. Here we derive them from a digital elevation
model obtained with [elevatr](https://github.com/jhollist/elevatr) and
processed with [terra](https://rspatial.org/pkg/index.html): elevation,
longitude, latitude and the first four principal components of a set of
topographic variables.

\
[`library`](https://rdrr.io/r/base/library.html)`(``elevatr``)`\
[`library`](https://rdrr.io/r/base/library.html)`(`[`terra`](https://rspatial.org/)`)`\
\
`dem`` ``<-`` ``get_elev_raster``(``data_daily``, z ``=`` ``5``)`\
`dem`` ``<-`` `[`rast`](https://rdrr.io/pkg/terra/man/rast.html)`(``dem``)`\
`dem`` ``<-`` `[`crop`](https://rdrr.io/pkg/terra/man/crop.html)`(``dem``, ``spain``)`\
`dem`` ``<-`` `[`mask`](https://rdrr.io/pkg/terra/man/mask.html)`(``dem``, ``spain``)`\
`dem``[``dem`` ``<`` ``0``]`` ``<-`` ``0`\
\
`asp`` ``<-`` `[`terrain`](https://rdrr.io/pkg/terra/man/terrain.html)`(``dem``, v ``=`` ``"aspect"``)`\
`covs`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(`[`cos`](https://rdrr.io/r/base/Trig.html)`(``asp``)``, `[`sin`](https://rdrr.io/r/base/Trig.html)`(``asp``)``, `[`costDist`](https://rdrr.io/pkg/terra/man/costDist.html)`(``dem``)``, ``dem``,`\
`          `[`rast`](https://rdrr.io/pkg/terra/man/rast.html)`(`[`cbind`](https://rdrr.io/r/base/cbind.html)`(`[`crds`](https://rdrr.io/pkg/terra/man/crds.html)`(``dem``)``, `[`crds`](https://rdrr.io/pkg/terra/man/crds.html)`(``dem``)``[``, ``1``]``)``, type ``=`` ``"xyz"``, crs ``=`` ``"EPSG:4326"``)``,`\
`          `[`rast`](https://rdrr.io/pkg/terra/man/rast.html)`(`[`cbind`](https://rdrr.io/r/base/cbind.html)`(`[`crds`](https://rdrr.io/pkg/terra/man/crds.html)`(``dem``)``, `[`crds`](https://rdrr.io/pkg/terra/man/crds.html)`(``dem``)``[``, ``2``]``)``, type ``=`` ``"xyz"``, crs ``=`` ``"EPSG:4326"``)``,`\
`          `[`terrain`](https://rdrr.io/pkg/terra/man/terrain.html)`(``dem``, v ``=`` ``"roughness"``)``, `[`terrain`](https://rdrr.io/pkg/terra/man/terrain.html)`(``dem``, v ``=`` ``"slope"``)``,`\
`          `[`terrain`](https://rdrr.io/pkg/terra/man/terrain.html)`(``dem``, v ``=`` ``"TPI"``)``, `[`terrain`](https://rdrr.io/pkg/terra/man/terrain.html)`(``dem``, v ``=`` ``"TRI"``)``)`\
[`names`](https://rdrr.io/pkg/terra/man/names.html)`(``covs``)`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"aspectcosine"``, ``"aspectsine"``, ``"dist2coast"``, ``"elevation"``,`\
`                 ``"longitude"``, ``"latitude"``, ``"roughness"``, ``"slope"``, ``"tpi"``, ``"tri"``)`\
\
`# principal components of the topographic variables`\
`pca_cvs`` ``<-`` `[`princomp`](https://rdrr.io/pkg/terra/man/princomp.html)`(``covs``[[``-`[`c`](https://rdrr.io/r/base/c.html)`(``4``:``6``)``]``]``)`\
`pca_cvs`` ``<-`` `[`predict`](https://rdrr.io/pkg/terra/man/predict.html)`(``covs``[[``-`[`c`](https://rdrr.io/r/base/c.html)`(``4``:``6``)``]``]``, ``pca_cvs``, index ``=`` ``1``:``4``)`\
[`names`](https://rdrr.io/pkg/terra/man/names.html)`(``pca_cvs``)`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"pc1"``, ``"pc2"``, ``"pc3"``, ``"pc4"``)`\
\
`# values at the stations`\
`stations`` ``<-`` `[`vect`](https://rdrr.io/pkg/terra/man/vect.html)`(``stations``, geom ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"lon"``, ``"lat"``)``, crs ``=`` ``"EPSG:4326"``, keepgeom ``=`` ``TRUE``)`\
`stations`` ``<-`` `[`as.data.frame`](https://rdrr.io/pkg/terra/man/as.data.frame.html)`(`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``stations``, `[`extract`](https://rdrr.io/pkg/terra/man/extract.html)`(``pca_cvs``, ``stations``, ID ``=`` ``FALSE``)``)``)`\
\
`# stations outside the raster have no predictors and are removed`\
`stations`` ``<-`` ``stations``[`[`complete.cases`](https://rdrr.io/r/stats/complete.cases.html)`(``stations``)``, ``]`\
`obs_pr`` ``<-`` ``obs_pr``[``, `[`match`](https://rdrr.io/pkg/terra/man/match.html)`(``stations``$``ID``, `[`colnames`](https://rdrr.io/r/base/colnames.html)`(``obs_pr``)``)``]`\
\
`# the grid of predictors used by gridPcp()`\
`env`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``dem``, ``covs``$``longitude``, ``covs``$``latitude``, ``pca_cvs``)`\
[`names`](https://rdrr.io/pkg/terra/man/names.html)`(``env``)``[``1``:``3``]`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"alt"``, ``"lon"``, ``"lat"``)`

## Quality control, gap filling and gridding

From here the calls are the same as in [Get
started](https://rsnotivoli.github.io/reddPrec/articles/reddPrec.md).

\
[`library`](https://rdrr.io/r/base/library.html)`(``reddPrec``)`\
\
`qcdata`` ``<-`` `[`qcPrec`](https://rsnotivoli.github.io/reddPrec/reference/qcPrec.md)`(``prec ``=`` ``obs_pr``, sts ``=`` ``stations``, model_fun ``=`` ``learner_glm``,`\
`                 crs ``=`` ``"EPSG:4326"``, coords ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"lon"``, ``"lat"``)``,`\
`                 coords_as_preds ``=`` ``TRUE``, neibs ``=`` ``15``, thres ``=`` ``NA``,`\
`                 qc ``=`` ``"all"``, qc3 ``=`` ``10``, qc4 ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.99``, ``5``)``, qc5 ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.01``, ``0.1``, ``5``)``,`\
`                 ncpu ``=`` ``8``)`\
\
`allcodes`` ``<-`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(`[`as.matrix`](https://rdrr.io/pkg/terra/man/coerce.html)`(``qcdata``$``codes``)``)`\
[`round`](https://rdrr.io/pkg/terra/man/math-generics.html)`(`[`table`](https://rdrr.io/r/base/table.html)`(``allcodes``)`` ``*`` ``100`` ``/`` `[`length`](https://rdrr.io/r/base/length.html)`(``allcodes``)``, ``2``)`\
`#> allcodes`\
`#>    1    2    3    4    5`\
`#> 0.33 0.69 3.74 0.16 0.11`\
\
`gf_res`` ``<-`` `[`gapFilling`](https://rsnotivoli.github.io/reddPrec/reference/gapFilling.md)`(``prec ``=`` ``qcdata``$``cleaned``, sts ``=`` ``stations``,`\
`                     model_fun ``=`` ``learner_glm``,`\
`                     dates ``=`` `[`seq.Date`](https://rdrr.io/r/base/seq.Date.html)`(`[`as.Date`](https://rdrr.io/pkg/zoo/man/yearmon.html)`(``"2025-03-01"``)``,`\
`                                      `[`as.Date`](https://rdrr.io/pkg/zoo/man/yearmon.html)`(``"2025-03-31"``)``, by ``=`` ``"day"``)``,`\
`                     stmethod ``=`` ``"ratio"``, window ``=`` ``11``,`\
`                     thres ``=`` ``NA``, neibs ``=`` ``15``,`\
`                     coords ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"lon"``, ``"lat"``)``, crs ``=`` ``"EPSG:4326"``,`\
`                     coords_as_preds ``=`` ``TRUE``, ncpu ``=`` ``8``)`\
\
`# observed values where available, estimates elsewhere`\
`recs`` ``<-`` ``gf_res``$``obs`\
`recs``[`[`is.na`](https://rdrr.io/r/base/NA.html)`(``recs``)``]`` ``<-`` ``gf_res``$``st_pred``[`[`is.na`](https://rdrr.io/r/base/NA.html)`(``recs``)``]`\
`rec`` ``<-`` `[`cast`](https://rdrr.io/pkg/reshape/man/cast-9g.html)`(`[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``date ``=`` ``gf_res``$``date``, ID ``=`` ``gf_res``$``ID``, pred ``=`` ``recs``)``, ``date`` ``~`` ``ID``)``[``, ``-``1``]`\
\
`# grid of 21 March 2025, with elevation, longitude and latitude as predictors`\
[`gridPcp`](https://rsnotivoli.github.io/reddPrec/reference/gridPcp.md)`(``prec ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``rec``[``21``, ``]``)``, grid ``=`` ``env``[[``1``:``3``]``]``, dyncovars ``=`` ``NULL``,`\
`        sts ``=`` ``stations``[``, ``1``:``4``]``, model_fun ``=`` ``learner_glm``,`\
`        dates ``=`` `[`as.Date`](https://rdrr.io/pkg/zoo/man/yearmon.html)`(``"2025-03-21"``)``, ncpu ``=`` ``8``, thres ``=`` ``NA``, neibs ``=`` ``15``,`\
`        coords ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"lon"``, ``"lat"``)``, crs ``=`` ``"EPSG:4326"``,`\
`        coords_as_preds ``=`` ``TRUE``, dir_name ``=`` ``NA``)`\
\
`pre`` ``<-`` `[`rast`](https://rdrr.io/pkg/terra/man/rast.html)`(``"./pred/20250321.tif"``)`\
[`plot`](https://rdrr.io/pkg/terra/man/plot.html)`(``pre``)`

With the March 2025 AEMET network, outliers (code 3) were the most
frequent flag (3.74% of the values), followed by suspect zeros (code 2,
0.69%), suspect values (code 1, 0.33%), suspect wet (code 4, 0.16%) and
suspect dry (code 5, 0.11%).
