# Estimating new values in original missing values data series of daily precipitation

This function uses the neighboring observations to estimate new
precipitation values in those days and locations where no records exist.

## Usage

``` r
gapFilling(
  prec,
  sts,
  model_fun = learner_glm,
  dates,
  stmethod = NULL,
  thres = NA,
  neibs = 10,
  coords,
  crs,
  coords_as_preds = TRUE,
  window,
  ncpu = 2
)
```

## Arguments

- prec:

  matrix containing the original (cleaned) precipitation data. Each row
  represents one day and each column one station. The names of columns
  must coincide with the names of the stations.

- sts:

  data.frame. A column "ID" (unique ID of stations) is required. The
  rest of the columns (all of them) will act as predictors of the model.

- model_fun:

  function. A function that integrates the statistical hybrid model
  (classification and regression). The default is
  [`learner_glm()`](https://rsnotivoli.github.io/reddPrec/reference/learner_glm.md),
  which is the original model. Other models are also available
  ([`learner_rf()`](https://rsnotivoli.github.io/reddPrec/reference/learner_rf.md),
  [`learner_xgboost()`](https://rsnotivoli.github.io/reddPrec/reference/learner_xgboost.md),
  [`learner_svm()`](https://rsnotivoli.github.io/reddPrec/reference/learner_svm.md)
  and
  [`learner_nn()`](https://rsnotivoli.github.io/reddPrec/reference/learner_nn.md)).
  Users can create their own functions with different models as well
  (see Details of
  [`learner_glm()`](https://rsnotivoli.github.io/reddPrec/reference/learner_glm.md)).

- dates:

  vector of class "Date" with all days of observations (yyyy-mm-dd).

- stmethod:

  standardization method: "quant" (quantile mapping), "ratio" (ratio of
  totals) or NULL (default, no standardization). See Details.

- thres:

  numeric. Maximum radius (in km) where neighboring stations will be
  searched. NA value uses the whole spatial domain.

- neibs:

  integer. Number of nearest neighbors to use.

- coords:

  vector of two character elements. Names of the fields in "sts"
  containing longitude and latitude.

- crs:

  character. Coordinates system in EPSG format (e.g.: "EPSG:4326").

- coords_as_preds:

  logical. If TRUE (default), "coords" are also taken as predictors.

- window:

  odd integer. Length (in days) of the moving window used for
  standardization. NULL uses all the data at once.

- ncpu:

  number of processor cores used to parallel computing.

## Value

A data.frame with one row per day and station and the following columns:

- date, ID:

  day and station.

- obs:

  observation (NA if missing).

- wd_pred:

  probability (0 to 1) of wet day.

- raw_pred:

  predicted amount from the regression model, in the original units.

- mod_pred:

  final prediction: 0 if wd_pred \<= 0.5, raw_pred otherwise.

- st_pred:

  mod_pred standardized with the selected method (NA if stmethod =
  NULL).

- err:

  standard error of the model, in the original units.

- neibs:

  number of neighbours used. It can be lower than "neibs" if a searching
  radius ("thres") is set, in which case no prediction is made.

Predictions are computed for all days, including those with observations
(leave-one-out), so they can be compared with "obs" to validate the
reconstruction.

## Details

After the gap filling, "stmethod" allows for an standardization of the
predictions based on the observations. It only works for daily data. For
other timescales (monthly, annual) use "stmethod=NULL". The "window"
parameter is a daily-moving centered window from which data is collected
for each year (i.e. a 15-day window on 16th January will take all
predictions from 1st to 30th January of all years to standardize them
with their corresponding observations. Only standardized prediction of
16th January is returned. Process is repeated for all days).

## Examples

``` r
if (FALSE) { # \dontrun{
set.seed(123)
prec <- round(matrix(rnorm(30*50, mean = 1.2, sd = 6), 30, 50), 1)
prec[prec<0] <- 0
prec <- apply(prec, 2, FUN = function(x){x[sample(length(x),5)] <- NA; x})
colnames(prec) <- paste0('sts_',1:50)
sts <- data.frame(ID = paste0('sts_',1:50), lon = rnorm(50,0,1), 
                  lat = rnorm(50,40,1), dcoast = rnorm(50,200,50))
filled <- gapFilling(prec, sts, 
                    dates = seq.Date(as.Date('2023-04-01'),
                    as.Date('2023-04-30'),by='day'), 
                    stmethod = "ratio", thres = NA, coords = c('lon','lat'),
                    coords_as_preds = TRUE, crs = 'EPSG:4326', neibs = 10, 
                    window = 11, ncpu = 2)
str(filled)
summary(filled)
} # }
```
