# Plots range ellipses for nonstationary covariance functions. Default is 0.1 correlation.

Plots range ellipses for nonstationary covariance functions. Default is
0.1 correlation.

## Usage

``` r
drawEllipses(object, prediction_block, correlation_level = 0.1)
```

## Arguments

- object:

  a GeoNonstat object

- prediction_block:

  block of prediction on which to draw ellipses, usually an element of
  the output of \`predict.GeoNonStat\`

- correlation_level:

  numeric value, between 0 and 1, resize the ellipses according to
  correlation of the spatial kernel. Default to .1

## Value

a plot object

## See also

Other useful visualization functions:
[`plotEstimation`](https://sebastiencoube.github.io/GeoNonStat/reference/plotEstimation.md),
[`plotPrediction`](https://sebastiencoube.github.io/GeoNonStat/reference/plotPrediction.md),
[`plotPointillistPainting`](https://sebastiencoube.github.io/GeoNonStat/reference/plotPointillistPainting.md),
[`plot.PP`](https://sebastiencoube.github.io/GeoNonStat/reference/PP.md),
[`plotRecords`](https://sebastiencoube.github.io/GeoNonStat/reference/plotRecords.md)

## Examples

``` r
# Recreating new data with less observations but same structure as example data
locs <-processedGnsDemo$vecchia_approx$observed_locs
X <- processedGnsDemo$covariates$X$arg
suppressWarnings(
  testdata <- splitData(locs,  list("X" = X, "noise_X"=X), plot=FALSE)
)
#> Summary of split data
#> [1] "Train test split of a spatial data set with 750 observations on 700 distinct spatial locations"
#>            spatial locations observations
#> train                    630          674
#> test_close                70           76
#> total                    700          750
testpredictions <- predict(processedGnsDemo, testdata["test_close"])
#> Checking data lists... test_close (1/1) OK. 
plotPointillistPainting(locs = locs, field = X[,1], cex=20)
drawEllipses(processedGnsDemo, prediction_block = testpredictions$test_close, 0.3)
```
