# Plot the prediction of a 'GeoNonStat' object on new locations

Plot the prediction of a 'GeoNonStat' object on new locations

## Usage

``` r
plotPrediction(
  prediction_block,
  which_parameter,
  which_summary,
  main = "automatic"
)
```

## Arguments

- prediction_block:

  an element of the output of the \`predict.GeoNonStat()\` function.

- which_parameter:

  parameter to plot, default to NULL. Should be one of
  \`names(prediction_block)\`

- which_summary:

  summary to plot, default to "mean". On of the available statistics of
  the summaries of the prediction object : "mean", "sd", "median", "q
  2.5%" or "q 97.5%".

- main:

  character, title of the plot.

## Value

a plot

## See also

Other useful visualization functions:
[`plotEstimation`](https://sebastiencoube.github.io/GeoNonStat/reference/plotEstimation.md),
[`plotPointillistPainting`](https://sebastiencoube.github.io/GeoNonStat/reference/plotPointillistPainting.md),
[`plot.PP`](https://sebastiencoube.github.io/GeoNonStat/reference/PP.md),
[`drawEllipses`](https://sebastiencoube.github.io/GeoNonStat/reference/drawEllipses.md),
[`plotRecords`](https://sebastiencoube.github.io/GeoNonStat/reference/plotRecords.md)

## Examples

``` r
# Recreating new data with less observations but same structure as example data
locs <- cbind(rnorm(200), rnorm(200))
X <- data.frame(matrix(rnorm(200*3), ncol=3))
colnames(X) <- paste0("V", 1:3)
testdata <- list("observed_locs" = locs, data_list=list("X" = X, noise_X=X))  
testpredictions <- predict(processedGnsDemo, list("testdata" = testdata))
#> Checking data lists... testdata (1/1) OK. 
plotPrediction(testpredictions$testdata,  "field", "mean")
```
