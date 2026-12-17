# Plot the estimation of a GeoNonStat object

Plot the estimation of a GeoNonStat object

## Usage

``` r
plotEstimation(
  object,
  estimation = NULL,
  which_parameter = NULL,
  which_summary = "mean",
  main = "automatic"
)
```

## Arguments

- object:

  an object of class `GeoNonStat`

- estimation:

  an output of the estimation function on object. If time consuming, it
  is advised to pre-compute estimation and pass it as an argument.
  Default to NULL otherwise (recomputed before plot)

- which_parameter:

  parameter to plot, default to NULL. Should be one of
  \`names(estimation)\`

- which_summary:

  summary to plot, default to "mean". On of the available statistics of
  estimation object : "mean", "sd", "median", "q 2.5%" or "q 97.5%".

- main:

  character, title of the plot.

## Value

a plot

## See also

Other useful visualization functions:
[`plotPrediction`](https://sebastiencoube.github.io/GeoNonStat/reference/plotPrediction.md),
[`plotPointillistPainting`](https://sebastiencoube.github.io/GeoNonStat/reference/plotPointillistPainting.md),
[`plot.PP`](https://sebastiencoube.github.io/GeoNonStat/reference/PP.md),
[`drawEllipses`](https://sebastiencoube.github.io/GeoNonStat/reference/drawEllipses.md),
[`plotRecords`](https://sebastiencoube.github.io/GeoNonStat/reference/plotRecords.md)

## Examples

``` r
plotEstimation(object = processedGnsDemo, 
                         which_parameter = "field", which_summary = "mean")
```
