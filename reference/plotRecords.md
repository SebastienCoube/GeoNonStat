# Trace the records of a processed GeoNonStat object

Trace the records of a processed GeoNonStat object

## Usage

``` r
plotRecords(object, burn_in = 0.3, keep = "nofield", colors = NULL)
```

## Arguments

- object:

  a processed GeoNonStat object

- burn_in:

  numeric, value, between 0 and 1. Gives the proportion of first records
  that should be removed. Default to 0.1

- keep:

  names of parameters to plot. Can also be '"all"', to keep all
  parameters, or '"nofield"' to keep all parameters, except the 'field.'

- colors:

  a color vector of the same length as the number of chains in object

## See also

Other useful visualization functions:
[`plotEstimation`](https://sebastiencoube.github.io/GeoNonStat/reference/plotEstimation.md),
[`plotPrediction`](https://sebastiencoube.github.io/GeoNonStat/reference/plotPrediction.md),
[`plotPointillistPainting`](https://sebastiencoube.github.io/GeoNonStat/reference/plotPointillistPainting.md),
[`plot.PP`](https://sebastiencoube.github.io/GeoNonStat/reference/PP.md),
[`drawEllipses`](https://sebastiencoube.github.io/GeoNonStat/reference/drawEllipses.md),

## Examples

``` r
# Each line is a chain. 
plotRecords(processedGnsDemo)
#> Plot beta

#> Plot range_beta range (on 4 plots)




#> Plot noise_beta (on 4 plots)




#> Plot field_log_var

#> Plot range_log_scale

#> Plot noise_log_scale

#> ... 12 plots produced. 
```
