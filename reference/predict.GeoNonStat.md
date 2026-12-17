# Predict a 'GeoNonStat' object on new locations

Predict a 'GeoNonStat' object on new locations

## Usage

``` r
# S3 method for class 'GeoNonStat'
predict(object, new_data_lists, burn_in = 0.3, num_threads = 5, ...)
```

## Arguments

- object:

  an object of class `GeoNonStat`

- new_data_lists:

  a list of new data, usually the output of the \`splitData()\`
  function. The list should have a 'observed_locs' entry, a data.frame
  (or 2 column matrix) of new locations, and a \`data_list\` list entry
  containing a 'X' entry, for new covariates a 'noise_X' entry
  (optional) for new X noise parameters a 'range_X' entry (optional) for
  new X range parameters

- burn_in:

  numeric, value, between 0 and 1. Gives the proportion of first records
  that should be removed. Default to 0.1

- num_threads:

  number of threads. Integer.

- ...:

  additional arguments (unused)

## See also

Other useful functions for model validation:
[`splitData`](https://sebastiencoube.github.io/GeoNonStat/reference/splitData.md),
[`plotSplit`](https://sebastiencoube.github.io/GeoNonStat/reference/plotSplit.md)

## Examples

``` r
# Recreating new data with less observations but same structure as example data
locs <- cbind(rnorm(200), rnorm(200))
X <- data.frame(matrix(rnorm(200*3), ncol=3))
colnames(X) <- paste0("V", 1:3)
testdata <- list("observed_locs" = locs, data_list=list("X" = X, noise_X=X))  
testpredictions <- predict(processedGnsDemo, list("test" = testdata))
#> Checking data lists... test (1/1) OK. 
```
