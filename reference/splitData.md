# Split data between train and test (spatially far or not) observations

Split data between train and test (spatially far or not) observations

## Usage

``` r
splitData(
  observed_locs,
  data_list,
  prop_test_close = 0.1,
  prop_test_far = 0.1,
  n_clust_far = NULL,
  round_locs = 0,
  plot = TRUE,
  variance_average = 0.01
)
```

## Arguments

- observed_locs:

  a matrix of spatial locations.

- data_list:

  a list containing vectors or data.frames to split into train/test

- prop_test_close:

  the proportion of observations used for "close" validation, among "not
  far" data. Default to 0.1

- prop_test_far:

  the proportion of observations used for "far" validation, as a
  proportion of spatial clusters. Default to 0.1

- n_clust_far:

  number of spatial clusters for "far" validation. Default to NULL, set
  to 1% of the data

- round_locs:

  numeric, default to 0. rounding factor for locations coordinates.

- plot:

  logical, default to TRUE. Should the split produce a plot ?

- variance_average:

  numeric, default to 0.01. Averages covariate within spatial location
  if within location variance is smaller than variance_average percent
  of the total variance

## Value

a list of lists, each child having the same structure as data_list

## See also

Other useful functions for model validation:
[`predict.GeoNonStat`](https://sebastiencoube.github.io/GeoNonStat/reference/predict.GeoNonStat.md),
[`plotSplit`](https://sebastiencoube.github.io/GeoNonStat/reference/plotSplit.md)

## Examples

``` r
n <- 10000
observed_locs <- round(cbind(runif(n), runif(n)), 3)
X <- as.data.frame(matrix(rnorm(n * 4), ncol = 4))
range_X <- as.data.frame(matrix(rnorm(n * 4), ncol = 4))
noise_X <- as.data.frame(matrix(rnorm(n * 4), ncol = 4))
y <- rnorm(n)
data_list <- list("X" = X, "range_X" = range_X, "noise_X" = noise_X, "y" = y)
traintest <- splitData(observed_locs, data_list, prop_test_close = 0.1)
#> Summary of split data
#> [1] "Train test split of a spatial data set with 10000 observations on 9950 distinct spatial locations"
#>            spatial locations observations
#> train                   8007         8050
#> test_close               889          892
#> test_far                  10           10
#> discarded               1044         1048
#> total                   9950        10000

traintest <- splitData(observed_locs, data_list, prop_test_close = 0.1, prop_test_far=0.1)
#> Summary of split data
#> [1] "Train test split of a spatial data set with 10000 observations on 9950 distinct spatial locations"
#>            spatial locations observations
#> train                   8037         8077
#> test_close               892          897
#> test_far                  10           10
#> discarded               1011         1016
#> total                   9950        10000
```
