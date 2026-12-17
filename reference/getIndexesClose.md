# Find scattered spatial locations for train-test partition

A max-min heuristic is used to scatter the test locations across space,
so that test locations are independent-ish from each other, and
surrounded by training locations.

## Usage

``` r
getIndexesClose(locs, prop_test = 0.1)
```

## Arguments

- locs:

  a matrix of spatial locations.

- prop_test:

  the proportion of test locations. Some locations can be observed
  several times, so the proportion of test indices can be greater than
  prop_test. If NULL, set to 0.1.

## Value

A list of train and test indices

## Examples

``` r
# duplicated observed locations
observed_locs <- cbind(runif(2000), runif(2000))
observed_locs <- rbind(observed_locs, observed_locs[1:1000, ])
idx <- getIndexesClose(observed_locs, prop_test = 0.1)
```
