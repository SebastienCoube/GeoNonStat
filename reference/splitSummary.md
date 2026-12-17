# Plot the summary of a data split

Plot the summary of a data split

## Usage

``` r
splitSummary(list_locs)
```

## Arguments

- list_locs:

  a list of length n, each entries having a 'locs' component that should
  be a matrix (or data.frame or array) with 2 columns containing spatial
  locations

## Value

a list

## Examples

``` r
locs <- cbind(runif(2000), runif(2000))
locslist <- list("train" = list("locs"=locs[1:1900,]), 
                 "test" = list(locs=locs[1901:2000,]))
splitSummary(locslist)
#> [1] "Train test split of a spatial data set with  observations on  distinct spatial locations"
#> NULL
```
