# Plot the locations of a data split

Plot the locations of a data split

## Usage

``` r
plotSplit(
  list_locs,
  col = c("#BBBBBB", "#1F77B4", "#2CA02C", "#E73F74"),
  cex = c(1, 1, 1, 1),
  pch = list(19, 19, 19, 19)
)
```

## Arguments

- list_locs:

  a list of length n, each entries having a 'locs' component that should
  be a matrix (or data.frame or array) with 2 columns containing spatial
  locations

- col:

  a vector for points color of length n. Passed to \`plot\`

- cex:

  a numeric vector for points size of length 1 (will be repeated) or n.
  Passed to \`plot\`

- pch:

  a vector of pch for points shape of length 1 (will be repeated) or n.
  Passed to \`plot\`

## Value

a plot

## See also

Other useful functions for model validation:
[`predict.GeoNonStat`](https://sebastiencoube.github.io/GeoNonStat/reference/predict.GeoNonStat.md),
[`splitData`](https://sebastiencoube.github.io/GeoNonStat/reference/splitData.md)

## Examples

``` r
locs <- cbind(runif(2000), runif(2000))
locslist <- list("train" = list("observed_locs"=locs[1:1900,]), 
                 "test" = list(observed_locs=locs[1901:2000,]))
plotSplit(locslist)
```
