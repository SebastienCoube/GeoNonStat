# Partition spatial locations using parallel k-means

Partition spatial locations using parallel k-means

## Usage

``` r
generateLocationPartitions(locs, n)
```

## Arguments

- locs:

  numeric matrix of locations positions, with 2 columns

- n:

  number of locations in each partition

## Value

a numeric array

## Examples

``` r
locs <- matrix(rnorm(4000), ncol = 2)
locspart <- generateLocationPartitions(locs, 1000)
```
