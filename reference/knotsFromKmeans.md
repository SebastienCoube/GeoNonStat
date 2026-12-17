# Generate spatial knots using k-means clustering

Selects a set of spatial knots using k-means clustering from the
observed locations. If the number of locations is large, a subsample of
up to 10,000 points is used, and a small random perturbation is added to
break ties and improve cluster separation.

## Usage

``` r
knotsFromKmeans(knots_number, locs)
```

## Arguments

- knots_number:

  Integer. The number of knots (i.e., clusters) to generate.

- locs:

  A matrix of spatial coordinates (typically with two columns for 2D
  locations).

## Value

A matrix of size `knots_number` x ncol(`locs`) containing the spatial
knot coordinates (cluster centers).

## Examples

``` r
locs <- cbind(runif(5000), runif(5000))
knots <- knotsFromKmeans(100, locs)
plot(locs, col = "grey", pch = 16, cex = 0.5)
points(knots, col = "red", pch = 19)
```
