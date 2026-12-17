# Find scattered spatial locations for train-test partition and remove train locations who are too close to test locations in order to assess long range prediction.

A K-means algorithm is run in order to partition the spatial locations
into clusters. A max-min heuristic is used on the clusters to scatter
the test clusters across space, so that test clusters are
independent-ish from each other, and surrounded by training locations.
The observation that is closest to the center of each cluster is kept
for validation and the rest of the cluster is discarded, in order to
forbid immediate interpolation of the test data.

## Usage

``` r
getIndexesFar(locs, n_clust = NULL, prop_test = 0.1)
```

## Arguments

- locs:

  a matrix of spatial locations.

- n_clust:

  the number of clusters. If NULL, will be set to 1% of the data.

- prop_test:

  the proportion of clusters used as test locations. Default to 0.01.

## Value

A list of train and test indices

## Examples

``` r
observed_locs <- round(cbind(runif(10000), runif(10000)), 3)
idx <- getIndexesFar(observed_locs)
```
