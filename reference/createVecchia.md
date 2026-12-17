# Vecchia approximation setup

Vecchia approximation setup

## Usage

``` r
createVecchia(observed_locs, m = 6)
```

## Arguments

- observed_locs:

  a matrix of spatial coordinates where observations are done

- m:

  number of nearest neighbors to do Vecchia's approximation

## Value

a list of Vecchia approximation objects and metadata.

- `n_locs`:

  Number of unique locations

- `n_obs`:

  Number of observed locations

- `observed_locs`:

  Observed locations

- `locs`:

  Unique locations

- `t_locs`:

  t(locs)

- `locs_match`:

  matching observed locations with reordered, deduplicated locations

- `locs_match_matrix`:

  locs_match as a Sparse Matrix

- `hctam_scol`:

  for a given unique location, tell which observations correspond

- `hctam_scol_1`:

  sapply(hctam_scol, function(x) x\[1\])

- `obs_per_loc`:

  count how many observations correspond to one location))

- `NNarray`:

  nearest neighbors for Vecchia approximation

- `sparse_chol_i`:

  sparse_mat at i+1

- `sparse_chol_p`:

  sparse_mat at p

- `sparse_chol_x_reorder`:

  sparse_chol_x_reorder

- `locs_partition`:

  locs_partition

## Examples

``` r
set.seed(100)
size <- 20000
observed_locs <- cbind(runif(size), runif(size))
res <- createVecchia(observed_locs, m = 10)
```
