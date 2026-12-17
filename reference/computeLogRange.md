# Computes a Vecchia sparse Cholesky factor and its derivatives

Computes a Vecchia sparse Cholesky factor and its derivatives

## Usage

``` r
computeLogRange(
  range_beta,
  vecchia_approx,
  range_X,
  reparametrize = T,
  PP = NULL
)
```

## Arguments

- range_beta:

  parameter for the range. If the covariance is anisotropic, it must
  have 3 columns. It the covariance is isotropic, it must have 1 column.
  The first coefficients are multiplied with range_X The last
  coefficients are multiplied with the spatial basis functions of PP

- vecchia_approx:

  an object created by \`vecchia_approx()\`

- range_X:

  covariates for range, treated using process_covariates

- PP:

  predictive process obtained through \`createPP()\`

## Value

a list

## Examples

``` r
set.seed(123)
locs <- cbind(runif(1000), runif(1000))
vecchia_approx <- createVecchia(locs)
X <- data.frame(rnorm(nrow(locs)))
range_X <- processCovariates(X, vecchia_approx)
range_beta <- matrix(c(1, -2))
PP <- suppressMessages(createPP(vecchia_approx, plot = FALSE))
lr <- computeLogRange(
  range_beta = range_beta,
  vecchia_approx = vecchia_approx,
  range_X = range_X,
  PP = NULL
)
# test with a PP
range_beta <- matrix(rnorm(ncol(range_X$X_locs) + PP$n_knots), ncol = 1)
lr_with_PP <- computeLogRange(
  range_beta = range_beta,
  vecchia_approx = vecchia_approx,
  range_X = range_X,
  PP = PP
)
range_beta <- matrix(rnorm(3 * (2 + PP$n_knots)), ncol = 3)
lr_range3col <- computeLogRange(
  range_beta = range_beta,
  vecchia_approx = vecchia_approx,
  range_X = range_X,
  PP = PP
)
```
