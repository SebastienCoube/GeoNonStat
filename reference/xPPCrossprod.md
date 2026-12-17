# Do the cross-product of the concatenation of a matrix of covariates and a PP and a matrix

Do the cross-product of the concatenation of a matrix of covariates and
a PP and a matrix \`t(X\|PP)

## Usage

``` r
xPPCrossprod(X, PP = NULL, Y, vecchia_approx = NULL, permute_PP_to_obs = FALSE)
```

## Arguments

- X:

  a matrix of covariates who will be multiplied by the first rows of Y

- PP:

  either a PP whose basis will be multiplied by the last columns of Y

- Y:

  the matrix who multiplies the covariates and the PP

- vecchia_approx:

  an object created by \`vecchia_approx()\`

- permute_PP_to_obs:

  logical, default to FALSE. Permute PP ?

## Value

a matrix

## Examples

``` r
set.seed(123)
locs <- cbind(runif(50), runif(50))
vecchia_approx <- createVecchia(locs)
PP <- createPP(vecchia_approx, plot = FALSE)
#> Finding knots number using marginal variance loss criterion 
#> Trying 8 knots
#> knot placement done by default using k-means
#> Matern range set to  0.255 25 % of the space pseudo-diameter
#> Trying 16 knots
#> knot placement done by default using k-means
#> Matern range set to  0.259 25 % of the space pseudo-diameter
#> Trying 32 knots
#> knot placement done by default using k-means
#> Matern range set to  0.292 25 % of the space pseudo-diameter
X <- matrix(rnorm(100), 50)
Y <- matrix(rnorm(30 * nrow(X)), nrow(X))

# just surrogate of crossprod
res1 <- xPPCrossprod(X = X, Y = Y)
identical(crossprod(X, Y), res1)
#> [1] TRUE

# crossprod + PP with observations of X on the locs
res2 <- xPPCrossprod(
  X = X, PP = PP, Y = Y,
  vecchia_approx = vecchia_approx,
  permute_PP_to_obs = FALSE
)

# crossprod + PP with observations of X on the obs
res3 <- xPPCrossprod(
  X = X, PP = PP, Y = Y,
  vecchia_approx = vecchia_approx,
  permute_PP_to_obs = TRUE
)
```
