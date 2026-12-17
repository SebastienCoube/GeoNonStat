# Multiply the concatenation of a matrix of covariates and a PP by a matrix

Multiply the concatenation of a matrix of covariates and a PP by a
matrix \`(X\|PP)

## Usage

``` r
xPPMultRight(X = NULL, PP = NULL, vecchia_approx, Y, permute_PP_to_obs = FALSE)
```

## Arguments

- X:

  a matrix of covariates who will be multiplied by the first rows of Y

- PP:

  either a PP whose basis will be multiplied by the last columns of Y

- vecchia_approx:

  an object created by \`vecchia_approx()\`

- Y:

  the matrix who multiplies the covariates and the PP

- permute_PP_to_obs:

  logical, default to FALSE. Permute PP ?

## Value

a matrix

## Examples

``` r
set.seed(42)
locs <- cbind(runif(1000), runif(1000))
locs <- rbind(locs, locs)
vecchia_approx <- createVecchia(locs, 12)
PP <- suppressMessages(createPP(vecchia_approx, plot = FALSE))
covariate_coefficients <- c(4, 1, 1, .5)
knots_coeffs <- rnorm(PP$n_knots)
X <- cbind(1, vecchia_approx$locs, rnorm(nrow(vecchia_approx$locs)))

# multiplying X alone
res1 <- xPPMultRight(X = X, Y = covariate_coefficients, vecchia_approx = vecchia_approx)
# multiplying PP alone
res2 <- xPPMultRight(PP = PP, Y = knots_coeffs, vecchia_approx = vecchia_approx)
# multiplying PP and matrix of covariate, one obs for each location
X_by_loc <- cbind(1, vecchia_approx$locs, rnorm(vecchia_approx$n_locs))
res3 <- xPPMultRight(
  PP = PP, X = X_by_loc,
  Y = c(covariate_coefficients, knots_coeffs),
  vecchia_approx = vecchia_approx
)
plotPointillistPainting(vecchia_approx$locs, res3,
  main = "PP + covariates,\n one covariate for each location", pch = 15
)
```
