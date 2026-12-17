# processCovariates : pre-processes covariates by adding an intercept, creating useful indices, and pre-computing useful matrices and vectors

processCovariates : pre-processes covariates by adding an intercept,
creating useful indices, and pre-computing useful matrices and vectors

## Usage

``` r
processCovariates(X, vecchia_approx, PP = NULL, one_obs_per_locs = FALSE)
```

## Arguments

- X:

  a data.frame with as many rows as vecchia_approx\$observed_locs

- vecchia_approx:

  an object created by \`createVecchia()\`

- PP:

  an object of class PP,

- one_obs_per_locs:

  (logical, default to FALSE). Should the covariate be constrained to
  not vary within a spatial location (should be TRUE to range_X and
  scale_X)

## Value

a list

## Examples

``` r
set.seed(42)
nlocs <- 5000
nobs <- 10000
unique_locs <- cbind(runif(nlocs), runif(nlocs))
observed_locs <- unique_locs[as.numeric(cut(runif(nobs), seq(0, 1, length.out = nlocs))), ]
X <- as.data.frame(cbind(runif(nobs), rnorm(nobs), rpois(nobs, 5)))
vecchia_approx <- createVecchia(observed_locs, 12)
PP <- createPP(vecchia_approx, plot = FALSE)
#> Finding knots number using marginal variance loss criterion 
#> Trying 8 knots
#> knot placement done by default using k-means
#> Matern range set to  0.231 25 % of the space pseudo-diameter
#> Trying 16 knots
#> knot placement done by default using k-means
#> Matern range set to  0.266 25 % of the space pseudo-diameter
#> Trying 32 knots
#> knot placement done by default using k-means
#> Matern range set to  0.298 25 % of the space pseudo-diameter

# Good cases ######################
# no PP, an X
res <- processCovariates(X = X, vecchia_approx, PP = NULL, one_obs_per_locs = FALSE)
# no PP, no X
res <- processCovariates(X = NULL, vecchia_approx, PP = NULL, one_obs_per_locs = FALSE)
# PP and X
res <- processCovariates(X = X, vecchia_approx, PP = PP, one_obs_per_locs = FALSE)
# one obs of x per loc
X <- as.data.frame(cbind(observed_locs, observed_locs[, 1]^2 + observed_locs[, 2]^2))
res <- processCovariates(X = X, vecchia_approx, PP = NULL, one_obs_per_locs = TRUE)

# Errors ########################## TODO move that in tests (and previous also)
# one obs of x per loc
# X = as.data.frame(cbind(runif(nobs), rnorm(nobs), rpois(nobs, 5)))
# res = processCovariates(X = X, vecchia_approx, PP = NULL, one_obs_per_locs = TRUE)
# bad X number of rows
# X = X[-1,]
# res = processCovariates(X = X, vecchia_approx, PP = NULL, one_obs_per_locs = TRUE)
# bad X format
# X = (cbind(runif(nobs), rnorm(nobs), rpois(nobs, 5)))
# res = processCovariates(X = X, vecchia_approx, PP = NULL, one_obs_per_locs = TRUE)
# not independent covariates
# X = as.data.frame(cbind(observed_locs, observed_locs, observed_locs[,1]^2+ observed_locs[,2]^2))
# res = processCovariates(X = X, vecchia_approx, PP = NULL, one_obs_per_locs = TRUE)
```
