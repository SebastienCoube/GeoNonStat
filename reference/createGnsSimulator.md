# Ingredients needed to simulate observations from a GeoNonStat model: explanatory variables, spatial process, and noise process.

Ingredients needed to simulate observations from a GeoNonStat model:
explanatory variables, spatial process, and noise process.

## Usage

``` r
createGnsSimulator(
  vecchia_approx,
  X = NULL,
  matern_smoothness = 1.5,
  noise_X = NULL,
  noise_PP = NULL,
  range_X = NULL,
  range_PP = NULL,
  anisotropic = FALSE
)
```

## Arguments

- vecchia_approx:

  an object created by \`vecchia_approx()\`

- X:

  a data.frame of covariates explaining the interest variable through
  fixed linear effects

- matern_smoothness:

  numerical value, a Matérn smoothness parameter, either 0.5 (aka
  “exponential kernel”) or 1.5

- noise_X:

  a data.frame of covariates explaining the Gaussian noise variance
  through fixed linear effects

- noise_PP:

  either an object of class PP used to model the field of log-noise
  parameters, or NULL in which case the model is stationary

- range_X:

  a data.frame of covariates explaining the Gaussian process range
  through fixed linear effects

- range_PP:

  an object of class \`PP\` used to model spatial variations of the
  range of the latent field, or NULL. The Intercept is automatically
  added even if X_range is NULL.

- anisotropic:

  logical, default to FALSE. Is the covariance anisotropic ?

## Value

a list

## Examples

``` r
set.seed(2)
nlocs <- 15000
observed_locs <- cbind(runif(nlocs), runif(nlocs))
vecchia_approx <- createVecchia(observed_locs, m = 6)

# fixed effects
X <- data.frame(
  V1 = observed_locs[, 1],
  V2 = rnorm(nrow(observed_locs)),
  V3 = rnorm(nrow(observed_locs)),
  V4 = rnorm(nrow(observed_locs))
)

PP_range <- createPP(vecchia_approx, knots = 16, matern_range = .3, plot=FALSE)
#> knot placement done by default using k-means
#> 3.5% of marginal variance on average is lost with the use of a PP.
#> This is fairly good, but it might be improved by adding more knots or increasing the Matern range.
PP_noise <- createPP(vecchia_approx, knots = 500, matern_range = .06, plot=FALSE)
#> knot placement done by default using k-means
#> 3.1% of marginal variance on average is lost with the use of a PP.
#> This is fairly good, but it might be improved by adding more knots or increasing the Matern range.

gns_simulator <- createGnsSimulator(
  vecchia_approx = vecchia_approx,
  X = X,
  noise_X = X, noise_PP = PP_noise,
  range_X = NULL, range_PP = PP_range,
  anisotropic = TRUE
)
```
