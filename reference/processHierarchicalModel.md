# Initialize hierarchical model

Initialize hierarchical model

## Usage

``` r
processHierarchicalModel(
  vecchia_approx,
  noise_PP = NULL,
  noise_log_scale_bounds = NULL,
  range_PP = NULL,
  range_log_scale_bounds = NULL,
  observed_locs,
  matern_smoothness,
  observed_field,
  covariates,
  anisotropic = FALSE
)
```

## Arguments

- vecchia_approx:

  an object created by \`vecchia_approx()\`

- noise_PP:

  either an object of class PP used to model the field of log-noise
  parameters, or NULL in which case the model is stationary

- noise_log_scale_bounds:

  either a length 2 numeric vector bounding uniform prior for the
  log-marginal variance of the noise's PP, or NULL in which case the
  bounds are set automatically.

- range_PP:

  an object of class \`PP\` used to model spatial variations of the
  range of the latent field, or NULL.

- range_log_scale_bounds:

  numeric vector of size 2. Real valued bounds for the uniform prior of
  the latent field marginal variance

- observed_locs:

  a matrix of spatial coordinates where observations are done

- matern_smoothness:

  numerical value, a Matérn smoothness parameter, either 0.5 (aka
  “exponential kernel”) or 1.5

- observed_field:

  a vector of observations.

- covariates:

  The list of covariates obtained with \`processCovariates\`

- anisotropic:

  logical, default to FALSE. Is the covariance anisotropic ?

## Value

a list

## Examples

``` r
set.seed(42)
nobs <- 10000
observed_locs <- cbind(runif(nobs), runif(nobs))
observed_field <- rnorm(nobs)
vecchia_approx <- createVecchia(observed_locs)
PP <- createPP(vecchia_approx, plot=FALSE)
#> Finding knots number using marginal variance loss criterion 
#> Trying 8 knots
#> knot placement done by default using k-means
#> Matern range set to  0.239 25 % of the space pseudo-diameter
#> Trying 16 knots
#> knot placement done by default using k-means
#> Matern range set to  0.264 25 % of the space pseudo-diameter
#> Trying 32 knots
#> knot placement done by default using k-means
#> Matern range set to  0.297 25 % of the space pseudo-diameter
X <- as.data.frame(cbind(observed_locs, observed_locs^2))
covariates <- list()
covariates$X <- processCovariates(X, vecchia_approx = vecchia_approx)

hm1 <- processHierarchicalModel(
  vecchia_approx = vecchia_approx,
  noise_PP = PP, noise_log_scale_bounds = NULL,
  range_PP = NULL,
  observed_locs = observed_locs,
  matern_smoothness = 1.5,
  observed_field = observed_field,
  covariates = covariates,
  anisotropic = TRUE
)
#> The log - marginal variance (log_scale) bounds for the PP who describes the noise parameters were automatically set to (-4, 3)
```
