# From a GeoNonStatSimulator object, creates parameters at the right format

From a GeoNonStatSimulator object, creates parameters at the right
format

## Usage

``` r
createGnsSimulatorParameters(
  gns_simulator,
  range_intercept = NULL,
  range_PP_log_var = NULL,
  noise_intercept = NULL,
  noise_PP_log_var = NULL,
  field_log_var = NULL,
  verbose = TRUE
)
```

## Arguments

- gns_simulator:

  an object created by \`createGnsSimulator()\`

- range_intercept:

  numeric value, for the intercept of range. Default to NULL (set to 0)

- range_PP_log_var:

  log var for PP range. Default to NULL (0). Numeric value of length
  \`1 + gns_simulator\$anisotropic\`.

- noise_intercept:

  numeric value, for the intercept of noise. Default to NULL (set to 0)

- noise_PP_log_var:

  numeric value, for the log variance of noise PP. Default to NULL (set
  to -6)

- field_log_var:

  numeric value, log variance of the field. Default to NULL (set to 0)

- verbose:

  logical, default to TRUE. Active verbose mode ?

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

# X_range = as.data.frame(observed_locs)

PP_range <- createPP(vecchia_approx, knots = 16, matern_range = .3, plot=FALSE)
#> knot placement done by default using k-means
#> 3.5% of marginal variance on average is lost with the use of a PP.
#> This is fairly good, but it might be improved by adding more knots or increasing the Matern range.
PP_noise <- createPP(vecchia_approx, knots = 500, matern_range = .06, plot=FALSE)
#> knot placement done by default using k-means
#> 3.1% of marginal variance on average is lost with the use of a PP.
#> This is fairly good, but it might be improved by adding more knots or increasing the Matern range.


# full monty
gns_simulator <- createGnsSimulator(
  vecchia_approx = vecchia_approx,
  X = X,
  noise_X = X, noise_PP = PP_noise,
  range_X = NULL, range_PP = PP_range,
  anisotropic = TRUE
)
gns_simulator_parameters <- createGnsSimulatorParameters(gns_simulator)
#> Creating parameters to simulate from GeoNonStat model
#> ------------------
#> LINEAR REGRESSION PARAMETERS
#> The coefficients in X_coeff have been set to random normal coeffs
#> ------------------
#> FIELD LOG VARIANCE PARAMETER
#> The field log-variance has been set to 0
#> ------------------
#> RANGE PARAMETERS
#> Note : the model is anisotropic so range_X_coeff and range_PP_coeff (if applicable) have 3 columns
#> The log range intercept (range_X_coeff[1,1]) has been set automatically to -3.895
#> Except for the range intercept (range_X_coeff[1,1]), all the coefficients in range_X_coeff are still set to 0
#> range_PP_log_var has been set to c(-6 -6)
#> The first column of range_PP_coeff (who parametrizes brute range) has been filled with independent Normal coefficients with log-variance range_PP_log_var[1]=-6
#> The second and third columns of range_PP_coeff (who parametrize anisotropy) have been filled with independent Normal coefficients with log-variance range_PP_log_var[2]=-6
#> ------------------
#> NOISE PARAMETERS
#> The noise intercept (noise_X_coeff[1]) has been set to 0
#> All the rest of the coefficients in noise_X_coeff are still set to 0
#> noise_PP_log_var has been set to -6
#> The first column of noise_PP_coeff has been filled with independent Normal coefficients with log-variance noise_PP_log_var[1] = -6
#> ------------------
#> You can disable this message by setting 'verbose' to FALSE
```
