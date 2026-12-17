# Simulates fake data

From a GeoNonStatSimulator object and parameters at the right format,
simulates fake data

## Usage

``` r
simulateGnsData(gns_simulator, gns_params, num_threads = 5)
```

## Arguments

- gns_simulator:

  an object created by \`createGnsSimulator()\`

- gns_params:

  an object created by \`createGnsSimulatorParameters()\`

- num_threads:

  integer, number of treads to use. Default to 1.

## Value

A list containing the simulated data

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

# full monty
gns_simulator <- createGnsSimulator(
  vecchia_approx = vecchia_approx,
  X = X,
  noise_X = X, noise_PP = PP_noise,
  range_X = NULL, range_PP = PP_range,
  anisotropic = TRUE
)
gns_params <- createGnsSimulatorParameters(gns_simulator)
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
gns_data <- simulateGnsData(gns_simulator = gns_simulator, gns_params = gns_params)
```
