# GeoNonStat

`GeoNonStat` fits hierarchical, possibly non-stationary, Nearest
Neighbor Gaussian Process (NNGP) models to data observed at 2D spatial
locations. The model has three parts:

- a **linear model** linking the observed variable to explanatory
  variables (the fixed effects);
- a **spatial Gaussian process** capturing spatial auto-correlation. Its
  range (and possibly its anisotropy) can vary in space, as a function
  of covariates and/or of a Predictive Process (PP);
- an **independent Gaussian noise**. Its variance can vary in space too
  (heteroscedasticity).

The model is fitted with MCMC, using a Vecchia approximation to scale to
large data sets.

The package works in two modes, shown in the diagrams below.

**1. Model validation: choose the right model and parameters.** Split
your data into a train set and test sets with
[`splitData()`](https://sebastiencoube.github.io/GeoNonStat/reference/splitData.md).
Fit candidate models on the train set (for example with or without a
non-stationary range, or with different Predictive Processes for the
noise). Then compare their predictive scores on the test sets with
[`estimate()`](https://sebastiencoube.github.io/GeoNonStat/reference/estimate.md)
and [`predict()`](https://rdrr.io/r/stats/predict.html). There are two
test sets: “close” test points are interpolated among the train data,
and “far” test points come from whole spatial clusters removed from the
train data. Together they show whether a model generalizes or overfits.

**2. Inference and prediction: fit the model, then predict at new
locations.** Once the model is chosen, fit it on all the data. Then use
[`estimate()`](https://sebastiencoube.github.io/GeoNonStat/reference/estimate.md)
to get parameter estimates and maps at the observed locations, and
[`predict()`](https://rdrr.io/r/stats/predict.html) to predict the
field, the fitted values, the noise variance and the range at new,
unobserved locations.

| Workflow of a model validation with train/test split | Workflow of a model inference on full data and prediction on new locations |
|----|----|
| ![Workflow of a model validation with train/test split](schema_workflow_validation.png) | ![Workflow of a model inference on full data and prediction on new locations](schema_workflow_inference.png) |

This vignette goes through the whole workflow: data preparation, model
setup, MCMC run, estimation, prediction, model comparison and
visualization.

``` r

library(GeoNonStat)
```

## Data preparation

### Data format

`GeoNonStat` needs:

- `observed_locs`: a 2-column matrix of spatial coordinates. Several
  observations can share the same location;
- `observed_field`: a numeric vector, the observed variable;
- `X` (optional): a `data.frame` of covariates for the fixed effects;
- `noise_X` (optional): a `data.frame` of covariates explaining the
  noise variance;
- `range_X` (optional): a `data.frame` of covariates explaining the
  range of the spatial process.

All covariates must have one row per observation.

For this vignette we simulate a data set of 7500 observations on 7000
distinct locations, with a clearly non-stationary field: the range
varies in space and with the first coordinate, and the noise variance
varies in space. The functions
[`createGnsSimulator()`](https://sebastiencoube.github.io/GeoNonStat/reference/createGnsSimulator.md),
[`createGnsSimulatorParameters()`](https://sebastiencoube.github.io/GeoNonStat/reference/createGnsSimulatorParameters.md)
and
[`simulateGnsData()`](https://sebastiencoube.github.io/GeoNonStat/reference/simulateGnsData.md)
simulate data from the model.

``` r

set.seed(1)
n_obs <- 7500
n_locs <- 7000
locs <- cbind(runif(n_locs), runif(n_locs))
# some locations are observed several times
locs <- locs[c(seq(n_locs), sample(seq(n_locs), n_obs - n_locs, replace = TRUE)), ]

simulation_vecchia <- createVecchia(locs, m = 10)

# covariates
X <- data.frame(
  X1 = simulation_vecchia$observed_locs[, 1] + rnorm(n_obs),
  X2 = rnorm(n_obs),
  X3 = rnorm(n_obs)
)

simulation_PP <- createPP(simulation_vecchia, matern_range = .5, plot = FALSE)
#> Finding knots number using marginal variance loss criterion
#> Trying 8 knots
#> knot placement done by default using k-means

gns_simulator <- createGnsSimulator(
  vecchia_approx = simulation_vecchia,
  X = X,
  noise_X = X,
  noise_PP = simulation_PP,
  range_X = NULL,
  range_PP = simulation_PP,
  anisotropic = TRUE,
  matern_smoothness = 1.5
)

# non-stationary range, little noise
true_params <- createGnsSimulatorParameters(
  gns_simulator,
  range_PP_log_var = c(-1, -1),
  noise_intercept = -2,
  noise_PP_log_var = 2,
  field_log_var = 1,
  verbose = FALSE
)
true_params$X_coeff[] <- 0
true_params$range_X_coeff[1, 1] <- -3

fake_data <- simulateGnsData(gns_simulator = gns_simulator,
                             gns_params = true_params,
                             num_threads = 1)

observed_locs <- fake_data$observed$locs
observed_field <- fake_data$observed$observed_field
Xfield <- fake_data$observed$X
Xnoise <- fake_data$observed$noise_X
```

[`plotPointillistPainting()`](https://sebastiencoube.github.io/GeoNonStat/reference/plotPointillistPainting.md)
plots a variable observed at irregular locations:

``` r

plotPointillistPainting(observed_locs, observed_field, main = "Observed field")
```

![](Vignette_files/figure-html/observed-field-1.png)

### Train/test split

To evaluate the model, split the data into a train set and test sets
with
[`splitData()`](https://sebastiencoube.github.io/GeoNonStat/reference/splitData.md).
With enough observations,
[`splitData()`](https://sebastiencoube.github.io/GeoNonStat/reference/splitData.md)
makes two test sets:

- `test_close`: observations drawn at random among the locations that
  are not “far”. They measure how well the model interpolates;
- `test_far`: whole spatial clusters removed from the train data. They
  measure how well the model predicts away from the observations.

``` r

traintest <- splitData(
  observed_locs = observed_locs,
  data_list = list(observed_field = observed_field,
                   X = Xfield,
                   noise_X = Xnoise)
)
#> Summary of split data
#> [1] "Train test split of a spatial data set with 7500 observations on 7000 distinct spatial locations"
#>            spatial locations observations
#> train                   5744         6155
#> test_close               638          689
#> test_far                   7            7
#> discarded                611          649
#> total                   7000         7500
```

![](Vignette_files/figure-html/split-1.png)

## Setup GeoNonStat

### Vecchia approximation

The Vecchia approximation makes the Gaussian process tractable by
conditioning each location on its `m` nearest neighbors only. A larger
`m` is more accurate but slower; `m` = 5 is a bit rough, `m` = 10 is
usually enough.

``` r

my_vecchia <- createVecchia(traintest$train$observed_locs, m = 6)
```

### (Optional) Predictive Processes for spatially variable parameters

The noise variance and the range can vary in space through a Predictive
Process (PP), a low-rank spatial process defined on a set of knots.

- For the noise, it is always a good idea to start with a PP.
- For the range, a PP is worth trying when there are more than about
  5000 observations.

If the log-variance of a PP collapses to very low values during the
MCMC, run the model again without that PP.

``` r

my_PP <- createPP(
  vecchia_approx = my_vecchia,
  matern_range = .5,
  plot = TRUE
)
#> Finding knots number using marginal variance loss criterion
#> Trying 8 knots
#> knot placement done by default using k-means
#> 2.6% of marginal variance on average is lost with the use of a PP.
#> This is great !
```

![](Vignette_files/figure-html/PP-1.png)![](Vignette_files/figure-html/PP-2.png)

### GeoNonStat itself

[`GeoNonStat()`](https://sebastiencoube.github.io/GeoNonStat/reference/GeoNonStat.md)
gathers the data, the Vecchia approximation, the PPs and the model
options, and initializes the MCMC chains.

``` r

myobj <- GeoNonStat(
  vecchia_approx = my_vecchia,
  data_list = traintest$train$data_list,
  matern_smoothness = 1.5,
  anisotropic = TRUE,
  n_chains = 3,
  noise_PP = my_PP,
  noise_log_scale_bounds = c(-8, 3),
  range_PP = my_PP
)
#> The log - marginal variance (log_scale) bounds for the PP who describes the range parameters were automatically set to (-4, 3)
#> Setup done, 0.597971439361572 s elapsed
summary(myobj)
#> GeoNonStat object with:
#>  6155 observations on 5744 distinct locations
#> and 3 variable(s) (+ intercept) who explain the interest variable through linear effects.
#> 
#> ### Noise model ###
#> Non stationary with 3 explanatory variable(s) (+ intercept) and a PP with range = 0.5 
#> 
#> ### Gaussian Process range model ###
#> Anisotropic
#> Non stationary with 0 explanatory variable(s) (+ intercept) and a PP with range = 0.5 
#> 
#> ### MCMC ###
#> 0 MCMC iterations already run.
```

## MCMC run

### Parallel setup

The chains run through the [future](https://future.futureverse.org/)
framework: choose how they are run with
[`future::plan()`](https://future.futureverse.org/reference/plan.html).

``` r

if (parallelly::supportsMulticore()) {
  future::plan(future::multicore, workers = 3)   # one worker per chain
} else {
  future::plan(future::multisession, workers = 3)
}
```

Use `future::plan(future::sequential)` to run the chains one after the
other. The argument `n_threads_per_chain` of the MCMC functions sets the
number of threads used inside each chain.

### Launching MCMC

#### Fixed number of iterations

[`GeoNonStatMcmc()`](https://sebastiencoube.github.io/GeoNonStat/reference/GeoNonStatMcmc.md)
runs a given number of iterations on each chain:

``` r

myobj <- GeoNonStatMcmc(myobj, n_iterations = 100, n_threads_per_chain = 2)
```

#### Runs until conditions are satisfied

[`automaticMcmc()`](https://sebastiencoube.github.io/GeoNonStat/reference/automaticMcmc.md)
runs iterations by steps of `iter_per_step` until every parameter
reaches an effective sample size (ESS) of `satisfying_ESS` and a
Gelman-Rubin R-hat below `satisfying_Gelman_Rubin`. With
`save_checkpoint_model`, the object is saved after each step under the
indicated file name, so a long run can be resumed.

``` r

myobj <- automaticMcmc(
  myobj,
  n_threads_per_chain = 2,
  iter_per_step = 200,
  satisfying_ESS = 100,
  satisfying_Gelman_Rubin = 1.1
)
```

### Convergence diagnostics

[`plotRecords()`](https://sebastiencoube.github.io/GeoNonStat/reference/plotRecords.md)
draws the trace of the high-level parameters for each chain (the first
`burn_in` proportion of iterations is removed):

``` r

plotRecords(myobj)
#> Plot beta
```

![](Vignette_files/figure-html/trace-1.png)

    #> Plot range_beta range

![](Vignette_files/figure-html/trace-2.png)

    #> Plot range_beta aniso1

![](Vignette_files/figure-html/trace-3.png)

    #> Plot range_beta aniso2

![](Vignette_files/figure-html/trace-4.png)

    #> Plot noise_beta (on 2 plots)

![](Vignette_files/figure-html/trace-5.png)![](Vignette_files/figure-html/trace-6.png)

    #> Plot field_log_var

![](Vignette_files/figure-html/trace-7.png)

    #> Plot range_log_scale

![](Vignette_files/figure-html/trace-8.png)

    #> Plot noise_log_scale

![](Vignette_files/figure-html/trace-9.png)

    #> ... 9 plots produced.

[`mcmcDiags()`](https://sebastiencoube.github.io/GeoNonStat/reference/mcmcDiags.md)
gives the ESS (Effective Sample Size, the bigger the better) and the
Gelman-Rubin R-hat (The closer to 1 the better) of each parameter, and
the worst values. Note that the current run has very unsatisfying
diagnostics.

``` r

diags <- mcmcDiags(myobj, verbose = FALSE)
diags$worst
#>           criterium worst value           which_worst
#> 1               ess   min  4.21 range_beta range PP_6
#> 2 Point.est..Gelman   max  4.53 range_beta range PP_7
#> 3 Upper.C.I..Gelman   max  9.01 range_beta range PP_7
```

### Appending MCMC iterations to an existing object

Both MCMC functions start from the last state of the chains, and add the
new iterations to the existing ones. To run more iterations, just call
them again on the output:

``` r

myobj <- GeoNonStatMcmc(myobj, n_iterations = 100, n_threads_per_chain = 2)
```

## Statistical estimation

[`estimate()`](https://sebastiencoube.github.io/GeoNonStat/reference/estimate.md)
summarizes the MCMC records (after removing the burn-in) and computes
model comparison scores on the train data.

``` r

myest <- estimate(myobj)
```

``` r

names(myest)
#> [1] "summaries" "scores"
names(myest$summaries)
#> [1] "hyperparameters"  "at_observed_locs"
```

### High level parameters estimation: range, field var, noise var, regression coefficients

``` r

names(myest$summaries$hyperparameters)
#> [1] "beta"              "range_beta range"  "range_beta aniso1"
#> [4] "range_beta aniso2" "noise_beta"        "field_log_var"    
#> [7] "range_log_scale"   "noise_log_scale"
myest$summaries$hyperparameters$noise_beta
#>                 mean     sd    median  q 2.5% q 97.5%
#> (Intercept) -1.97000 0.5110 -1.990000 -2.9400 -1.0800
#> X1           0.03100 0.0415  0.033700 -0.0402  0.1170
#> X2          -0.00457 0.0358 -0.004600 -0.0774  0.0680
#> X3           0.00129 0.0372 -0.000406 -0.0811  0.0805
#> PP_1        -2.89000 0.6110 -2.800000 -4.0800 -1.7200
#> PP_2         4.08000 0.3070  4.130000  3.4600  4.6500
#> PP_3        -3.18000 0.5090 -3.290000 -3.8100 -1.6700
#> PP_4         0.70800 1.8400  0.083300 -1.3700  5.0900
#> PP_5        -0.22500 0.6150 -0.162000 -1.4100  0.8770
#> PP_6        -4.25000 2.1400 -5.240000 -6.5600  0.5630
#> PP_7         2.03000 0.6270  2.020000  0.9120  3.1800
#> PP_8         5.72000 1.1600  5.450000  3.8300  7.9500
myest$summaries$hyperparameters$range_beta
#> NULL
myest$summaries$hyperparameters$beta
#>                  mean      sd   median   q 2.5% q 97.5%
#> (Intercept)  0.060800 0.08190  0.06400 -0.10100 0.23600
#> X1           0.000989 0.00321  0.00118 -0.00523 0.00693
#> X2          -0.001960 0.00371 -0.00259 -0.00784 0.00584
#> X3           0.002880 0.00402  0.00279 -0.00457 0.01020
```

### Local parameters estimation at observed locations

The field, the fixed effects, the fitted values (fixed effects + field),
the noise log-variance and the log-range are estimated at each observed
location:

``` r

names(myest$summaries$at_observed_locs)
#> [1] "field"           "noise_PP"        "field_and_fixed" "fixed"          
#> [5] "noise_log_var"   "range"           "aniso1"          "aniso2"
head(myest$summaries$at_observed_locs$field)
#>        mean    sd median q 2.5% q 97.5%
#> [1,]  0.841 0.111  0.830  0.641   1.090
#> [2,] -0.650 0.221 -0.669 -0.984  -0.185
#> [3,] -0.529 0.137 -0.540 -0.777  -0.268
#> [4,]  2.070 0.118  2.070  1.870   2.340
#> [5,] -0.282 0.254 -0.276 -0.761   0.301
#> [6,]  1.300 0.286  1.260  0.877   1.990
```

## Prediction at unobserved locations

### Local parameters prediction at unobserved locations

[`predict()`](https://rdrr.io/r/stats/predict.html) predicts the local
parameters at new locations. It takes a named list of data sets, each
with `observed_locs` and a `data_list` holding the covariates (`X`,
`noise_X`, `range_X`) used in the model. Here we predict on the two test
sets, and on a regular grid (with arbitrary covariates) that we will use
to draw correlation ellipses.

``` r

grid_locs <- as.matrix(expand.grid(seq(.05, .95, .1), seq(.05, .95, .1)))
grid_X <- data.frame(X1 = grid_locs[, 1], X2 = 0, X3 = 0)
grid <- list(observed_locs = grid_locs,
             data_list = list(X = grid_X, noise_X = grid_X))

predictions <- predict(
  myobj,
  new_data_lists = list(testclose = traintest$test_close,
                        testfar = traintest$test_far,
                        grid = grid),
  num_threads = 2
)
```

``` r

names(predictions$testclose$summaries)
#> [1] "field"           "noise_log_var"   "fixed"           "field_and_fixed"
#> [5] "range"           "observed_field"  "aniso1"          "aniso2"
```

## Model comparison

The scores (squared error, predictive density, CRPS…) are computed per
observation, then aggregated. They can be used to compare models fitted
on the same data, for example a stationary and a non-stationary model.

### Training error using the estimate function

``` r

myest$scores$aggregated
#>       95% coverage               CRPS predictive density      squared error 
#>               1.00               0.13               0.33               0.11
```

### Prediction error using the predict function: close and far prediction error

Scores are only computed for data sets with an observed field. The far
prediction error is usually larger, and is a good guard against
overfitting.

``` r

predictions$testclose$scores$aggregated
#>       95% coverage               CRPS predictive density      squared error 
#>               0.96               0.28              -0.53               0.35
predictions$testfar$scores$aggregated
#>       95% coverage               CRPS predictive density      squared error 
#>               0.86               1.00              -3.20               2.90
```

## Visualization

### Plot a spatial field with irregular coordinates

#### For observed data with plotPointillistPainting

``` r

plotPointillistPainting(traintest$train$observed_locs,
                        traintest$train$data_list$observed_field,
                        main = "Observed field (train)")
```

![](Vignette_files/figure-html/viz-observed-1.png)

#### For estimated local parameters at observed locations with plotEstimation

Choose the parameter with `which_parameter` (one of
`names(myest$summaries$at_observed_locs)`) and the summary with
`which_summary` (one of the column names of the summary table).

``` r

plotEstimation(myobj, myest, which_parameter = "field", which_summary = "mean")
```

![](Vignette_files/figure-html/viz-estimation-1.png)

``` r

plotEstimation(myobj, myest, which_parameter = "noise_log_var", which_summary = "mean")
```

![](Vignette_files/figure-html/viz-estimation-2.png)

#### For predicted local parameters at unobserved locations with plotPrediction

``` r

plotPrediction(predictions$testclose, which_parameter = "field", which_summary = "mean")
```

![](Vignette_files/figure-html/viz-prediction-1.png)

#### Correlation ellipses

Correlation ellipses show the range and the anisotropy of the field. The
ellipse contour is where the correlation with the ellipse center drops
to `correlation_level` (so the larger the level, the smaller the
ellipse).

``` r

plotEstimation(myobj, myest, which_parameter = "field", which_summary = "mean")
drawEllipses(myobj, predictions$grid, correlation_level = 0.5)
```

![](Vignette_files/figure-html/viz-ellipses-1.png)
