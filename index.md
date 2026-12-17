# GeoNonStat

**Hierarchical Nonstationary Nearest Neighbor Gaussian Process models
for spatial data.**

`GeoNonStat` is an R package for modeling a variable observed at point
locations in a 2D geographic space. It fits a hierarchical Bayesian
model with three components:

- **Fixed effects**: a linear model links the variable to explanatory
  covariates.
- **A spatial Gaussian process**: it captures spatial auto-correlation.
  Its range, and optionally its anisotropy, can vary in space with
  covariates and/or a Predictive Process. This means the field can be
  *non-stationary*.
- **An independent Gaussian noise**: its variance can also vary in space
  (heteroscedasticity).

You set the complexity of the spatial process and of the noise through
an interpretable parametrization. The model is fitted by MCMC. A Vecchia
(Nearest Neighbor Gaussian Process) approximation lets it scale to tens
of thousands of observations.

## Installation

``` r

# install.packages("remotes")
remotes::install_github("SebastienCoube/GeoNonStat")
```

The package contains C++ code (Rcpp / RcppArmadillo), so you need a
working compiler toolchain (Rtools on Windows, Xcode command line tools
on macOS).

## Two ways to use GeoNonStat

The package works in two modes, shown in the diagrams below.

### 1. Model validation: choose the right model and parameters.

Split your data into a train set and test sets with
[`splitData()`](https://sebastiencoube.github.io/GeoNonStat/reference/splitData.md).
Fit candidate models on the train set (for example with or without a
non-stationary range, or with different Predictive Processes for the
noise). Then compare their predictive scores on the test sets with
[`estimate()`](https://sebastiencoube.github.io/GeoNonStat/reference/estimate.md)
and [`predict()`](https://rdrr.io/r/stats/predict.html). There are two
test sets: “close” test points are interpolated among the train data,
and “far” test points come from whole spatial clusters removed from the
train data. Together they show whether a model generalizes or overfits.

![Workflow of a model validation with train/test
split](articles/schema_workflow_validation.png)

Workflow of a model validation with train/test split

### 2. Inference and prediction: fit the model, then predict at new locations.

Once the model is chosen, fit it on all the data. Then use
[`estimate()`](https://sebastiencoube.github.io/GeoNonStat/reference/estimate.md)
to get parameter estimates and maps at the observed locations, and
[`predict()`](https://rdrr.io/r/stats/predict.html) to predict the
field, the fitted values, the noise variance and the range at new,
unobserved locations.

![Workflow of a model inference on full data and prediction on new
locations](articles/schema_workflow_inference.png)

Workflow of a model inference on full data and prediction on new
locations

## Documentation

The vignette walks through the whole workflow on a simulated
non-stationary data set: data preparation, model setup, MCMC,
diagnostics, estimation, prediction, model comparison and visualization.

``` r

vignette("Vignette", package = "GeoNonStat")
```

## Authors

Sébastien Coube-Sisqueille, Elise Maigné and Sudipto Banerjee.

## License

GPL (\>= 3)
