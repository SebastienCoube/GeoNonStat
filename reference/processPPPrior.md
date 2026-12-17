# Safety checks and automatic treatment of PP objects and their marginal variance bounds

Safety checks and automatic treatment of PP objects and their marginal
variance bounds

## Usage

``` r
processPPPrior(PP = NULL, log_scale_bounds = NULL, parameter_name)
```

## Arguments

- PP:

  a PP object, as given by create_PP

- log_scale_bounds:

  a numeric vector of size 2 indicating the lower and upper PP
  log-variance bounds

- parameter_name:

  a character string indicating the number of the parameter, used for
  prints

## Examples

``` r
set.seed(42)
vecchia_approx <- createVecchia(cbind(runif(100), runif(100)), 10)
myPP <- createPP(vecchia_approx, plot=FALSE)
#> Finding knots number using marginal variance loss criterion 
#> Trying 8 knots
#> knot placement done by default using k-means
#> Matern range set to  0.274 25 % of the space pseudo-diameter
#> Trying 16 knots
#> knot placement done by default using k-means
#> Matern range set to  0.268 25 % of the space pseudo-diameter
#> Trying 32 knots
#> knot placement done by default using k-means
#> Matern range set to  0.277 25 % of the space pseudo-diameter
PPPP <- processPPPrior(myPP, c(1, 2), "example")
```
