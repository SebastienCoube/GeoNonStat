# Moves PP coefficients if a new log scale parameter is proposed

Moves PP coefficients if a new log scale parameter is proposed

## Usage

``` r
movePPCoeff(beta, log_scale, new_log_scale, n_knots)
```

## Arguments

- beta:

  matrix of beta coefs

- log_scale:

  numerical vector of length 2

- new_log_scale:

  numerical vector of length 2

- n_knots:

  numerical value, number of knots (in beta rows)

## Value

a matrix

## Examples

``` r
# Testing coherence of logScaleDensGrad formula and movePPCoeff
range_beta <- matrix(rnorm(30), 10)
range_log_scale <- c(-1, -3)
new_range_log_scale <- range_log_scale + 1e-6
new_range_beta <- movePPCoeff(range_beta, range_log_scale, new_range_log_scale, 9)
# plot((new_range_beta -range_beta)[-1,]*1e6, .5*range_beta[-1,])
```
