# Initialize transition kernels

transition kernel variance is given as the log can be used in both
stationary and nonstationary cases respectively as a random walk
Metropolis or MALA step size have an ancillary and a sufficient version
when applicable range description

## Usage

``` r
processTransitionKernels(init = -4)
```

## Arguments

- init:

  a numeric value, default to -4

## Value

a list

## Examples

``` r
processTransitionKernels()
#> $range_log_scale_sufficient
#> [1] -4
#> 
#> $range_log_scale_ancillary
#> [1] -4
#> 
#> $range_beta_sufficient
#> [1] -4
#> 
#> $range_beta_ancillary
#> [1] -4
#> 
#> $field_log_var_ancillary
#> [1] -4
#> 
#> $field_log_var_sufficient
#> [1] -4
#> 
#> $noise_beta_mala
#> [1] -4
#> 
#> $noise_log_scale
#> [1] -4
#> 
```
