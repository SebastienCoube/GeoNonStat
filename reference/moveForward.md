# MALA forward step

MALA forward step

## Usage

``` r
moveForward(stepsize, cond_mat, dens_grad, current_params, momentum)
```

## Arguments

- stepsize:

  a positive numeric for the step size

- cond_mat:

  a conditioning matrix

- dens_grad:

  a vector of density of the gradient at the current value of the
  parameters

- current_params:

  a vector of current value of the parameters

- momentum:

  a vector of momentum variables

## Value

a vector of updated value of the parameters

## Examples

``` r
moveForward(1, diag(c(1,1,1,1)), rnorm(4), rnorm(4), rnorm(4))
#> [1]  0.09867317 -0.47087979  0.29428579  0.11752747
```
