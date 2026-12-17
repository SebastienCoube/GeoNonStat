# Finding reverse momentum from a MALA step

Finding reverse momentum from a MALA step

## Usage

``` r
momentumBack(
  current_params,
  proposed_params,
  dens_grad_back,
  cond_mat,
  stepsize
)
```

## Arguments

- current_params:

  a vector of current value of the parameters

- proposed_params:

  a vector of proposed value of the parameters

- dens_grad_back:

  a vector of density of the gradient at the proposed value of the
  parameters

- cond_mat:

  a conditioning matrix

- stepsize:

  a positive numeric for the step size

## Value

a vector of momentum variables

## Examples

``` r
momentumBack(rnorm(4), rnorm(4), rnorm(4), diag(c(1,1,1,1)), 1)
#> [1]  0.6335845  0.2599096 -1.7628069  0.5569433
```
