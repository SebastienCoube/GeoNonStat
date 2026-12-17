# Update a Fisher information matrix using gradients and a Metropolis ratio

Update a Fisher information matrix using gradients and a Metropolis
ratio

## Usage

``` r
updateFisher(
  iter,
  iter_start,
  dens_grad,
  dens_grad_back,
  ratio,
  empirical_fisher,
  begin = 250
)
```

## Arguments

- iter:

  current iteration

- iter_start:

  starting iteration

- dens_grad:

  MALA gradient of current parameters

- dens_grad_back:

  MALA gradient of proposed parameters

- ratio:

  log Metropolis ratio

- empirical_fisher:

  an empirical Fisher matrix

- begin:

  beginning of updates

## Value

an updated Fisher matrix

## Examples

``` r
updateFisher(400, 1, rnorm(4), rnorm(4), 0, diag(c(1,1,1,1)), 200)
#>               [,1]         [,2]          [,3]         [,4]
#> [1,]  1.0015490226 -0.001813922  0.0009746946 -0.003316872
#> [2,] -0.0018139223  0.998320107 -0.0004373270  0.001488217
#> [3,]  0.0009746946 -0.000437327  0.9977412281 -0.000799680
#> [4,] -0.0033168718  0.001488217 -0.0007996800  1.000227534
```
