# Compute prior logarithmic density of a matrix

beta follows a Normal distribution, with independent components.

In the isotropic case, beta has one column. It has 3 categories of rows
:

\- the first row, corresponding to the Intercept.

\- the next rows, corresponding to the rest of the explanatory variables
if there are any.

\- the last rows, corresponding to the PP coefficients if there are any.

For example with `nrow(X)=5` and `n_PP=6` :


                          The mean          The diagonal of the
                         is a vector        variance matrix is
                         with shape :      a vector with shape :

       (Intercept)      beta_0_mean             beta_0_var
               X    |-       0                     0.01
               X    |        0                     0.01
               X   -|        0                     0.01
               X    |        0                     0.01
               X    |        0                     0.01
              PP    |        0            exp(range_log_scale)
              PP    |        0            exp(range_log_scale)
              PP   -|        0            exp(range_log_scale)
              PP    |        0            exp(range_log_scale)
              PP    |        0            exp(range_log_scale)
              PP    |        0            exp(range_log_scale)

In the anisotropic case, beta has 3 columns, one for the Range, two for
the Anisotropy The categories of rows are the same as in the Isotropic
case.

The mean and the diagonal of the variance matrix are stored under the
shape of matrices with 3 columns, like beta.


                                        mean                                                 variance

                         (range)      (aniso)    (aniso)

       (Intercept)      beta_0_mean      0           0              beta_0_var                  0.01                      0.01
                    |-       0           0           0                 0.01                     0.01                      0.01
                    |        0           0           0                 0.01                     0.01                      0.01
               X   -|        0           0           0                 0.01                     0.01                      0.01
                    |        0           0           0                 0.01                     0.01                      0.01
                    |_       0           0           0                 0.01                     0.01                      0.01
                    |-       0           0           0        exp(range_log_scale[1])  exp(range_log_scale[2])   exp(range_log_scale[2])
                    |        0           0           0        exp(range_log_scale[1])  exp(range_log_scale[2])   exp(range_log_scale[2])
               PP  -|        0           0           0        exp(range_log_scale[1])  exp(range_log_scale[2])   exp(range_log_scale[2])
                    |        0           0           0        exp(range_log_scale[1])  exp(range_log_scale[2])   exp(range_log_scale[2])
                    |        0           0           0        exp(range_log_scale[1])  exp(range_log_scale[2])   exp(range_log_scale[2])
                    |_       0           0           0        exp(range_log_scale[1])  exp(range_log_scale[2])   exp(range_log_scale[2])

## Usage

``` r
betaPriorLogDens(beta, n_PP, beta0_mean, beta0_var, log_scale)
```

## Arguments

- beta:

  a numeric matrix, with 1 (isotropic case) or 3 (anisotropic case)
  columns

- n_PP:

  number of PP

- beta0_mean:

  numeric value, mean of beta_0

- beta0_var:

  numeric value, mean of beta_0

- log_scale:

  numeric vector of length 1 for a 1 column beta matrix and length 2 for
  a 3 column beta matrix

## Value

a numeric value

## Examples

``` r
betaPriorLogDens(
  beta = matrix(rnorm(300), 100, ncol = 3),
  n_PP = 90,
  beta0_mean = -5,
  beta0_var = 2,
  log_scale = c(-3, -2)
)
#> [1] -2030.177
```
