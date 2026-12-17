# Extracts PP coefficients from regression coefficients

Extracts PP coefficients from regression coefficients

## Usage

``` r
getPPCoeff(x, n_knots)
```

## Arguments

- x:

  a numeric matrix

- n_knots:

  a numeric value, number of knots (number of last rows in x that are
  knots)

## Value

a matrix

## Examples

``` r
x <- matrix(rnorm(10), 10)
getPPCoeff(x, 8)
#>            [,1]
#> [1,] -0.7339076
#> [2,] -1.5562333
#> [3,]  0.4495963
#> [4,] -0.8923529
#> [5,]  0.3689175
#> [6,] -0.2727270
#> [7,] -0.9116358
#> [8,]  1.2963580
x <- matrix(rnorm(30), 10)
getPPCoeff(x, 8)
#>            [,1]        [,2]          [,3]
#> [1,] -1.5038828 -0.26363170  0.0002449484
#> [2,]  1.0358192 -0.01152182  1.4544275749
#> [3,]  0.6429960  0.16469222 -2.0992545637
#> [4,] -1.4723930  1.39787056  0.3751548511
#> [5,] -1.6211925 -0.13753469 -0.4203200313
#> [6,] -1.3631816  0.99844557  1.2032935310
#> [7,] -0.1850448 -0.98444076 -0.0813085270
#> [8,]  1.6349872 -0.36642983  0.5397232995
```
