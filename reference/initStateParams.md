# Initiate a NA vector of matrix of the same size as the param given

Initiate a NA vector of matrix of the same size as the param given

## Usage

``` r
initStateParams(stateParams)
```

## Arguments

- stateParams:

  a list of vector or a matrix

## Value

a list of vector or a matrix

## Examples

``` r
initStateParams(list(
  rnorm(20),
  matrix(rnorm(20), ncol = 4)
))
#> [[1]]
#>  [1] NA NA NA NA NA NA NA NA NA NA NA NA NA NA NA NA NA NA NA NA
#> 
#> [[2]]
#>      [,1] [,2] [,3] [,4]
#> [1,]   NA   NA   NA   NA
#> [2,]   NA   NA   NA   NA
#> [3,]   NA   NA   NA   NA
#> [4,]   NA   NA   NA   NA
#> [5,]   NA   NA   NA   NA
#> 
```
