# Creates a conditioning matrix from a default prior Fisher and an empirical Fisher matrix

Creates a conditioning matrix from a default prior Fisher and an
empirical Fisher matrix

## Usage

``` r
condMat(
  empirical_fisher,
  prior_fisher,
  iter,
  iter_start,
  begin = 400,
  end = 600
)
```

## Arguments

- empirical_fisher:

  an empirical Fisher matrix

- prior_fisher:

  a prior Fisher matrix

- iter:

  current iteration

- iter_start:

  starting iteration

- begin:

  beginning of transition from prior to empirical

- end:

  end of transition from prior to empirical

## Value

a triangular conditioning matrix

## Examples

``` r

condMat(diag(runif(10)), diag(runif(10)), 300, 1, 50, 400)
#>           [,1]     [,2]    [,3]     [,4]     [,5]     [,6]     [,7]     [,8]
#>  [1,] 5.696361 0.000000 0.00000 0.000000 0.000000 0.000000 0.000000 0.000000
#>  [2,] 0.000000 8.181355 0.00000 0.000000 0.000000 0.000000 0.000000 0.000000
#>  [3,] 0.000000 0.000000 2.08933 0.000000 0.000000 0.000000 0.000000 0.000000
#>  [4,] 0.000000 0.000000 0.00000 2.479715 0.000000 0.000000 0.000000 0.000000
#>  [5,] 0.000000 0.000000 0.00000 0.000000 2.576877 0.000000 0.000000 0.000000
#>  [6,] 0.000000 0.000000 0.00000 0.000000 0.000000 5.465198 0.000000 0.000000
#>  [7,] 0.000000 0.000000 0.00000 0.000000 0.000000 0.000000 8.251351 0.000000
#>  [8,] 0.000000 0.000000 0.00000 0.000000 0.000000 0.000000 0.000000 2.566709
#>  [9,] 0.000000 0.000000 0.00000 0.000000 0.000000 0.000000 0.000000 0.000000
#> [10,] 0.000000 0.000000 0.00000 0.000000 0.000000 0.000000 0.000000 0.000000
#>           [,9]    [,10]
#>  [1,] 0.000000 0.000000
#>  [2,] 0.000000 0.000000
#>  [3,] 0.000000 0.000000
#>  [4,] 0.000000 0.000000
#>  [5,] 0.000000 0.000000
#>  [6,] 0.000000 0.000000
#>  [7,] 0.000000 0.000000
#>  [8,] 0.000000 0.000000
#>  [9,] 3.782342 0.000000
#> [10,] 0.000000 2.652986
```
