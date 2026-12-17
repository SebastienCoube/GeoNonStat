# Is a numeric included in an interval ?

Is a numeric included in an interval ?

## Usage

``` r
inBounds(bounds, x, includeBounds = FALSE)
```

## Arguments

- bounds:

  Numeric of length 2, bounds of the interval.

- x:

  a numeric value to test (or a vector, or a matrix)

- includeBounds:

  logical (of length 1 or 2). Are the bounds included in the interval ?

## Value

a logical value, of same length as x

## Examples

``` r
inBounds(c(0, 12), 0, includeBounds = FALSE)
#> [1] FALSE
inBounds(c(0, 12), 12, includeBounds = TRUE)
#> [1] TRUE
```
