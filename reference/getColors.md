# Function to get a color vector to map values of a numerical vector.

Function to get a color vector to map values of a numerical vector.

## Usage

``` r
getColors(x, alpha = FALSE)
```

## Arguments

- x:

  a numerical vector

- alpha:

  logical, default to TRUE. Add transparency to colors ?

## Value

a vector of colors of length \`length(x)\`

## Examples

``` r
getColors(c(1, 2, 3))
#> [1] "#B10026" "#D8806C" "#FFFFB2"
```
