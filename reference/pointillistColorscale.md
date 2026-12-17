# Plot the scale of colors for a given variable

Plot the scale of colors for a given variable

## Usage

``` r
pointillistColorscale(field, scalename = "", n = 50, rel_x = c(0.01, 0.07))
```

## Arguments

- field:

  numerical vector, interest variable to define color of points

- scalename:

  vector, default to ""

## Value

a plot

## Examples

``` r
pointillistColorscale(field = c(1, 2, 3))
#> Error in graphics::rect(x0, ys[-(n + 1)], x1, ys[-1], col = getColors(1:n),     border = 0.3): plot.new has not been called yet
```
