# Plots a spatial variable like a [pointillist painting](https://en.wikipedia.org/wiki/Pointillism), the color intensity being the variable value.

Plots a spatial variable like a [pointillist
painting](https://en.wikipedia.org/wiki/Pointillism), the color
intensity being the variable value.

## Usage

``` r
plotPointillistPainting(
  locs,
  field,
  add = FALSE,
  alpha = TRUE,
  legend = TRUE,
  ...
)
```

## Arguments

- locs:

  numeric matrix of spatial locations

- field:

  numerical vector, interest variable to define color of points

- add:

  logical, default to FALSE. Add on existing plot ?

- alpha:

  logical, default to TRUE. Add transparency to colors ?

- legend:

  logical, default to TRUE. Add legend ?

- ...:

  additional graphical parameters, sent to \`plot\` or, if \`add=TRUE\`,
  to \`points\`

## Value

a plot component (a \`plot\` if \`add == FALSE\`, \`points\` if \`add
==TRUE\`)

## See also

Other useful visualization functions:
[`plotEstimation`](https://sebastiencoube.github.io/GeoNonStat/reference/plotEstimation.md),
[`plotPrediction`](https://sebastiencoube.github.io/GeoNonStat/reference/plotPrediction.md),
[`drawEllipses`](https://sebastiencoube.github.io/GeoNonStat/reference/drawEllipses.md),
[`plot.PP`](https://sebastiencoube.github.io/GeoNonStat/reference/PP.md),
[`plotRecords`](https://sebastiencoube.github.io/GeoNonStat/reference/plotRecords.md)

## Examples

``` r
locs <- matrix(runif(2000), ncol = 2)
plotPointillistPainting(locs = locs, field = rnorm(1000))
```
