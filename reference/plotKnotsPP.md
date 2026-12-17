# Plot the knots and the spatial locations of a PP

Plot the knots and the spatial locations of a PP

## Usage

``` r
plotKnotsPP(x, mar_var_loss = NULL, show_knots = TRUE)
```

## Arguments

- x:

  an object of class PP, create with \`createPP\`

- mar_var_loss:

  optional, the var loss computed by \`varLossPP\`

- show_knots:

  logical, default to TRUE. Should the knots be plotted ?

## Examples

``` r
set.seed(42)
observed_locs <- cbind(runif(1000), runif(1000))
observed_locs <- observed_locs[ceiling(nrow(observed_locs) * runif(3000)), ]
vecchia_approx <- createVecchia(observed_locs)
pepito <- createPP(vecchia_approx, plot = FALSE)
#> Finding knots number using marginal variance loss criterion 
#> Trying 8 knots
#> knot placement done by default using k-means
#> Matern range set to  0.235 25 % of the space pseudo-diameter
#> Trying 16 knots
#> knot placement done by default using k-means
#> Matern range set to  0.268 25 % of the space pseudo-diameter
#> Trying 32 knots
#> knot placement done by default using k-means
#> Matern range set to  0.292 25 % of the space pseudo-diameter
plotKnotsPP(pepito)
```
