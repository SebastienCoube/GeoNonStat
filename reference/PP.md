# Create a Predictive Process (PP)

Creates an object of class \`PP\`, a low-rank predictive process used as
a prior to describe spatial variations of nonstationary covariance
parameters.

## Usage

``` r
createPP(
  vecchia_approx,
  matern_range = NULL,
  knots = NULL,
  reorder_knots = TRUE,
  plot = TRUE,
  verbose = TRUE
)

# S3 method for class 'PP'
summary(object, ...)

# S3 method for class 'PP'
plot(x, ..., mar_var_loss = TRUE, samples = TRUE, separate = FALSE)
```

## Arguments

- vecchia_approx:

  an object created by \`vecchia_approx()\`

- matern_range:

  numeric (optional). Matern range parameter for the PP. If \`NULL\`, a
  default value is inferred from spatial locations.

- knots:

  Either: \* a matrix of spatial knots, \* a positive integer (number of
  knots, determined via k-means), or \* \`NULL\` (default) - in which
  case a default number and placement of knots is used.

- reorder_knots:

  logical, default to FALSE. Should knots be reordered ? If so, the
  knots will be reordered using \`GpGp::order_maxmin\`

- plot:

  logical, whether to produce diagnostic plots (default \`TRUE\`).

- verbose:

  logical, default to TRUE. print the diagnostic of var loss ?

- object:

  an object of class `PP`

- ...:

  additional arguments (unused)

- x:

  an object of class PP, create with \`createPP\`

- mar_var_loss:

  boolean, default to TRUE. Should loss of marginal variance be computed
  and plotted ?

- samples:

  logical, default to TRUE. Also show samples that could be produced by
  the PP ?

- separate:

  logical(default to FALSE). Should the plots be printed separately ?

## Value

An object of class \`PP\`.

## Examples

``` r
set.seed(42)
vecchia_approx <- createVecchia(cbind(runif(10000), runif(10000)), 10)
# automatic
pepito <- createPP(vecchia_approx)
#> Finding knots number using marginal variance loss criterion 
#> Trying 8 knots
#> knot placement done by default using k-means
#> Matern range set to  0.228 25 % of the space pseudo-diameter
#> Trying 16 knots
#> knot placement done by default using k-means
#> Matern range set to  0.272 25 % of the space pseudo-diameter
#> Trying 32 knots
#> knot placement done by default using k-means
#> Matern range set to  0.294 25 % of the space pseudo-diameter
#> 1.3% of marginal variance on average is lost with the use of a PP.
#> This is great !


if (FALSE) { # \dontrun{
# choosing manually Matern range, too small wrt number of knots
pepito <- createPP(vecchia_approx, matern_range = .1)
# choosing manually Matern range, way too small wrt number of knots
pepito <- createPP(vecchia_approx, matern_range = .01)
# choosing manually number of knots in order to adjust to Matern range
pepito <- createPP(vecchia_approx, knots = 1000, matern_range = .1)
# choosing manually number of knots, but picking too few for default Matern range
pepito <- createPP(vecchia_approx, knots = 20)
# choosing manually Matern range in order to adjust to the number of knots
pepito <- createPP(vecchia_approx, knots = 20, matern_range = .5)
# inputing an user-specified grid of knots
pepito <- createPP(vecchia_approx,
  knots = as.matrix(
    expand.grid(
      seq(-.05, 1.05, .05),
      seq(-.05, 1.05, .05)
    )
  )
)
# inputing an user-specified grid of knots in order to adjust to small Matern range
pepito <- createPP(vecchia_approx,
  knots = as.matrix(
    expand.grid(
      seq(-.05, 1.05, .05),
      seq(-.05, 1.05, .05)
    )
  ),
  matern_range = .1
)
pepito <- createPP(vecchia_approx,
  knots = as.matrix(
    expand.grid(
      seq(-.05, 1.05, .05),
      seq(-.05, 1.05, .05)
    )
  ),
  matern_range = .05
)
pepito <- createPP(vecchia_approx,
  knots = as.matrix(
    expand.grid(
      seq(-.05, 1.05, .025),
      seq(-.05, 1.05, .025)
    )
  ),
  matern_range = .05
)
} # }
set.seed(42)
vecchia_approx <- createVecchia(cbind(runif(100), runif(100)), 10)
pepito <- createPP(vecchia_approx, plot = FALSE)
#> Finding knots number using marginal variance loss criterion 
#> Trying 8 knots
#> knot placement done by default using k-means
#> Matern range set to  0.274 25 % of the space pseudo-diameter
#> Trying 16 knots
#> knot placement done by default using k-means
#> Matern range set to  0.268 25 % of the space pseudo-diameter
#> Trying 32 knots
#> knot placement done by default using k-means
#> Matern range set to  0.277 25 % of the space pseudo-diameter
summary(pepito)
#> Object of class 'PP' with 32 knots, based on 100 locations, matern range = 0.2769314
#> 0.9% of marginal variance on average is lost with the use of a PP.
#> This is great !
set.seed(42)
vecchia_approx <- createVecchia(observed_locs = cbind(runif(10000), runif(10000)), 10)
pepito <- createPP(vecchia_approx, plot = FALSE)
#> Finding knots number using marginal variance loss criterion 
#> Trying 8 knots
#> knot placement done by default using k-means
#> Matern range set to  0.228 25 % of the space pseudo-diameter
#> Trying 16 knots
#> knot placement done by default using k-means
#> Matern range set to  0.272 25 % of the space pseudo-diameter
#> Trying 32 knots
#> knot placement done by default using k-means
#> Matern range set to  0.294 25 % of the space pseudo-diameter
plot(pepito)
#> 1.3% of marginal variance on average is lost with the use of a PP.
#> This is great !

```
