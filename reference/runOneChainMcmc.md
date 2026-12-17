# Run the MCMC on one chain of a \`GeoNonStat\` object

Run the MCMC on one chain of a \`GeoNonStat\` object

## Usage

``` r
runOneChainMcmc(
  covariates,
  observed_field,
  hierarchical_model,
  vecchia_approx,
  state,
  n_iterations = 100,
  num_threads = 1,
  iter_start
)
```

## Arguments

- covariates:

  The list of covariates obtained with \`processCovariates()\`

- observed_field:

  a vector of observations of the interest variable

- hierarchical_model:

  a hierarchical model (obtained with \`processHierarchicalModel()\`)

- vecchia_approx:

  an object created by \`vecchiaApprox()\`

- state:

  state (from a chain of GeoNonstat object) to update

- n_iterations:

  numeric value, number of iterations of MCMC. Default to 100

- num_threads:

  number of threads. Integer.

- iter_start:

  integer, iteration where to start (if some iterations are already
  computed, begin after the last one)

## Value

a list containing last state and records of parameters for each MCMC
iteration

## Examples

``` r
chain_id <- 1
iter_start <- length(gnsDemo$records$chain_1)
processedChain <-
  runOneChainMcmc(
    covariates = gnsDemo$covariates,
    observed_field = gnsDemo$observed_field,
    hierarchical_model = gnsDemo$hierarchical_model,
    vecchia_approx = gnsDemo$vecchia_approx,
    state = gnsDemo$states[[chain_id]],
    n_iterations = 20,
    num_threads = 1,
    iter_start = iter_start
  )
names(processedChain)
#> [1] "state"          "params_records"
```
