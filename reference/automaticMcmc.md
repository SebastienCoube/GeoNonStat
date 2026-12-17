# Run the MCMC on a \`GeoNonStat\` object, but will stop automatically if required conditions are satisfied

Run the MCMC on a \`GeoNonStat\` object, but will stop automatically if
required conditions are satisfied

## Usage

``` r
automaticMcmc(
  object,
  n_threads_per_chain = 5,
  satisfying_ESS = 100,
  satisfying_Gelman_Rubin = 1.1,
  iter_per_step = 500,
  burn_in = 0.3,
  verbose = T,
  save_checkpoint_model = NULL,
  save_checkpoint_plots = NULL
)
```

## Arguments

- object:

  an object of class \`GeoNonStat\`

- n_threads_per_chain:

  numeric, number of threads by markov chain, default to 5

- satisfying_ESS:

  numeric, ESS to satisfy, default to 100

- satisfying_Gelman_Rubin:

  numeric, Gelman_Rubin criteria to satisfy, default to 1.1,

- iter_per_step:

  numeric, iterations per step before recomputing the criteriums.
  Default to 500.

- burn_in:

  numeric, value, between 0 and 1. Gives the proportion of first records
  that should be removed before computing diagnostics. Default to 0.1

- verbose:

  logical, default to TRUE. Should additional informations be printed ?

- save_checkpoint_model:

  character, default to NULL. Path and name of the file to save model at
  checkpoints. If NULL, no model saved at checkpoints.

- save_checkpoint_plots:

  character, default to NULL. Path and name of the file to save plots at
  checkpoints. If NULL, no plot saved at checkpoints.

## Value

a GeoNonStat object, with updated state (last state by chain) and
records (params records for all iterations, by chain)

## Details

The MCMC is run using \[future::plan()\].


       # For no parallelisation use :
       future::plan(future::sequential)
       # For multisession or multicore (prefered):
       if (parallelly::supportsMulticore()) {
         future::plan(future::multicore, workers = n_chains_in_parallel)
         future::plan(future::multisession, workers = n_chains_in_parallel)
       }
    You can see `?future::plan` to define your plan more precisely.

## Examples

``` r
if (FALSE) { # \dontrun{
# Testing with bad criteria so it run fast. 
processedGns <- automaticMcmc(
  object = gnsDemo,
  n_threads_per_chain = 1, # example in sequential
  iter_per_step=100, 
  satisfying_ESS = 4, 
  satisfying_Gelman_Rubin = 30
)
} # }
```
