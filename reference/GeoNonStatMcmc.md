# Run the MCMC on a \`GeoNonStat\` object

Run the MCMC on a \`GeoNonStat\` object

## Usage

``` r
GeoNonStatMcmc(
  object,
  n_threads_per_chain = 1,
  n_iterations = 100,
  verbose = T
)
```

## Arguments

- object:

  an object of class \`GeoNonStat\`

- n_threads_per_chain:

  numeric, number of threads by markov chain, default to 5

- n_iterations:

  numeric value, number of iterations of MCMC. Default to 100

- verbose:

  logical, default to TRUE. Should additional informations be printed ?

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
processedGns <- GeoNonStatMcmc(
  gnsDemo,
  n_threads_per_chain = 1, # example in sequential
  n_iterations = 15
)
#> -------- The parallelism on chains is sequential: --------
#>          you can change it by using                        
#>          future::plan(multicore, workers=x)    # if supported 
#>          future::plan(multisession, workers=x) # on Windows or RStudio
#>          future::plan(sequential)              # no parallelism
#> -------- MCMC Running..... --------
```
