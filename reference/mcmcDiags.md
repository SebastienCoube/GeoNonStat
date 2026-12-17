# summary of MCMC diagnostics

summary of MCMC diagnostics

## Usage

``` r
mcmcDiags(object, burn_in = 0.3, verbose = TRUE, keep = "nofield")
```

## Arguments

- object:

  a GeoNonStat object

- burn_in:

  numeric, value, between 0 and 1. Gives the proportion of first records
  that should be removed. Default to 0.1

## Value

a list of two data.frames

## Examples

``` r
MCMC_diags <- mcmcDiags(processedGnsDemo)
#> Summary of diagnostics
#>       ess         Point.est..Gelman Upper.C.I..Gelman
#>  Min.   : 3.890   Min.   : 1.020    Min.   : 1.120   
#>  1st Qu.: 9.235   1st Qu.: 1.675    1st Qu.: 3.090   
#>  Median :12.150   Median : 2.695    Median : 5.795   
#>  Mean   :15.408   Mean   : 3.050    Mean   : 6.822   
#>  3rd Qu.:21.050   3rd Qu.: 3.765    3rd Qu.: 9.920   
#>  Max.   :38.100   Max.   :10.200    Max.   :20.000   
#> ----------------------
#>           criterium worst value           which_worst
#> 1               ess   min  3.89 range_beta range PP_1
#> 2 Point.est..Gelman   max 10.20 range_beta range PP_7
#> 3 Upper.C.I..Gelman   max 20.00 range_beta range PP_7
```
