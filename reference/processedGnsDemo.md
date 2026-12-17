# GeoNonStat demo data

A S3 GeoNonStat object with nice non-stationarity and little noise.
generated for demonstration and examples purpose. MCMC has already run
on this object.

## Usage

``` r
processedGnsDemo
```

## Format

a GeoNonStat object with 3000 observed locations and field. 15
iterations of MCMC have run on this object.

## Value

A
[`GeoNonStat`](https://sebastiencoube.github.io/GeoNonStat/reference/GeoNonStat.md)
with processed MCMC.

## Details

The data have been generated with the code in
\`data_raw/code_to_generate_example_data.R\`

## Examples

``` r
processedGnsDemo
#> GeoNonStat object with:
#>  750 observations on 700 distinct locations
#> and 3 variable(s) (+ intercept) who explain the interest variable through linear effects.
#> 
#> ### Noise model ###
#> Non stationary with 3 explanatory variable(s) (+ intercept) and a PP with range = 0.25 
#> 
#> ### Gaussian Process range model ###
#> Isotropic
#> Non stationary with 0 explanatory variable(s) (+ intercept) and a PP with range = 0.25 
#> 
#> ### MCMC ###
#> 22 MCMC iterations already run.
```
