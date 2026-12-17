# Coverage intervals of the response variable

Coverage intervals of the response variable

## Usage

``` r
posterior_coverage(true_y, y_samples)
```

## Arguments

- true_y:

  a vector of true observations of the response variable

- y_samples:

  samples of y observations

## Value

a vector of Booleans indicating if each true observation is within the
predicted coverage interval
