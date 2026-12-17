# Naive greedy coloring of the moral graph

Naive greedy coloring of the moral graph

## Usage

``` r
naiveGreedyColoring(M)
```

## Arguments

- M:

  a SparseMatrix

## Value

a vector of colors, of length the number of rows of M

## Examples

``` r
n <- 5
i <- c(rep(1, n), 2:n) # 1re ligne + 1re colonne sauf la 1re case
j <- c(1:n, rep(1, n - 1))
M <- Matrix::sparseMatrix(i = i, j = j, x = 1, dims = c(n, n))
naiveGreedyColoring(M)
#> [1] 1 2 2 2 2
M[2, 3] <- 1
M[3, 2] <- 1
naiveGreedyColoring(M)
#> [1] 1 2 3 2 2
```
