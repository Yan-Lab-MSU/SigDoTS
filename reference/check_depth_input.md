# Check the input of sigdots() for sequencing depth

SigDoTS tests transformed expression, so a difference in sequencing
depth (library size) that remains after normalization is a difference in
its input, and a split that follows it can be retained as a domain.
`check_depth_input()` correlates the leading principal components of the
expression matrix given to [`sigdots()`](sigdots.md) with log library
size per spot (or bin, or cell). A strong correlation shows that depth
remains in the input. Run it before testing; after testing,
[`check_depth_splits()`](check_depth_splits.md) checks the splits.

## Usage

``` r
check_depth_input(
  x,
  counts = NULL,
  lib_size = NULL,
  n_pcs = 10,
  rho_warn = 0.5,
  verbose = TRUE
)
```

## Arguments

- x:

  The expression matrix given to [`sigdots()`](sigdots.md): one row per
  spot, one column per gene (a matrix or a sparse `Matrix`).

- counts:

  The raw counts of the same spots, one row per gene and one column per
  spot, as for [`sigdots_prepare()`](sigdots_prepare.md); used only for
  each spot's library size (its total count). Spots are matched by name
  when `x` has row names and `counts` has column names, and are
  otherwise taken in the same order. Give `counts` or `lib_size`.

- lib_size:

  The library size of every spot, instead of `counts`: in the row order
  of `x`, or named by spot.

- n_pcs:

  The number of leading principal components to check (10 by default).

- rho_warn:

  A component is flagged, with a warning, when the absolute value of its
  Spearman correlation with log library size is at least `rho_warn` (0.5
  by default). A guide for reading the table, not a test.

- verbose:

  Print the table (`TRUE` by default).

## Value

A data frame with one row per principal component (invisibly when
printed):

- `pc`: the component, 1 being the leading one;

- `var_explained`: its share of the total variance of `x`;

- `spearman_rho`: the Spearman correlation of its scores with log
  library size (the sign of a component is arbitrary);

- `flagged`: `abs(spearman_rho) >= rho_warn`.

## Details

A flagged component explains how much of the variance is printed next to
it: depth in a minor component matters less than depth in the leading
one. When depth remains in the input, normalize with a count model that
includes library size, such as analytic Pearson residuals or regularized
negative binomial regression
([`Seurat::SCTransform()`](https://satijalab.org/seurat/reference/SCTransform.html)),
and check the splits with
[`check_depth_splits()`](check_depth_splits.md) after testing.

## See also

[`check_depth_splits()`](check_depth_splits.md) for the check after
testing.

## Examples

``` r
# toy counts (genes x spots, about 2,000 per spot) with a sequencing depth that varies
# from spot to spot between 20% and 100%
set.seed(1)
mu <- t(expm1(sigdots_example$x)) * 0.2
depth <- runif(ncol(mu), 0.2, 1)
counts <- matrix(rpois(length(mu), mu * rep(depth, each = nrow(mu))), nrow(mu),
                 dimnames = dimnames(mu))
x <- sigdots_prepare(counts, n_genes = 200)
check_depth_input(x, counts, n_pcs = 5)
#> Leading principal components of x against log library size (Spearman correlation):
#>  PC variance rho   flag
#>  1  20.4%    -0.26     
#>  2  2.1%     0.44      
#>  3  1.5%     0.17      
#>  4  1.4%     -0.05     
#>  5  1.4%     -0.13     
#> * |rho| >= 0.50
```
