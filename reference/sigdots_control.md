# Settings of sigdots() that rarely need changing

`sigdots_control()` collects the settings of [`sigdots()`](sigdots.md)
that rarely need changing. Pass its result as the `control` argument of
[`sigdots()`](sigdots.md), for example
`sigdots(x, coords, K0 = 10, control = sigdots_control(min_child_size = 8))`;
settings not named keep their defaults.

## Usage

``` r
sigdots_control(
  k_nn = 6,
  n_comp_min = 0.05,
  min_node_size = 20,
  min_child_size = 10,
  B_cap = 5000,
  ell_neighbor = 5,
  r_cap = 30,
  ridge = 1e-06,
  nugget = 1e-06,
  max_exact_memory_gib = 16,
  kmeans_fallback = TRUE,
  candidate_seed = NULL,
  normal_band = 10
)
```

## Arguments

- k_nn:

  The number of nearest spots each spot is linked to (a whole number, 6
  by default; on the hexagonal Visium array each spot has 6 nearest
  neighbors). Two candidate domains are adjacent, and can be merged into
  one node of the tree, when some of their spots are linked. The same
  links are used for every null replicate.

- n_comp_min:

  A number greater than 0 and at most 1 (0.05 by default). When the
  spots of a candidate domain fall into separate pieces on the
  nearest-neighbor links, pieces with fewer spots than this share of the
  candidate domain are ignored when deciding which candidate domains are
  adjacent, so that a few stray spots do not make distant candidate
  domains adjacent. If ignoring them would leave the candidate domains
  unconnected, all pieces are used.

- min_node_size:

  The minimum node size, a whole number (20 by default). A node of the
  tree with fewer spots is not tested and is reported as a retained
  domain.

- min_child_size:

  The minimum child size, a whole number (10 by default). A candidate
  split that would leave fewer spots than this in either child region is
  not tested, and the node is reported as a retained domain. A null
  replicate whose root split leaves fewer spots in a child region is
  invalid and is replaced (step 8 of "How SigDoTS works" in
  [`sigdots()`](sigdots.md)).

- B_cap:

  The largest number of valid null replicates a single Monte Carlo test
  may use (a whole number, 5000 by default, at least `B_max`). A test on
  m of n spots needs about `(n - 1) / (alpha * (m - 1))` null replicates
  to reject, so a test on a small node of a large sample may need more
  than `B_cap`; that node is then reported as a retained domain without
  a test, and [`sigdots()`](sigdots.md) warns. Not used by
  `pvalue_method = "normal_adaptive"`.

- ell_neighbor:

  Which nearest neighbor sets the length scale of the spatial covariance
  in the single-domain null model (a whole number, 5 by default): the
  length scale of a test is the median distance from a spot of the node
  being tested to its `ell_neighbor`-th nearest neighbor in the node.
  With 5, the correlation spans the adjacent spots only. A larger value
  lets the single-domain null model explain smooth variation over a
  longer range, so fewer tests reject.

- r_cap:

  The largest number of spikes in the spiked covariance model of the
  gene–gene covariance (a whole number, 30 by default; the upper bound
  r_max of the paper). The number actually used is determined from the
  data at every test.

- ridge, nugget:

  Small non-negative numbers added to the diagonals of the gene–gene
  covariance and of the spatial covariance matrices, for numerical
  stability (both 1e-6 by default).

- max_exact_memory_gib:

  The largest memory, in GiB (1 GiB = 2^30 bytes), a test may need for
  the full-matrix computation of the spatial covariance (a positive
  number, 16 by default; reached at about 19,800 spots in the node being
  tested). With `spatial_method = "auto"`, a test estimated to need more
  uses the Vecchia approximation; with `"exact"`, the run stops and
  names the options.

- kmeans_fallback:

  `TRUE` (the default) or `FALSE`. For `cluster_method = "banksy"` or
  `"bayesspace"`: when the method fails on a null replicate, k-means on
  the first `n_pcs` principal components takes its place for that
  replicate ([`summary()`](https://rdrr.io/r/base/summary.html) reports
  how often). With `FALSE`, such a null replicate is invalid and is
  replaced. A failure on the observed data always stops the run.

- candidate_seed:

  The random seed used to make the initial candidate domains (k-means,
  BANKSY or BayesSpace), one number. `NULL` (the default) uses the
  `seed` of [`sigdots()`](sigdots.md). Setting it separately keeps the
  candidate domains fixed while `seed` changes the null replicates.

- normal_band:

  For `pvalue_method = "normal_adaptive"`: a number larger than 1 (10 by
  default). A test whose first p-value lies between its threshold
  divided by `normal_band` and its threshold multiplied by `normal_band`
  draws more null replicates, up to `normal_n_refine`, before deciding.

## Value

A list of class `"sigdots_control"` holding the settings, for the
`control` argument of [`sigdots()`](sigdots.md). Every value is checked
when the list is made; an invalid one stops with a message naming the
setting.

## Details

Most analyses need none of these changed. The ones you may need:
`min_child_size`, `k_nn` and `n_comp_min`, to follow the settings of a
published analysis; `B_cap`, when [`sigdots()`](sigdots.md) warns about
it; `max_exact_memory_gib`, to use the full-matrix computation on a
large sample; `candidate_seed`, to reproduce the candidate domains of an
earlier run.

## See also

[`sigdots()`](sigdots.md).

## Examples

``` r
sigdots_control()
#> $k_nn
#> [1] 6
#> 
#> $n_comp_min
#> [1] 0.05
#> 
#> $min_node_size
#> [1] 20
#> 
#> $min_child_size
#> [1] 10
#> 
#> $B_cap
#> [1] 5000
#> 
#> $ell_neighbor
#> [1] 5
#> 
#> $r_cap
#> [1] 30
#> 
#> $ridge
#> [1] 1e-06
#> 
#> $nugget
#> [1] 1e-06
#> 
#> $max_exact_memory_gib
#> [1] 16
#> 
#> $kmeans_fallback
#> [1] TRUE
#> 
#> $candidate_seed
#> NULL
#> 
#> $normal_band
#> [1] 10
#> 
#> attr(,"class")
#> [1] "sigdots_control"
sigdots_control(min_child_size = 8, B_cap = 20000)
#> $k_nn
#> [1] 6
#> 
#> $n_comp_min
#> [1] 0.05
#> 
#> $min_node_size
#> [1] 20
#> 
#> $min_child_size
#> [1] 8
#> 
#> $B_cap
#> [1] 20000
#> 
#> $ell_neighbor
#> [1] 5
#> 
#> $r_cap
#> [1] 30
#> 
#> $ridge
#> [1] 1e-06
#> 
#> $nugget
#> [1] 1e-06
#> 
#> $max_exact_memory_gib
#> [1] 16
#> 
#> $kmeans_fallback
#> [1] TRUE
#> 
#> $candidate_seed
#> NULL
#> 
#> $normal_band
#> [1] 10
#> 
#> attr(,"class")
#> [1] "sigdots_control"
```
