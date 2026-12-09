# Changelog

## SigDoTS 0.3.1

- [`check_depth_input()`](../reference/check_depth_input.md) and
  [`check_depth_splits()`](../reference/check_depth_splits.md) check for
  splits that follow sequencing depth (library size), which SigDoTS can
  retain because it tests transformed expression.
  [`check_depth_input()`](../reference/check_depth_input.md), before
  testing, correlates the leading principal components of the input with
  log library size and prints each component’s share of the variance
  next to its correlation.
  [`check_depth_splits()`](../reference/check_depth_splits.md), after
  testing, compares log library size between the two sides of every
  tested split by the AUC, flags splits with an AUC of at least 0.75
  and, for each flagged retained split, reports the majority cell type
  of each side, the correlation of their pseudobulk profiles, whether
  nearby spots of other domains also have small libraries (compared
  within each domain), and, with marker genes, a binomial thinning
  check. Both functions only report: they never change a decision of
  [`sigdots()`](../reference/sigdots.md).

## SigDoTS 0.3.0

The method of the SigDoTS paper.

- [`sigdots()`](../reference/sigdots.md) runs the test, from an
  expression matrix and coordinates, a Seurat object or a
  SpatialExperiment object;
  [`sigdots_control()`](../reference/sigdots_control.md) holds the
  settings that rarely change;
  [`sigdots_prepare()`](../reference/sigdots_prepare.md) makes the
  expression matrix from raw counts.
- [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`domains()`](../reference/domains.md),
  [`add_domains()`](../reference/add_domains.md) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) (retained
  domains, initial candidate domains, testing tree) read the result. The
  printed output, the plots, the warnings and the help pages use the
  terms of the paper (null replicates, cluster index, node-specific
  threshold, testing tree, retained domains); the names of the arguments
  and of the result’s columns are unchanged.
- The single-domain null model of a test. The spatial covariance is
  specified in advance from the spatial coordinates: a Matérn-3/2
  kernel, with the median distance from a spot of the node being tested
  to its fifth-nearest neighbor as length scale (`ell_neighbor` in
  [`sigdots_control()`](../reference/sigdots_control.md)), so that the
  correlation spans the adjacent spots only. The gene–gene covariance is
  estimated from the data, about the node’s mean.
- The computations are those of v0.2.5.2, the code used for the paper’s
  analyses, with faster linear algebra: a Cholesky factor of the full
  spatial covariance matrix, a truncated singular value decomposition
  for the gene–gene covariance and for the tree, and one sparse
  triangular factor for the Vecchia approximation, whose ordering of the
  spots is computed with a fixed seed, so that a test’s approximation
  does not depend on earlier random draws. The estimates and the
  distribution of the null cluster indices are the same. The null
  replicates are drawn through a different factor of the spatial
  covariance, so for a given seed the p-values are not identical, digit
  for digit, to those of v0.2.5.2.
- `spatial_method = "auto"` (the default) uses the full-matrix
  computation when a test’s estimated peak memory is at most 16 GiB (up
  to about 19,800 spots) and the Vecchia approximation above.
- Two ways to compute each test’s p-value: the Monte Carlo p-value (the
  default) and the normal-adaptive approximation, which needs fewer null
  replicates (`pvalue_method = "normal_adaptive"`) and, unlike the Monte
  Carlo p-value, trades accuracy for speed.
- An invalid null replicate (its candidate domains are not all spatially
  connected, or a child region of its root split has fewer than
  `min_child_size` spots) is discarded and replaced by the next one in
  seed order, up to `max(20, ceiling(B / 4))` additional draws for a
  test; [`summary()`](https://rdrr.io/r/base/summary.html) lists how
  many were invalid and why.
- Initial candidate domains by BANKSY (the default), k-means or
  BayesSpace, or supplied by the user.
- Results do not depend on the number of cores.
- The example dataset `sigdots_example`; four tutorials and a real-data
  application.
