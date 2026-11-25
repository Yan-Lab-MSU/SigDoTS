# SigDoTS 0.3.0

The method of the SigDoTS paper.

* `sigdots()` runs the test, from an expression matrix and coordinates, a Seurat object or a
  SpatialExperiment object; `sigdots_control()` holds the settings that rarely change;
  `sigdots_prepare()` makes the expression matrix from raw counts.
* `print()`, `summary()`, `domains()`, `add_domains()` and `plot()` (domains, candidate domains,
  tree) read the result.
* The single-domain model of a test. The spatial correlation is specified in advance: Matérn
  3/2, with the median distance from a spot of the part being tested to its fifth-nearest spot
  as length scale (`ell_neighbor` in `sigdots_control()`), so that it reaches the adjacent spots
  only. The gene covariance is estimated from the data, about the part's mean.
* The computations are those of v0.2.5.2, the code used for the paper's analyses, with faster
  linear algebra: a Cholesky factor of the full spatial covariance matrix, a truncated singular
  value decomposition for the gene covariance and for the tree, and one sparse triangular factor
  for the Vecchia approximation, whose ordering of the spots is computed with a fixed seed, so
  that a test's approximation does not depend on earlier random draws. The estimates and the
  distribution of the simulated statistics are the same. The simulated datasets are drawn
  through a different factor of the spatial covariance, so for a given seed the p-values are
  not identical, digit for digit, to those of v0.2.5.2.
* `spatial_method = "auto"` (the default) uses the full matrix when a test's estimated peak
  memory is at most 16 GiB (up to about 19,800 spots) and the Vecchia approximation above.
* Two ways to compute each test's p-value: Monte Carlo (the default) and a normal
  approximation that needs fewer simulated datasets (`pvalue_method = "normal_adaptive"`), the
  only option that trades accuracy for speed.
* An invalid simulated dataset (its candidate domains cannot all be joined along the spot
  links, or a side of its top split has fewer than `min_child_size` spots) is replaced by the
  next one in seed order, up to `max(20, ceiling(B / 4))` extra draws for a test; `summary()`
  lists how many were invalid and why.
* Candidate domains by BANKSY (the default), k-means or BayesSpace, or supplied by the user.
* Results do not depend on the number of cores.
* The example dataset `sigdots_example`; four tutorials and a real-data application.
