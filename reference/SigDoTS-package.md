# SigDoTS: statistical significance testing for domain detection in spatial transcriptomics

Domain-detection methods divide a tissue section into spatial domains,
but the number of domains comes from a parameter, not from a test.
SigDoTS determines which candidate domains to retain and which to merge.
Starting from more initial candidate domains than you expect (`K0` of
them), it arranges them in a spatially constrained hierarchy by spatial
adjacency and expression similarity and tests the candidate splits of
this testing tree from the root downward, each against the single-domain
null hypothesis, with a spatial covariance between adjacent spots that
is specified in advance and the gene–gene covariance estimated from the
data. The nodes that are not split further are the retained domains; the
node-specific thresholds control the family-wise error rate at `alpha`
when the p-values are valid.

## The functions

- [`sigdots()`](sigdots.md) runs the test; it takes an expression matrix
  and coordinates, a Seurat object or a SpatialExperiment object, and
  the number of initial candidate domains `K0` (or your own candidate
  domains).

- [`sigdots_control()`](sigdots_control.md) holds the settings that
  rarely need changing.

- [`sigdots_prepare()`](sigdots_prepare.md) makes the expression matrix
  from a raw counts matrix.

- [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html)
  ([`summary.sigdots()`](summary.sigdots.md)) show the testing tree and
  the tests.

- [`domains()`](domains.md) gives the retained domain of every spot as a
  table; [`add_domains()`](add_domains.md) writes it into a Seurat or
  SpatialExperiment object.

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  ([`plot.sigdots()`](plot.sigdots.md)) draws the retained domains, the
  initial candidate domains and the tree.

- [sigdots_example](sigdots_example.md) is a small simulated dataset to
  try the package on.

The tutorials: [`vignette("SigDoTS")`](../articles/SigDoTS.md) (getting
started), [`vignette("own-data")`](../articles/own-data.md) (your own
data), [`vignette("faq")`](../articles/faq.md) (errors, warnings and
questions), [`vignette("how-it-works")`](../articles/how-it-works.md)
(the method step by step). The website, with a real-data application, is
at <https://yan-lab-msu.github.io/SigDoTS/>.

## See also

Useful links:

- <https://github.com/Yan-Lab-MSU/SigDoTS>

- <https://yan-lab-msu.github.io/SigDoTS/>

- Report bugs at <https://github.com/Yan-Lab-MSU/SigDoTS/issues>

## Author

**Maintainer**: Huairui Wang <byeah8887@gmail.com>

Authors:

- Feiyu Cao

- Hui Shen

- Yufeng Liu

- Guanao Yan <gayan@msu.edu>
