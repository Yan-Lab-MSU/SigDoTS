# fields is imported because GpGp's search for the Vecchia neighbors (find_ordered_nn()) calls
# fields::rdist(), while GpGp only suggests fields.
#' SigDoTS: statistical significance testing for domain detection in spatial transcriptomics
#'
#' Domain-detection methods divide a tissue section into spatial domains, but the number of
#' domains comes from a parameter, not from a test. SigDoTS determines which candidate domains
#' to retain and which to merge. Starting from more initial candidate domains than you expect
#' (`K0` of them), it arranges them in a spatially constrained hierarchy by spatial adjacency
#' and expression similarity and tests the candidate splits of this testing tree from the root
#' downward, each against the single-domain null hypothesis, with a spatial covariance between
#' adjacent spots that is specified in advance and the gene–gene covariance estimated from the
#' data. The nodes that are not split further are the retained domains; the node-specific
#' thresholds control the family-wise error rate at `alpha` when the p-values are valid.
#'
#' @section The functions:
#' * [sigdots()] runs the test; it takes an expression matrix and coordinates, a Seurat
#'   object or a SpatialExperiment object, and the number of initial candidate domains `K0` (or
#'   your own candidate domains).
#' * [sigdots_control()] holds the settings that rarely need changing.
#' * [sigdots_prepare()] makes the expression matrix from a raw counts matrix.
#' * `print()` and `summary()` ([summary.sigdots()]) show the testing tree and the tests.
#' * [domains()] gives the retained domain of every spot as a table; [add_domains()] writes it
#'   into a Seurat or SpatialExperiment object.
#' * `plot()` ([plot.sigdots()]) draws the retained domains, the initial candidate domains and
#'   the tree.
#' * [sigdots_example] is a small simulated dataset to try the package on.
#'
#' The tutorials: `vignette("SigDoTS")` (getting started), `vignette("own-data")` (your own
#' data), `vignette("faq")` (errors, warnings and questions), `vignette("how-it-works")` (the
#' method step by step). The website, with a real-data application, is at
#' <https://yan-lab-msu.github.io/SigDoTS/>.
#'
#' @keywords internal
#' @importFrom stats dist median prcomp rnorm setNames
#' @importFrom Matrix sparseMatrix
#' @importFrom fields rdist
"_PACKAGE"
