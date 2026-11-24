#' A small simulated dataset with three spatial domains
#'
#' 900 spots on a 30 x 30 grid, 200 genes, three true domains of 300 spots each (vertical
#' bands). The first 40 genes ("marker" genes) have different means in the three domains;
#' the other 160 do not. The noise is spatially correlated between adjacent spots (Matérn 3/2
#' correlation with a length scale of sqrt(2) spot spacings, the distance to the fifth-nearest
#' spot on the grid), and the genes are correlated with each other. Expression values are
#' log-normalised counts simulated from this model, as in the simulation study of the SigDoTS
#' paper.
#'
#' `sigdots(sigdots_example$x, sigdots_example$coords, K0 = 5, cluster_method = "kmeans")` runs
#' in about 25 seconds on one core and recovers the three domains; `vignette("SigDoTS")` walks
#' through it.
#'
#' @format A list with three elements:
#' \describe{
#'   \item{x}{Numeric matrix, 900 spots x 200 genes, log-normalised expression. Row names
#'     are spot identifiers; column names mark the 40 marker genes.}
#'   \item{coords}{Numeric matrix, 900 x 2, the spot coordinates (columns `x`, `y`).}
#'   \item{region}{Integer vector of length 900, the true domain of each spot (1, 2 or 3).
#'     SigDoTS does not use it; it is there to compare with the result.}
#' }
#' @source Simulated for the package with the data generator of the SigDoTS paper's simulation
#'   study: a 30 x 30 grid of spots divided into three vertical bands of 10 columns; for each gene,
#'   a latent log-expression with a band-specific mean for the 40 marker genes, spatially
#'   correlated noise (all of its variance spatially correlated; Matérn 3/2 with a length scale
#'   of sqrt(2) spot spacings) and correlation between genes; counts
#'   drawn from a Poisson distribution given the latent values and a spot-specific sequencing
#'   depth; then log(1 + 10,000 x count / total count of the spot). Random seed 20261008.
#' @examples
#' str(sigdots_example, max.level = 1)
#' table(sigdots_example$region)
#' @name sigdots_example
#' @docType data
#' @usage sigdots_example
#' @keywords datasets
# Documented through NULL rather than the object: roxygen here sources the R files only and
# does not load data/ (build_install_package.sh).
NULL
