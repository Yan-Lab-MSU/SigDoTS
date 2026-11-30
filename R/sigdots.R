#' Significance test for spatial domains
#'
#' `sigdots()` determines which candidate spatial domains of a spatial transcriptomics sample
#' to retain and which to merge. It starts from an oversegmentation of the sample into `K0`
#' *initial candidate domains* (more than the number of domains you expect), arranges them in
#' a spatially constrained hierarchy (the testing tree) by spatial adjacency and expression
#' similarity, and tests the candidate splits of the tree from the root downward, each against
#' the single-domain null hypothesis that the node being split is one domain. When a test
#' rejects, the two child regions are retained and tested in turn; when it fails to reject,
#' they are merged. The nodes that are not split further are the retained domains. The
#' node-specific thresholds control the family-wise error rate at `alpha` when the
#' within-domain spatial correlation does not exceed that specified by the single-domain null
#' model. A merge means only that the test did not reject at its node-specific threshold, so
#' merged candidate domains may still differ. The section "How SigDoTS works" below describes
#' each step.
#'
#' @param x The data, in one of three forms.
#'   * An **expression matrix**: one row per spot (or cell), one column per gene, with the
#'     spot identifiers as row names. The values must already be normalized, for example
#'     log(1 + 10,000 x count / total count of the spot), as `Seurat::NormalizeData()` or
#'     `scuttle::logNormCounts()` give; do not give raw counts ([sigdots_prepare()] makes the
#'     matrix from raw counts). Use highly variable genes, typically 1,000 to 3,000. A
#'     matrix, a data frame or a sparse `Matrix` is accepted. `coords` is then required.
#'   * A **Seurat** object. The expression comes from the normalized `"data"` layer of the
#'     assay given by `assay` (by default the object's default assay), restricted to the genes
#'     in `genes` (by default the variable genes set by `Seurat::FindVariableFeatures()`). The
#'     spot positions come from the object's image (`Seurat::GetTissueCoordinates()`) or FOV
#'     unless `coords` is given.
#'   * A **SpatialExperiment** object, or a SingleCellExperiment or SummarizedExperiment with
#'     `coords` given (for example a Scanpy `.h5ad` file read with `zellkonverter`). The
#'     expression comes from the `"logcounts"` assay (or the assay given by `assay`),
#'     restricted to the genes in `genes` (by default all genes when there are at most 5,000;
#'     otherwise `genes` is required). The positions come from
#'     `SpatialExperiment::spatialCoords()` unless `coords` is given.
#'
#'   The values are used as they are: genes are not scaled to variance 1, so a gene with a
#'   larger variance has more weight in the principal components and in the cluster index.
#' @param coords The positions of the spots: a matrix or data frame with one row per spot, in
#'   the same order as the rows of `x` (or, for an object, with the spot identifiers as row
#'   names), and two columns (x and y). Any unit can be used: the distances that matter are
#'   compared with the distances between neighboring spots of the same sample. Required for a
#'   matrix `x`; for an object it replaces the positions stored in the object.
#' @param K0 The number of initial candidate domains, a whole number from 2 up and smaller than
#'   the number of spots. SigDoTS merges candidate domains into retained domains and never splits
#'   a candidate domain, so `K0` must be larger than the number of domains you expect, and large
#'   enough that every candidate domain lies inside one true domain; see "Choosing K0" below.
#'   Not needed when `candidate_labels` is given (if given as well, it must equal the number of
#'   distinct labels).
#' @param genes A character vector of gene names: the genes to use. For a matrix `x` these must
#'   be column names of `x`; for an object, row names of the object. `NULL` (the default) means
#'   all columns of a matrix, the variable genes of a Seurat object, or all genes of a
#'   SpatialExperiment object that has at most 5,000 genes.
#' @param assay For an object only: the name of the assay to take the expression from, a
#'   character string. `NULL` (the default) means the Seurat object's default assay (its
#'   `"data"` layer), or the `"logcounts"` assay of a SpatialExperiment object.
#' @param cluster_method The upstream domain-detection method: how the spots are divided into
#'   the `K0` initial candidate domains, and, in every test, how each null replicate is divided
#'   into candidate domains. One of
#'   * `"banksy"` (the default): the BANKSY method, which combines each spot's expression with
#'     information from neighboring spots and so gives spatially coherent candidate domains
#'     (k-means on the BANKSY principal components). Used in the SigDoTS paper for the DLPFC,
#'     ovarian Visium HD and COAD Xenium analyses.
#'     Needs the Bioconductor package Banksy (R 4.4 or later); `sigdots()` stops with the
#'     installation command when it is missing.
#'   * `"kmeans"`: k-means clustering of the first `n_pcs` principal components of `x` (10
#'     random starts, at most 100 iterations). Fast and needs no other package; it groups spots
#'     by expression only, so on real tissue its candidate domains can be scattered across the
#'     section.
#'   * `"bayesspace"`: the BayesSpace method, a Bayesian model with a spatial prior designed for
#'     the regular spot arrays of Visium and ST. Needs the Bioconductor package BayesSpace; it
#'     runs once for every null replicate, which makes it slow.
#' @param candidate_labels Your own initial candidate domains, instead of those of
#'   `cluster_method`: a vector with one label per spot (numbers, character strings or a factor,
#'   in the order of the spots, without missing values), or, for an object, the name of a
#'   metadata column that holds them (for example `"seurat_clusters"`). The tree is then built
#'   from these labels and `K0` is their number of distinct values. The null replicates are
#'   still divided with `cluster_method`, so the test is calibrated for labels made by that
#'   method: set `cluster_method` to the method your labels come from.
#'   `NULL` (the default) means the candidate domains are made with `cluster_method`.
#' @param cluster_args A named list of settings passed to BANKSY or BayesSpace (not used for
#'   k-means). For `"banksy"`: `lambda` (the weight of the neighborhood, 0.2 by default),
#'   `k_geom` (the number of neighbors, 15), `npcs` (the number of BANKSY principal components,
#'   `min(n_pcs, 20)`) and `use_agf` (`FALSE`). For `"bayesspace"`: `platform` (`"Visium"` or
#'   `"ST"`, `"Visium"` by default), `init.method` (`"mclust"`), `model` (`"t"`), `nrep`
#'   (5000 MCMC iterations), `burn.in` (100) and `gamma` (3). `list()` (the default) uses all
#'   these defaults.
#' @param n_pcs The number of principal components of `x` (a whole number, 30 by default) used
#'   to compute the mean of each candidate domain when the candidate domains are merged into the
#'   tree, and by k-means to make the candidate domains. The cluster index itself uses all
#'   genes.
#' @param spatial_method How the spatial covariance of the single-domain null model is computed
#'   at each test:
#'   * `"auto"` (the default): the full-matrix computation when its estimated peak memory is at
#'     most `max_exact_memory_gib` of [sigdots_control()] (16 GiB, which holds up to about
#'     19,800 spots in the node being tested), and the Vecchia approximation otherwise.
#'   * `"exact"`: always the full-matrix computation, with one row and one column per spot of
#'     the node being tested. Its memory grows with the square of the number of spots and its
#'     time with the cube; the run stops if a test would need more memory than
#'     `max_exact_memory_gib`.
#'   * `"vecchia"`: always the Vecchia approximation, in which each spot depends directly only
#'     on its `vecchia_neighbors` nearest spots. Memory and time grow in proportion to the
#'     number of spots.
#' @param vecchia_neighbors For the Vecchia approximation: the number of nearest spots each
#'   spot depends on (a whole number, 60 by default). More is closer to the full-matrix
#'   computation and slower.
#' @param alpha The overall error level, a number between 0 and 1 (0.05 by default). A test on
#'   m of the n spots uses the node-specific threshold `alpha * (m - 1) / (n - 1)`; these
#'   thresholds control the family-wise error rate (the probability of rejecting at least one
#'   true single-domain null) at `alpha` when the p-values are valid.
#' @param pvalue_method How the p-value of each test is computed from the null replicates:
#'   * `"monte_carlo"` (the default, used for the main results of the SigDoTS paper): the Monte
#'     Carlo p-value, (1 + the number of null replicates whose cluster index is at most the
#'     observed one) / (1 + the number of null replicates). It makes no assumption about the
#'     distribution of the cluster index. The number of null replicates is set by `B_min` and
#'     `B_max`.
#'   * `"normal_adaptive"`: the normal-adaptive approximation. The p-value is the probability,
#'     under a normal distribution with the mean and standard deviation of the null replicates'
#'     cluster indices, of a cluster index at most as large as the observed one. Each test first
#'     draws `normal_n_initial` null replicates; when the p-value from these lies between the
#'     test's threshold divided by `normal_band` and the threshold multiplied by `normal_band`
#'     (see [sigdots_control()]), it draws more, up to `normal_n_refine` in all, and computes the
#'     p-value again from all of them. A test thus uses 10 or 50 null replicates with the
#'     defaults, whatever its threshold, whereas a Monte Carlo test needs about `1 / threshold`
#'     of them to reject; it is therefore much faster for the lower tests of a large tree. It
#'     relies on the null cluster indices having roughly a normal distribution, and on their
#'     mean and standard deviation, computed from few null replicates. Unlike the Monte Carlo
#'     p-value, it trades accuracy for speed.
#' @param B_min,B_max For `pvalue_method = "monte_carlo"`: the smallest and the largest number
#'   of null replicates for one test (whole numbers with `1 <= B_min <= B_max`; 20 and 120 by
#'   default, the values the SigDoTS paper uses for experimental data; its simulations use 10
#'   and 50).
#'   * A test draws at least `B_min` null replicates and stops as soon as its decision can no
#'     longer change (sequential stopping), so a test that clearly cannot reject stops early.
#'   * When `1 / (B_max + 1)` is larger than the test's threshold, the p-value could never reach
#'     the threshold; `B_max` is then raised for that test to `ceiling(1 / threshold) - 1`, up to
#'     `B_cap` of [sigdots_control()].
#'   * Only valid null replicates are counted; see step 8 of "How SigDoTS works".
#'   * Larger values give finer p-values; the run time grows in proportion. The family-wise
#'     error control does not depend on `B_min` and `B_max`.
#' @param normal_n_initial,normal_n_refine For `pvalue_method = "normal_adaptive"`: the number
#'   of null replicates every test starts with (a whole number from 2 up, 10 by default), and
#'   the number it uses in all when its first p-value is near the threshold (a whole number not
#'   smaller than `normal_n_initial`, 50 by default). The defaults are those described in the
#'   SigDoTS paper. Larger values make the mean and standard deviation more precise.
#' @param n_cores The number of CPU cores used to draw the null replicates of each test and rerun
#'   the domain-detection method on them in parallel (a whole number, 1 by default). The result
#'   does not depend on it. On Windows only 1 core is used, because the parallel computation
#'   relies on process forking (`parallel::mclapply()`).
#' @param seed The random seed, one number (1 by default). The same data, arguments and seed
#'   give the same result on any number of cores. Each null replicate has its own seed, derived
#'   from `seed`, the node and the replicate's number. The random-number state of your session
#'   is restored when `sigdots()` returns.
#' @param verbose How much progress to print: `TRUE` (the default) prints one line per test
#'   (its node, number of spots, decision, number of null replicates and time); `FALSE`
#'   prints nothing; `2` prints the detailed progress of every computation (developer output,
#'   in the code's own terms).
#' @param control The settings that rarely need changing, made with [sigdots_control()].
#'
#' @return An object of class `"sigdots"`. Read it with `print(fit)` (the testing tree),
#'   `summary(fit)` (the settings and one row per test; see [summary.sigdots()]), [domains()]
#'   (the retained domain of every spot as a table), `plot(fit)` (maps and the tree; see
#'   [plot.sigdots()]) and [add_domains()] (writes the domains into a Seurat or
#'   SpatialExperiment object). For programming, the object is a list with these components:
#'   \describe{
#'     \item{`domains`}{Integer vector, one value per spot in the order of the input: the
#'       retained domain of the spot, numbered 1, 2, ... from left to right in the printed tree.}
#'     \item{`domain_nodes`}{The node numbers of the retained domains, in the order of their
#'       numbers.}
#'     \item{`candidate_domains`, `candidate_names`}{The initial candidate domain of every spot,
#'       numbered 1 to `K0`, and the name of each candidate domain (your own label when
#'       `candidate_labels` was given).}
#'     \item{`tree`}{A data frame with one row per node of the testing tree: `node`, `parent`,
#'       `left` and `right` (node numbers; `NA` where there is none), `is_candidate_domain` (a
#'       leaf of the tree), `spots`, `candidate_domains` (how many descend from the node) and
#'       `merge_score` (the increase in the within-region sum of squares caused by the merge that
#'       made the node).}
#'     \item{`root`}{The node number of the root of the tree.}
#'     \item{`spot_indices`, `groups_under`}{Lists named by node number: the row numbers of the
#'       spots under each node, and the candidate domains descending from each node.}
#'     \item{`tests`}{A data frame with one row per node the testing reached, from the root,
#'       with the columns of `summary(fit)$tests` and more: `parent`, `left_spots`,
#'       `right_spots`, `tested`, `skip_reason`, `null_median` (median cluster index of the null
#'       replicates), `null_max` (the number of valid null replicates the test could have used),
#'       `null_drawn` (null replicates drawn), `null_replaced` (invalid ones, discarded and
#'       replaced and not counted in `null_used`), `null_invalid_reasons` (why they were
#'       invalid), `limit_reached` (the limit on additional draws was reached before the test had
#'       `null_max` valid ones), `null_kmeans_fallback` (valid ones on which k-means took the
#'       place of the domain-detection method), `clearer` (null replicates whose cluster index is
#'       at most the observed one), `stop_reason`, `p_initial` and `refined` (normal-adaptive
#'       approximation: the p-value from the first null replicates, and whether more were drawn),
#'       `ell` (the length scale of the spatial covariance used at the test, in the unit of
#'       `coords`), `backend` and `vecchia_neighbors` (the spatial computation) and `pieces`
#'       (sizes of separate pieces, see [summary.sigdots()]).}
#'     \item{`null_statistics`}{A list named by node number: the cluster indices of the valid
#'       null replicates of each test, in the order they were drawn.}
#'     \item{`coords`, `spot_ids`, `n_spots`, `n_genes`}{The positions and identifiers of the
#'       spots, and the size of the data.}
#'     \item{`spot_pieces`}{`NULL`, or, when the initial candidate domains could not all be
#'       joined along the nearest-neighbor links because the spots form separate pieces, the
#'       sizes of those pieces (they were then joined by their closest spots; see step 7 below).}
#'     \item{`settings`}{A list of the arguments used, including `control`.}
#'     \item{`call`, `elapsed_sec`, `version`}{The call, the run time in seconds and the
#'       version of SigDoTS.}
#'   }
#'
#' @section How SigDoTS works:
#' 1. **Initial candidate domains.** The spots are divided into `K0` initial candidate domains
#'    with `cluster_method`, or taken from `candidate_labels`. SigDoTS never splits a candidate
#'    domain; it decides which candidate domains belong together. It therefore assumes that each
#'    candidate domain lies inside one true domain.
#' 2. **The testing tree.** Each spot is linked to its `k_nn` nearest spots (see
#'    [sigdots_control()]); two candidate domains are adjacent when some of their spots are
#'    linked. Of all pairs of adjacent regions, the pair whose merge increases the within-region
#'    sum of squares the least (Ward linkage, computed on the means of the regions in the first
#'    `n_pcs` principal components) is merged, and this is repeated until one region is left.
#'    The result is a spatially constrained hierarchy, a binary tree whose root is the whole
#'    sample and whose leaves are the initial candidate domains; every merge in it joins two
#'    adjacent regions.
#' 3. **The cluster index.** The candidate splits are tested from the root. The cluster index
#'    (CI) of a candidate split is the within-region sum of squares of its two child regions
#'    divided by the total sum of squares of the node, summed over all genes: a number between 0
#'    and 1; smaller values indicate greater separation.
#' 4. **The null distribution.** To judge whether the observed cluster index is small, SigDoTS
#'    draws null replicates for the spots of the node from the single-domain null model (step
#'    5). Each null replicate is divided into as many candidate domains as descend from the
#'    node, with the same `cluster_method`; its tree is built in the same way, and the cluster
#'    index of its root split is computed. Because the null replicates go through the same
#'    domain-detection method and the same tree building as the data, the comparison accounts
#'    for the post-selection bias: the separation that domain detection finds even in data with
#'    only one domain.
#' 5. **The single-domain null model.** In the model, every spot of the node has the same mean
#'    expression, and the noise is correlated both between genes and between nearby spots.
#'    * The spatial covariance is specified in advance from the spatial coordinates, not fitted
#'      to the expression values: a Matérn-3/2 kernel of the distance between two spots, whose
#'      length scale is the median distance from a spot of the node to its fifth-nearest
#'      neighbor in the node (`ell_neighbor` of [sigdots_control()]). The correlation therefore
#'      spans the adjacent spots only (it is 0.48 between adjacent spots of a Visium array).
#'      Within one section, spatial correlation over a longer range and a difference between
#'      domains cannot be attributed to either source (spatial confounding), so the range has to
#'      be stated in advance; variation over a longer range is treated as a difference between
#'      domains.
#'    * The gene–gene covariance is estimated from the data of the node, with the node's mean
#'      and the specified spatial covariance removed, as a spiked covariance model: a few spikes
#'      (at most `r_cap`) plus independent noise of equal variance.
#'    * Drawing from the model needs a factor of the spatial covariance matrix of the node's
#'      spots, from the full-matrix computation or the Vecchia approximation
#'      (`spatial_method`).
#' 6. **The decision.** The p-value (`pvalue_method`) is compared with the node-specific
#'    threshold `alpha * (m - 1) / (n - 1)` for a node of m of the n spots. If it is at most the
#'    threshold, the test rejects the single-domain null: the two child regions are retained
#'    and each is tested in turn. Otherwise they are merged and the node is a retained domain;
#'    a merge means only that the test did not reject at the node's threshold, which is smaller
#'    for smaller nodes, so merged candidate domains may still differ. With this hierarchical
#'    adjustment, the family-wise error rate (the probability of
#'    rejecting at least one true single-domain null) is at most `alpha` when the p-values are
#'    valid (the scheme of Kimes et al., 2017).
#' 7. **Nodes that are not tested.** A node with fewer than `min_node_size` spots (the minimum
#'    node size), a node whose candidate split would leave fewer than `min_child_size` spots in
#'    a child region (the minimum child size), and a single candidate domain are retained
#'    domains without a test. If the initial candidate domains cannot all be joined along the
#'    nearest-neighbor links because the spots form separate pieces (tissue in several parts),
#'    the pieces are joined by their closest spots before the tree is built (see
#'    [summary.sigdots()]).
#' 8. **Invalid null replicates.** A null replicate is valid when the domain-detection pipeline
#'    gives a testable root split on it. It is invalid when its candidate domains are not all
#'    spatially connected along the nearest-neighbor links, when a child region of its root
#'    split has fewer than `min_child_size` spots, or when the pipeline fails on it in another
#'    way. An invalid one is discarded, and the next one in seed order is drawn as a
#'    replacement, up to `max(20, ceiling(B / 4))` additional draws for a Monte Carlo test that
#'    uses up to `B` valid ones (with the normal-adaptive approximation, a test draws at most
#'    `normal_n_refine`, or `B_max` if larger, in all). If that limit is reached, the p-value is
#'    computed from the valid ones and the test rejects only if it is at most the threshold; if
#'    none is valid, the node is a retained domain without a test. `summary()` lists how many
#'    were invalid and why. When `cluster_method` is BANKSY or BayesSpace and the method fails
#'    on a null replicate, k-means takes its place there (`kmeans_fallback` of
#'    [sigdots_control()]).
#'
#' @section Choosing K0:
#' `K0` must be larger than the number of domains you expect, and fine enough that every
#' candidate domain lies inside one true domain, because a candidate domain that straddles two
#' true domains can never be split. About twice the expected number of domains is a reasonable
#' start. A very large `K0` makes the lower nodes of the tree small, and small nodes have small
#' thresholds, so a Monte Carlo test there needs many null replicates to reject.
#'
#' @section Run time and memory:
#' Almost all of the time goes into the null replicates, on each of which the domain-detection
#' method is rerun as on the data; a test uses up to `B_max` of them, or more where its
#' threshold requires it. Measured with BANKSY candidate domains (`K0 = 15`) on one core, as
#' time per null replicate and peak memory of the R process, by the number of spots or cells in
#' the node being tested: 1,189, 1.3 seconds and at most 2.6 GiB; 3,784, 5.5 seconds and at
#' most 3.3 GiB; 13,690, 30 seconds and at most 14.6 GiB; 25,343 (Vecchia approximation), 45
#' seconds and at most 10.3 GiB; 365,416 (a whole Xenium section, Vecchia approximation), 10.1
#' minutes and 92 GiB. Every core holds its own copy of the data, so choose `n_cores` by the
#' memory available; on the 25,343-cell node, 4 cores were 2.9 times as fast as one, 8 cores
#' 4.4 times and 16 cores 6.1 times. `pvalue_method = "normal_adaptive"` reduces the number of
#' null replicates of the lower tests of a large tree.
#'
#' @section Warnings at the end of a run:
#' * *No null replicate gave a testable split at ... node(s) of the tree*: the node is
#'   reported as a retained domain without a test; the message gives the reasons.
#' * *The limit on additional draws was reached at ... test(s)*: many null replicates were
#'   invalid there, and the p-value comes from fewer valid ones than planned. This happens where
#'   the spots of a node lie in many small separate pieces; see `vignette("faq")`.
#' * *cluster_method = ... failed on some null replicates, and k-means took its place there*:
#'   the domain-detection method failed there.
#' * *At ... node(s) of the tree the test would need more than B_cap = ... null replicates*:
#'   raise `B_cap` in [sigdots_control()], or accept that node as a retained domain.
#' * *The initial candidate domains could not all be joined along the ... links*: the spots
#'   form separate pieces, which were joined by their closest spots to build the tree; see
#'   [summary.sigdots()].
#'
#' Before computing anything, `sigdots()` checks its input and stops with a message that names
#' the argument at fault (for example, when `x` has as many columns as `coords` has rows, it
#' suggests `t(x)`). A failure of the domain-detection method on the observed data stops the
#' run. The warnings and the common errors are explained in `vignette("faq")`.
#'
#' @references
#' Wang H, Cao F, Shen H, Liu Y, Yan G (2026). Statistical significance testing for spatial
#' domain detection in spatial transcriptomics. Manuscript.
#'
#' Kimes PK, Liu Y, Hayes DN, Marron JS (2017). Statistical significance for hierarchical
#' clustering. *Biometrics* 73(3), 811-821.
#'
#' Vecchia AV (1988). Estimation and model identification for continuous spatial processes.
#' *Journal of the Royal Statistical Society Series B* 50(2), 297-312.
#'
#' Katzfuss M, Guinness J (2021). A general framework for Vecchia approximations of Gaussian
#' processes. *Statistical Science* 36(1), 124-141.
#'
#' Singhal V, Chou N, Lee J, et al. (2024). BANKSY unifies cell typing and tissue domain
#' segmentation for scalable spatial omics data analysis. *Nature Genetics* 56(3), 431-441.
#'
#' Zhao E, Stone MR, Ren X, et al. (2021). Spatial transcriptomics at subspot resolution with
#' BayesSpace. *Nature Biotechnology* 39(11), 1375-1384.
#'
#' @seealso [sigdots_control()] for the other settings, [summary.sigdots()] for reading the
#'   result, `vignette("SigDoTS")` for a worked example, `vignette("own-data")` for Seurat and
#'   SpatialExperiment objects and the choice of settings, `vignette("how-it-works")` for the
#'   method with figures.
#' @examples
#' \donttest{
#' # k-means candidate domains need no other package; about 25 seconds on one core
#' fit <- sigdots(sigdots_example$x, sigdots_example$coords, K0 = 5, cluster_method = "kmeans")
#' fit
#' summary(fit)
#' table(domain = domains(fit)$domain, true_region = sigdots_example$region)
#' plot(fit)
#' plot(fit, type = "tree")
#'
#' # fewer null replicates per test, on 2 cores
#' fit2 <- sigdots(sigdots_example$x, sigdots_example$coords, K0 = 5, cluster_method = "kmeans",
#'                 B_min = 10, B_max = 50, n_cores = 2)
#'
#' # the normal-adaptive approximation of the p-value
#' fit3 <- sigdots(sigdots_example$x, sigdots_example$coords, K0 = 5, cluster_method = "kmeans",
#'                 pvalue_method = "normal_adaptive")
#' summary(fit3)
#' }
#' @export
sigdots <- function(x, coords = NULL, K0 = NULL,
                    genes = NULL, assay = NULL,
                    cluster_method = c("banksy", "kmeans", "bayesspace"),
                    candidate_labels = NULL,
                    cluster_args = list(),
                    n_pcs = 30,
                    spatial_method = c("auto", "exact", "vecchia"),
                    vecchia_neighbors = 60,
                    alpha = 0.05,
                    pvalue_method = c("monte_carlo", "normal_adaptive"),
                    B_min = 20, B_max = 120,
                    normal_n_initial = 10, normal_n_refine = 50,
                    n_cores = 1,
                    seed = 1,
                    verbose = TRUE,
                    control = sigdots_control()) {
  call <- match.call()
  cluster_method <- match.arg(cluster_method)
  spatial_method <- match.arg(spatial_method)
  pvalue_method <- match.arg(pvalue_method)
  if (!inherits(control, "sigdots_control")) stop("`control` must come from sigdots_control().")

  # The user's random-number state is put back when sigdots() returns.
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = globalenv(), inherits = FALSE) else NULL
  on.exit({
    if (had_seed) assign(".Random.seed", old_seed, envir = globalenv())
    else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
      rm(".Random.seed", envir = globalenv())
  }, add = TRUE)

  ext <- .sigdots_extract(x, coords, genes, assay, candidate_labels)
  inp <- .sigdots_check_inputs(ext$x, ext$coords, K0, ext$candidate_labels, cluster_method, n_pcs,
                               vecchia_neighbors, alpha, B_min, B_max, n_cores, seed,
                               normal_n_initial, normal_n_refine)
  candidate_labels <- ext$candidate_labels
  n_cores <- inp$n_cores
  if (.Platform$OS.type == "windows" && n_cores > 1L) {
    message("On Windows SigDoTS runs on 1 core (parallel::mclapply() needs process forking). ",
            "The result does not depend on the number of cores.")
    n_cores <- 1L
  }

  null_args <- list(
    r_cap = control$r_cap, ridge = control$ridge, nugget = control$nugget,
    spatial_method = spatial_method, max_exact_peak_gib = control$max_exact_memory_gib,
    vecchia_neighbors = as.integer(vecchia_neighbors), ell_neighbor = control$ell_neighbor,
    allow_fallback = control$kmeans_fallback)
  t0 <- proc.time()[["elapsed"]]
  fit <- spa_sigtest_multicluster(
    X = inp$x, coords = inp$coords, K0 = inp$K0,
    B_min = as.integer(B_min), B_max = as.integer(B_max),
    bootstrap_B_max_cap = control$B_cap, alpha = alpha,
    k_nn = control$k_nn, n_comp_min = control$n_comp_min,
    ci_pca_dims = as.integer(n_pcs), min_node_size = control$min_node_size,
    min_child_size = control$min_child_size, seed = as.integer(seed),
    cluster_method = cluster_method, bayesspace_args = cluster_args,
    null_args = null_args, verbose = isTRUE(verbose >= 2), n_cores = n_cores,
    observed_clustering = inp$candidate_labels,
    initial_seed = as.integer(control$candidate_seed %||% seed),
    progress = isTRUE(verbose >= 1) && !isTRUE(verbose >= 2),
    pvalue_method = if (pvalue_method == "monte_carlo") "bootstrap" else "normal_adaptive",
    normal_n_initial = as.integer(normal_n_initial), normal_n_refine = as.integer(normal_n_refine),
    normal_band_multiplier = control$normal_band)
  elapsed <- proc.time()[["elapsed"]] - t0

  settings <- list(K0 = inp$K0, cluster_method = cluster_method, input = ext$source,
    candidate_labels_supplied = !is.null(candidate_labels), n_pcs = as.integer(n_pcs),
    spatial_method = spatial_method, vecchia_neighbors = as.integer(vecchia_neighbors),
    alpha = alpha, pvalue_method = pvalue_method, B_min = as.integer(B_min), B_max = as.integer(B_max),
    normal_n_initial = as.integer(normal_n_initial), normal_n_refine = as.integer(normal_n_refine),
    n_cores = n_cores, seed = as.integer(seed), control = unclass(control))
  res <- .sigdots_result(fit, inp, settings, call, elapsed)
  .sigdots_warnings(res)
  res
}

#' Settings of sigdots() that rarely need changing
#'
#' `sigdots_control()` collects the settings of [sigdots()] that rarely need changing. Pass its
#' result as the `control` argument of [sigdots()], for example
#' `sigdots(x, coords, K0 = 10, control = sigdots_control(min_child_size = 8))`; settings not
#' named keep their defaults.
#'
#' @param k_nn The number of nearest spots each spot is linked to (a whole number, 6 by
#'   default; on the hexagonal Visium array each spot has 6 nearest neighbors). Two candidate
#'   domains are adjacent, and can be merged into one node of the tree, when some of their
#'   spots are linked. The same links are used for every null replicate.
#' @param n_comp_min A number greater than 0 and at most 1 (0.05 by default). When the spots of
#'   a candidate domain fall into separate pieces on the nearest-neighbor links, pieces with
#'   fewer spots than this share of the candidate domain are ignored when deciding which
#'   candidate domains are adjacent, so that a few stray spots do not make distant candidate
#'   domains adjacent. If ignoring them would leave the candidate domains unconnected, all
#'   pieces are used.
#' @param min_node_size The minimum node size, a whole number (20 by default). A node of the
#'   tree with fewer spots is not tested and is reported as a retained domain.
#' @param min_child_size The minimum child size, a whole number (10 by default). A candidate
#'   split that would leave fewer spots than this in either child region is not tested, and the
#'   node is reported as a retained domain. A null replicate whose root split leaves fewer spots
#'   in a child region is invalid and is replaced (step 8 of "How SigDoTS works" in
#'   [sigdots()]).
#' @param B_cap The largest number of valid null replicates a single Monte Carlo test may use
#'   (a whole number, 5000 by default, at least `B_max`). A test on m of n spots needs about
#'   `(n - 1) / (alpha * (m - 1))` null replicates to reject, so a test on a small node of a
#'   large sample may need more than `B_cap`; that node is then reported as a retained domain
#'   without a test, and [sigdots()] warns. Not used by `pvalue_method = "normal_adaptive"`.
#' @param ell_neighbor Which nearest neighbor sets the length scale of the spatial covariance in
#'   the single-domain null model (a whole number, 5 by default): the length scale of a test is
#'   the median distance from a spot of the node being tested to its `ell_neighbor`-th nearest
#'   neighbor in the node. With 5, the correlation spans the adjacent spots only. A larger value
#'   lets the single-domain null model explain smooth variation over a longer range, so fewer
#'   tests reject.
#' @param r_cap The largest number of spikes in the spiked covariance model of the gene–gene
#'   covariance (a whole number, 30 by default; the upper bound r_max of the paper). The number
#'   actually used is determined from the data at every test.
#' @param ridge,nugget Small non-negative numbers added to the diagonals of the gene–gene
#'   covariance and of the spatial covariance matrices, for numerical stability (both 1e-6 by
#'   default).
#' @param max_exact_memory_gib The largest memory, in GiB (1 GiB = 2^30 bytes), a test may need
#'   for the full-matrix computation of the spatial covariance (a positive number, 16 by
#'   default; reached at about 19,800 spots in the node being tested). With
#'   `spatial_method = "auto"`, a test estimated to need more uses the Vecchia approximation;
#'   with `"exact"`, the run stops and names the options.
#' @param kmeans_fallback `TRUE` (the default) or `FALSE`. For `cluster_method = "banksy"` or
#'   `"bayesspace"`: when the method fails on a null replicate, k-means on the first `n_pcs`
#'   principal components takes its place for that replicate (`summary()` reports how often).
#'   With `FALSE`, such a null replicate is invalid and is replaced. A failure on the observed
#'   data always stops the run.
#' @param candidate_seed The random seed used to make the initial candidate domains (k-means,
#'   BANKSY or BayesSpace), one number. `NULL` (the default) uses the `seed` of [sigdots()].
#'   Setting it separately keeps the candidate domains fixed while `seed` changes the null
#'   replicates.
#' @param normal_band For `pvalue_method = "normal_adaptive"`: a number larger than 1 (10 by
#'   default). A test whose first p-value lies between its threshold divided by `normal_band`
#'   and its threshold multiplied by `normal_band` draws more null replicates, up to
#'   `normal_n_refine`, before deciding.
#'
#' @details Most analyses need none of these changed. The ones you may need: `min_child_size`,
#'   `k_nn` and `n_comp_min`, to follow the settings of a published analysis; `B_cap`, when
#'   [sigdots()] warns about it; `max_exact_memory_gib`, to use the full-matrix computation on a
#'   large sample; `candidate_seed`, to reproduce the candidate domains of an earlier run.
#'
#' @return A list of class `"sigdots_control"` holding the settings, for the `control` argument
#'   of [sigdots()]. Every value is checked when the list is made; an invalid one stops with a
#'   message naming the setting.
#' @seealso [sigdots()].
#' @examples
#' sigdots_control()
#' sigdots_control(min_child_size = 8, B_cap = 20000)
#' @export
sigdots_control <- function(k_nn = 6, n_comp_min = 0.05, min_node_size = 20,
                            min_child_size = 10, B_cap = 5000, ell_neighbor = 5,
                            r_cap = 30, ridge = 1e-6, nugget = 1e-6,
                            max_exact_memory_gib = 16, kmeans_fallback = TRUE,
                            candidate_seed = NULL, normal_band = 10) {
  chk <- function(ok, msg) if (!isTRUE(ok)) stop(msg, call. = FALSE)
  pos_int <- function(v) length(v) == 1L && is.finite(v) && v >= 1 && v == round(v)
  chk(pos_int(k_nn), "k_nn must be a whole number >= 1.")
  chk(length(n_comp_min) == 1L && is.finite(n_comp_min) && n_comp_min > 0 && n_comp_min <= 1,
      "n_comp_min must be in (0, 1].")
  chk(pos_int(min_node_size), "min_node_size must be a whole number >= 1.")
  chk(pos_int(min_child_size), "min_child_size must be a whole number >= 1.")
  chk(pos_int(B_cap), "B_cap must be a whole number >= 1.")
  chk(pos_int(ell_neighbor), "ell_neighbor must be a whole number >= 1.")
  chk(pos_int(r_cap), "r_cap must be a whole number >= 1.")
  chk(length(ridge) == 1L && is.finite(ridge) && ridge >= 0, "ridge must be >= 0.")
  chk(length(nugget) == 1L && is.finite(nugget) && nugget >= 0, "nugget must be >= 0.")
  chk(length(max_exact_memory_gib) == 1L && is.finite(max_exact_memory_gib) &&
        max_exact_memory_gib > 0, "max_exact_memory_gib must be > 0.")
  chk(length(kmeans_fallback) == 1L && is.logical(kmeans_fallback) && !is.na(kmeans_fallback),
      "kmeans_fallback must be TRUE or FALSE.")
  chk(is.null(candidate_seed) || (length(candidate_seed) == 1L && is.finite(candidate_seed)),
      "candidate_seed must be NULL or one number.")
  chk(length(normal_band) == 1L && is.finite(normal_band) && normal_band > 1,
      "normal_band must be one number larger than 1.")
  structure(list(k_nn = as.integer(k_nn), n_comp_min = n_comp_min,
                 min_node_size = as.integer(min_node_size),
                 min_child_size = as.integer(min_child_size), B_cap = as.integer(B_cap),
                 ell_neighbor = as.integer(ell_neighbor), r_cap = as.integer(r_cap),
                 ridge = ridge, nugget = nugget, max_exact_memory_gib = max_exact_memory_gib,
                 kmeans_fallback = kmeans_fallback,
                 candidate_seed = candidate_seed, normal_band = as.numeric(normal_band)),
            class = "sigdots_control")
}

# Checks every input before anything is computed, so that a mistake is reported at once and
# in terms of the user's arguments.
.sigdots_check_inputs <- function(x, coords, K0, candidate_labels, cluster_method, n_pcs,
                                  vecchia_neighbors, alpha, B_min, B_max, n_cores, seed,
                                  normal_n_initial = 10, normal_n_refine = 50) {
  stop_ <- function(...) stop(..., call. = FALSE)
  if (inherits(x, "Matrix") || is.data.frame(x)) x <- as.matrix(x)
  if (!is.matrix(x) || !is.numeric(x)) stop_("`x` must be a numeric matrix: one row per spot, one column per gene.")
  if (inherits(coords, "Matrix") || is.data.frame(coords)) coords <- as.matrix(coords)
  if (!is.matrix(coords) || !is.numeric(coords)) stop_("`coords` must be a numeric matrix with one row per spot and two columns.")
  if (ncol(coords) != 2L) stop_(sprintf("`coords` must have exactly two columns (it has %d).", ncol(coords)))
  if (nrow(x) != nrow(coords)) {
    if (ncol(x) == nrow(coords))
      stop_(sprintf(paste0("`x` has %d rows but `coords` has %d. `x` has %d columns, so it is probably ",
                           "one row per gene; use t(x) to give one row per spot."), nrow(x), nrow(coords), ncol(x)))
    stop_(sprintf("`x` has %d rows (spots) but `coords` has %d.", nrow(x), nrow(coords)))
  }
  n <- nrow(x)
  if (n < 4L) stop_("At least 4 spots are needed.")
  if (anyNA(x) || any(!is.finite(x))) stop_("`x` contains missing or infinite values.")
  if (anyNA(coords) || any(!is.finite(coords))) stop_("`coords` contains missing or infinite values.")
  nn <- RANN::nn2(coords, k = 2L)$nn.dists[, 2L]
  if (stats::median(nn) <= 0)
    stop_(paste0("At least half of the spots share their coordinates with another spot (the median distance ",
                 "from a spot to its nearest other spot is 0). SigDoTS needs distinct spot positions."))

  if (!is.null(candidate_labels)) {
    if (length(candidate_labels) != n)
      stop_(sprintf("`candidate_labels` has %d values; it needs one per spot (%d).", length(candidate_labels), n))
    if (anyNA(candidate_labels)) stop_("`candidate_labels` contains missing values.")
    k_lab <- length(unique(as.character(candidate_labels)))
    if (!is.null(K0) && as.integer(K0) != k_lab)
      stop_(sprintf("K0 = %d, but `candidate_labels` has %d distinct labels.", as.integer(K0), k_lab))
    K0 <- k_lab
  }
  if (is.null(K0)) stop_("Give K0, the number of initial candidate domains (or `candidate_labels`).")
  if (length(K0) != 1L || !is.finite(K0) || K0 < 2 || K0 != round(K0)) stop_("K0 must be a whole number >= 2.")
  if (K0 >= n) stop_(sprintf("K0 = %d must be smaller than the number of spots (%d).", as.integer(K0), n))
  pos_int <- function(v) length(v) == 1L && is.finite(v) && v >= 1 && v == round(v)
  if (!pos_int(n_pcs)) stop_("n_pcs must be a whole number >= 1.")
  if (!pos_int(vecchia_neighbors)) stop_("vecchia_neighbors must be a whole number >= 1.")
  if (length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= 1) stop_("alpha must be in (0, 1).")
  if (!pos_int(B_min) || !pos_int(B_max) || B_max < B_min) stop_("B_min and B_max must be whole numbers with 1 <= B_min <= B_max.")
  if (!pos_int(normal_n_initial) || normal_n_initial < 2)
    stop_("normal_n_initial must be a whole number >= 2.")
  if (!pos_int(normal_n_refine) || normal_n_refine < normal_n_initial)
    stop_("normal_n_refine must be a whole number >= normal_n_initial.")
  if (!pos_int(n_cores)) stop_("n_cores must be a whole number >= 1.")
  if (length(seed) != 1L || !is.finite(seed)) stop_("seed must be one number.")

  needs <- switch(cluster_method,
    bayesspace = c("BayesSpace", "SingleCellExperiment", "SummarizedExperiment"),
    banksy = c("Banksy", "SingleCellExperiment", "SummarizedExperiment"),
    character(0))
  missing_pkgs <- needs[!vapply(needs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_pkgs))
    stop_(sprintf(paste0("cluster_method = \"%s\" needs the Bioconductor package(s) %s. Install with:\n",
                         "  install.packages(\"BiocManager\")\n  BiocManager::install(c(%s))"),
                  cluster_method, paste(missing_pkgs, collapse = ", "),
                  paste0("\"", missing_pkgs, "\"", collapse = ", ")))

  spot_ids <- rownames(x) %||% as.character(seq_len(n))
  list(x = x, coords = coords, K0 = as.integer(K0), candidate_labels = candidate_labels,
       n_cores = as.integer(n_cores), spot_ids = spot_ids)
}
