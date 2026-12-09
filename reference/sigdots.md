# Significance test for spatial domains

`sigdots()` determines which candidate spatial domains of a spatial
transcriptomics sample to retain and which to merge. It starts from an
oversegmentation of the sample into `K0` *initial candidate domains*
(more than the number of domains you expect), arranges them in a
spatially constrained hierarchy (the testing tree) by spatial adjacency
and expression similarity, and tests the candidate splits of the tree
from the root downward, each against the single-domain null hypothesis
that the node being split is one domain. When a test rejects, the two
child regions are retained and tested in turn; when it fails to reject,
they are merged. The nodes that are not split further are the retained
domains. The node-specific thresholds control the family-wise error rate
at `alpha` when the within-domain spatial correlation does not exceed
that specified by the single-domain null model. A merge means only that
the test did not reject at its node-specific threshold, so merged
candidate domains may still differ. The section "How SigDoTS works"
below describes each step.

## Usage

``` r
sigdots(
  x,
  coords = NULL,
  K0 = NULL,
  genes = NULL,
  assay = NULL,
  cluster_method = c("banksy", "kmeans", "bayesspace"),
  candidate_labels = NULL,
  cluster_args = list(),
  n_pcs = 30,
  spatial_method = c("auto", "exact", "vecchia"),
  vecchia_neighbors = 60,
  alpha = 0.05,
  pvalue_method = c("monte_carlo", "normal_adaptive"),
  B_min = 20,
  B_max = 120,
  normal_n_initial = 10,
  normal_n_refine = 50,
  n_cores = 1,
  seed = 1,
  verbose = TRUE,
  control = sigdots_control()
)
```

## Arguments

- x:

  The data, in one of three forms.

  - An **expression matrix**: one row per spot (or cell), one column per
    gene, with the spot identifiers as row names. The values must
    already be normalized, for example log(1 + 10,000 x count / total
    count of the spot), as
    [`Seurat::NormalizeData()`](https://satijalab.org/seurat/reference/NormalizeData.html)
    or
    [`scuttle::logNormCounts()`](https://rdrr.io/pkg/scuttle/man/logNormCounts.html)
    give; do not give raw counts
    ([`sigdots_prepare()`](sigdots_prepare.md) makes the matrix from raw
    counts). Use highly variable genes, typically 1,000 to 3,000. A
    matrix, a data frame or a sparse `Matrix` is accepted. `coords` is
    then required.

  - A **Seurat** object. The expression comes from the normalized
    `"data"` layer of the assay given by `assay` (by default the
    object's default assay), restricted to the genes in `genes` (by
    default the variable genes set by
    [`Seurat::FindVariableFeatures()`](https://satijalab.org/seurat/reference/FindVariableFeatures.html)).
    The spot positions come from the object's image
    ([`Seurat::GetTissueCoordinates()`](https://satijalab.github.io/seurat-object/reference/GetTissueCoordinates.html))
    or FOV unless `coords` is given.

  - A **SpatialExperiment** object, or a SingleCellExperiment or
    SummarizedExperiment with `coords` given (for example a Scanpy
    `.h5ad` file read with `zellkonverter`). The expression comes from
    the `"logcounts"` assay (or the assay given by `assay`), restricted
    to the genes in `genes` (by default all genes when there are at most
    5,000; otherwise `genes` is required). The positions come from
    [`SpatialExperiment::spatialCoords()`](https://rdrr.io/pkg/SpatialExperiment/man/SpatialExperiment-methods.html)
    unless `coords` is given.

  The values are used as they are: genes are not scaled to variance 1,
  so a gene with a larger variance has more weight in the principal
  components and in the cluster index.

- coords:

  The positions of the spots: a matrix or data frame with one row per
  spot, in the same order as the rows of `x` (or, for an object, with
  the spot identifiers as row names), and two columns (x and y). Any
  unit can be used: the distances that matter are compared with the
  distances between neighboring spots of the same sample. Required for a
  matrix `x`; for an object it replaces the positions stored in the
  object.

- K0:

  The number of initial candidate domains, a whole number from 2 up and
  smaller than the number of spots. SigDoTS merges candidate domains
  into retained domains and never splits a candidate domain, so `K0`
  must be larger than the number of domains you expect, and large enough
  that every candidate domain lies inside one true domain; see "Choosing
  K0" below. Not needed when `candidate_labels` is given (if given as
  well, it must equal the number of distinct labels).

- genes:

  A character vector of gene names: the genes to use. For a matrix `x`
  these must be column names of `x`; for an object, row names of the
  object. `NULL` (the default) means all columns of a matrix, the
  variable genes of a Seurat object, or all genes of a SpatialExperiment
  object that has at most 5,000 genes.

- assay:

  For an object only: the name of the assay to take the expression from,
  a character string. `NULL` (the default) means the Seurat object's
  default assay (its `"data"` layer), or the `"logcounts"` assay of a
  SpatialExperiment object.

- cluster_method:

  The upstream domain-detection method: how the spots are divided into
  the `K0` initial candidate domains, and, in every test, how each null
  replicate is divided into candidate domains. One of

  - `"banksy"` (the default): the BANKSY method, which combines each
    spot's expression with information from neighboring spots and so
    gives spatially coherent candidate domains (k-means on the BANKSY
    principal components). Used in the SigDoTS paper for the DLPFC,
    ovarian Visium HD and COAD Xenium analyses. Needs the Bioconductor
    package Banksy (R 4.4 or later); `sigdots()` stops with the
    installation command when it is missing.

  - `"kmeans"`: k-means clustering of the first `n_pcs` principal
    components of `x` (10 random starts, at most 100 iterations). Fast
    and needs no other package; it groups spots by expression only, so
    on real tissue its candidate domains can be scattered across the
    section.

  - `"bayesspace"`: the BayesSpace method, a Bayesian model with a
    spatial prior designed for the regular spot arrays of Visium and ST.
    Needs the Bioconductor package BayesSpace; it runs once for every
    null replicate, which makes it slow.

- candidate_labels:

  Your own initial candidate domains, instead of those of
  `cluster_method`: a vector with one label per spot (numbers, character
  strings or a factor, in the order of the spots, without missing
  values), or, for an object, the name of a metadata column that holds
  them (for example `"seurat_clusters"`). The tree is then built from
  these labels and `K0` is their number of distinct values. The null
  replicates are still divided with `cluster_method`, so the test is
  calibrated for labels made by that method: set `cluster_method` to the
  method your labels come from. `NULL` (the default) means the candidate
  domains are made with `cluster_method`.

- cluster_args:

  A named list of settings passed to BANKSY or BayesSpace (not used for
  k-means). For `"banksy"`: `lambda` (the weight of the neighborhood,
  0.2 by default), `k_geom` (the number of neighbors, 15), `npcs` (the
  number of BANKSY principal components, `min(n_pcs, 20)`) and `use_agf`
  (`FALSE`). For `"bayesspace"`: `platform` (`"Visium"` or `"ST"`,
  `"Visium"` by default), `init.method` (`"mclust"`), `model` (`"t"`),
  `nrep` (5000 MCMC iterations), `burn.in` (100) and `gamma` (3).
  [`list()`](https://rdrr.io/r/base/list.html) (the default) uses all
  these defaults.

- n_pcs:

  The number of principal components of `x` (a whole number, 30 by
  default) used to compute the mean of each candidate domain when the
  candidate domains are merged into the tree, and by k-means to make the
  candidate domains. The cluster index itself uses all genes.

- spatial_method:

  How the spatial covariance of the single-domain null model is computed
  at each test:

  - `"auto"` (the default): the full-matrix computation when its
    estimated peak memory is at most `max_exact_memory_gib` of
    [`sigdots_control()`](sigdots_control.md) (16 GiB, which holds up to
    about 19,800 spots in the node being tested), and the Vecchia
    approximation otherwise.

  - `"exact"`: always the full-matrix computation, with one row and one
    column per spot of the node being tested. Its memory grows with the
    square of the number of spots and its time with the cube; the run
    stops if a test would need more memory than `max_exact_memory_gib`.

  - `"vecchia"`: always the Vecchia approximation, in which each spot
    depends directly only on its `vecchia_neighbors` nearest spots.
    Memory and time grow in proportion to the number of spots.

- vecchia_neighbors:

  For the Vecchia approximation: the number of nearest spots each spot
  depends on (a whole number, 60 by default). More is closer to the
  full-matrix computation and slower.

- alpha:

  The overall error level, a number between 0 and 1 (0.05 by default). A
  test on m of the n spots uses the node-specific threshold
  `alpha * (m - 1) / (n - 1)`; these thresholds control the family-wise
  error rate (the probability of rejecting at least one true
  single-domain null) at `alpha` when the p-values are valid.

- pvalue_method:

  How the p-value of each test is computed from the null replicates:

  - `"monte_carlo"` (the default, used for the main results of the
    SigDoTS paper): the Monte Carlo p-value, (1 + the number of null
    replicates whose cluster index is at most the observed one) / (1 +
    the number of null replicates). It makes no assumption about the
    distribution of the cluster index. The number of null replicates is
    set by `B_min` and `B_max`.

  - `"normal_adaptive"`: the normal-adaptive approximation. The p-value
    is the probability, under a normal distribution with the mean and
    standard deviation of the null replicates' cluster indices, of a
    cluster index at most as large as the observed one. Each test first
    draws `normal_n_initial` null replicates; when the p-value from
    these lies between the test's threshold divided by `normal_band` and
    the threshold multiplied by `normal_band` (see
    [`sigdots_control()`](sigdots_control.md)), it draws more, up to
    `normal_n_refine` in all, and computes the p-value again from all of
    them. A test thus uses 10 or 50 null replicates with the defaults,
    whatever its threshold, whereas a Monte Carlo test needs about
    `1 / threshold` of them to reject; it is therefore much faster for
    the lower tests of a large tree. It relies on the null cluster
    indices having roughly a normal distribution, and on their mean and
    standard deviation, computed from few null replicates. Unlike the
    Monte Carlo p-value, it trades accuracy for speed.

- B_min, B_max:

  For `pvalue_method = "monte_carlo"`: the smallest and the largest
  number of null replicates for one test (whole numbers with
  `1 <= B_min <= B_max`; 20 and 120 by default, the values the SigDoTS
  paper uses for experimental data; its simulations use 10 and 50).

  - A test draws at least `B_min` null replicates and stops as soon as
    its decision can no longer change (sequential stopping), so a test
    that clearly cannot reject stops early.

  - When `1 / (B_max + 1)` is larger than the test's threshold, the
    p-value could never reach the threshold; `B_max` is then raised for
    that test to `ceiling(1 / threshold) - 1`, up to `B_cap` of
    [`sigdots_control()`](sigdots_control.md).

  - Only valid null replicates are counted; see step 8 of "How SigDoTS
    works".

  - Larger values give finer p-values; the run time grows in proportion.
    The family-wise error control does not depend on `B_min` and
    `B_max`.

- normal_n_initial, normal_n_refine:

  For `pvalue_method = "normal_adaptive"`: the number of null replicates
  every test starts with (a whole number from 2 up, 10 by default), and
  the number it uses in all when its first p-value is near the threshold
  (a whole number not smaller than `normal_n_initial`, 50 by default).
  The defaults are those described in the SigDoTS paper. Larger values
  make the mean and standard deviation more precise.

- n_cores:

  The number of CPU cores used to draw the null replicates of each test
  and rerun the domain-detection method on them in parallel (a whole
  number, 1 by default). The result does not depend on it. On Windows
  only 1 core is used, because the parallel computation relies on
  process forking
  ([`parallel::mclapply()`](https://rdrr.io/r/parallel/mclapply.html)).

- seed:

  The random seed, one number (1 by default). The same data, arguments
  and seed give the same result on any number of cores. Each null
  replicate has its own seed, derived from `seed`, the node and the
  replicate's number. The random-number state of your session is
  restored when `sigdots()` returns.

- verbose:

  How much progress to print: `TRUE` (the default) prints one line per
  test (its node, number of spots, decision, number of null replicates
  and time); `FALSE` prints nothing; `2` prints the detailed progress of
  every computation (developer output, in the code's own terms).

- control:

  The settings that rarely need changing, made with
  [`sigdots_control()`](sigdots_control.md).

## Value

An object of class `"sigdots"`. Read it with `print(fit)` (the testing
tree), `summary(fit)` (the settings and one row per test; see
[`summary.sigdots()`](summary.sigdots.md)), [`domains()`](domains.md)
(the retained domain of every spot as a table), `plot(fit)` (maps and
the tree; see [`plot.sigdots()`](plot.sigdots.md)) and
[`add_domains()`](add_domains.md) (writes the domains into a Seurat or
SpatialExperiment object). For programming, the object is a list with
these components:

- `domains`:

  Integer vector, one value per spot in the order of the input: the
  retained domain of the spot, numbered 1, 2, ... from left to right in
  the printed tree.

- `domain_nodes`:

  The node numbers of the retained domains, in the order of their
  numbers.

- `candidate_domains`, `candidate_names`:

  The initial candidate domain of every spot, numbered 1 to `K0`, and
  the name of each candidate domain (your own label when
  `candidate_labels` was given).

- `tree`:

  A data frame with one row per node of the testing tree: `node`,
  `parent`, `left` and `right` (node numbers; `NA` where there is none),
  `is_candidate_domain` (a leaf of the tree), `spots`,
  `candidate_domains` (how many descend from the node) and `merge_score`
  (the increase in the within-region sum of squares caused by the merge
  that made the node).

- `root`:

  The node number of the root of the tree.

- `spot_indices`, `groups_under`:

  Lists named by node number: the row numbers of the spots under each
  node, and the candidate domains descending from each node.

- `tests`:

  A data frame with one row per node the testing reached, from the root,
  with the columns of `summary(fit)$tests` and more: `parent`,
  `left_spots`, `right_spots`, `tested`, `skip_reason`, `null_median`
  (median cluster index of the null replicates), `null_max` (the number
  of valid null replicates the test could have used), `null_drawn` (null
  replicates drawn), `null_replaced` (invalid ones, discarded and
  replaced and not counted in `null_used`), `null_invalid_reasons` (why
  they were invalid), `limit_reached` (the limit on additional draws was
  reached before the test had `null_max` valid ones),
  `null_kmeans_fallback` (valid ones on which k-means took the place of
  the domain-detection method), `clearer` (null replicates whose cluster
  index is at most the observed one), `stop_reason`, `p_initial` and
  `refined` (normal-adaptive approximation: the p-value from the first
  null replicates, and whether more were drawn), `ell` (the length scale
  of the spatial covariance used at the test, in the unit of `coords`),
  `backend` and `vecchia_neighbors` (the spatial computation) and
  `pieces` (sizes of separate pieces, see
  [`summary.sigdots()`](summary.sigdots.md)).

- `null_statistics`:

  A list named by node number: the cluster indices of the valid null
  replicates of each test, in the order they were drawn.

- `coords`, `spot_ids`, `n_spots`, `n_genes`:

  The positions and identifiers of the spots, and the size of the data.

- `spot_pieces`:

  `NULL`, or, when the initial candidate domains could not all be joined
  along the nearest-neighbor links because the spots form separate
  pieces, the sizes of those pieces (they were then joined by their
  closest spots; see step 7 below).

- `settings`:

  A list of the arguments used, including `control`.

- `call`, `elapsed_sec`, `version`:

  The call, the run time in seconds and the version of SigDoTS.

## How SigDoTS works

1.  **Initial candidate domains.** The spots are divided into `K0`
    initial candidate domains with `cluster_method`, or taken from
    `candidate_labels`. SigDoTS never splits a candidate domain; it
    decides which candidate domains belong together. It therefore
    assumes that each candidate domain lies inside one true domain.

2.  **The testing tree.** Each spot is linked to its `k_nn` nearest
    spots (see [`sigdots_control()`](sigdots_control.md)); two candidate
    domains are adjacent when some of their spots are linked. Of all
    pairs of adjacent regions, the pair whose merge increases the
    within-region sum of squares the least (Ward linkage, computed on
    the means of the regions in the first `n_pcs` principal components)
    is merged, and this is repeated until one region is left. The result
    is a spatially constrained hierarchy, a binary tree whose root is
    the whole sample and whose leaves are the initial candidate domains;
    every merge in it joins two adjacent regions.

3.  **The cluster index.** The candidate splits are tested from the
    root. The cluster index (CI) of a candidate split is the
    within-region sum of squares of its two child regions divided by the
    total sum of squares of the node, summed over all genes: a number
    between 0 and 1; smaller values indicate greater separation.

4.  **The null distribution.** To judge whether the observed cluster
    index is small, SigDoTS draws null replicates for the spots of the
    node from the single-domain null model (step 5). Each null replicate
    is divided into as many candidate domains as descend from the node,
    with the same `cluster_method`; its tree is built in the same way,
    and the cluster index of its root split is computed. Because the
    null replicates go through the same domain-detection method and the
    same tree building as the data, the comparison accounts for the
    post-selection bias: the separation that domain detection finds even
    in data with only one domain.

5.  **The single-domain null model.** In the model, every spot of the
    node has the same mean expression, and the noise is correlated both
    between genes and between nearby spots.

    - The spatial covariance is specified in advance from the spatial
      coordinates, not fitted to the expression values: a Matérn-3/2
      kernel of the distance between two spots, whose length scale is
      the median distance from a spot of the node to its fifth-nearest
      neighbor in the node (`ell_neighbor` of
      [`sigdots_control()`](sigdots_control.md)). The correlation
      therefore spans the adjacent spots only (it is 0.48 between
      adjacent spots of a Visium array). Within one section, spatial
      correlation over a longer range and a difference between domains
      cannot be attributed to either source (spatial confounding), so
      the range has to be stated in advance; variation over a longer
      range is treated as a difference between domains.

    - The gene–gene covariance is estimated from the data of the node,
      with the node's mean and the specified spatial covariance removed,
      as a spiked covariance model: a few spikes (at most `r_cap`) plus
      independent noise of equal variance.

    - Drawing from the model needs a factor of the spatial covariance
      matrix of the node's spots, from the full-matrix computation or
      the Vecchia approximation (`spatial_method`).

6.  **The decision.** The p-value (`pvalue_method`) is compared with the
    node-specific threshold `alpha * (m - 1) / (n - 1)` for a node of m
    of the n spots. If it is at most the threshold, the test rejects the
    single-domain null: the two child regions are retained and each is
    tested in turn. Otherwise they are merged and the node is a retained
    domain; a merge means only that the test did not reject at the
    node's threshold, which is smaller for smaller nodes, so merged
    candidate domains may still differ. With this hierarchical
    adjustment, the family-wise error rate (the probability of rejecting
    at least one true single-domain null) is at most `alpha` when the
    p-values are valid (the scheme of Kimes et al., 2017).

7.  **Nodes that are not tested.** A node with fewer than
    `min_node_size` spots (the minimum node size), a node whose
    candidate split would leave fewer than `min_child_size` spots in a
    child region (the minimum child size), and a single candidate domain
    are retained domains without a test. If the initial candidate
    domains cannot all be joined along the nearest-neighbor links
    because the spots form separate pieces (tissue in several parts),
    the pieces are joined by their closest spots before the tree is
    built (see [`summary.sigdots()`](summary.sigdots.md)).

8.  **Invalid null replicates.** A null replicate is valid when the
    domain-detection pipeline gives a testable root split on it. It is
    invalid when its candidate domains are not all spatially connected
    along the nearest-neighbor links, when a child region of its root
    split has fewer than `min_child_size` spots, or when the pipeline
    fails on it in another way. An invalid one is discarded, and the
    next one in seed order is drawn as a replacement, up to
    `max(20, ceiling(B / 4))` additional draws for a Monte Carlo test
    that uses up to `B` valid ones (with the normal-adaptive
    approximation, a test draws at most `normal_n_refine`, or `B_max` if
    larger, in all). If that limit is reached, the p-value is computed
    from the valid ones and the test rejects only if it is at most the
    threshold; if none is valid, the node is a retained domain without a
    test. [`summary()`](https://rdrr.io/r/base/summary.html) lists how
    many were invalid and why. When `cluster_method` is BANKSY or
    BayesSpace and the method fails on a null replicate, k-means takes
    its place there (`kmeans_fallback` of
    [`sigdots_control()`](sigdots_control.md)).

## Choosing K0

`K0` must be larger than the number of domains you expect, and fine
enough that every candidate domain lies inside one true domain, because
a candidate domain that straddles two true domains can never be split.
About twice the expected number of domains is a reasonable start. A very
large `K0` makes the lower nodes of the tree small, and small nodes have
small thresholds, so a Monte Carlo test there needs many null replicates
to reject.

## Run time and memory

Almost all of the time goes into the null replicates, on each of which
the domain-detection method is rerun as on the data; a test uses up to
`B_max` of them, or more where its threshold requires it. Measured with
BANKSY candidate domains (`K0 = 15`) on one core, as time per null
replicate and peak memory of the R process, by the number of spots or
cells in the node being tested: 1,189, 1.3 seconds and at most 2.6 GiB;
3,784, 5.5 seconds and at most 3.3 GiB; 13,690, 30 seconds and at most
14.6 GiB; 25,343 (Vecchia approximation), 45 seconds and at most 10.3
GiB; 365,416 (a whole Xenium section, Vecchia approximation), 10.1
minutes and 92 GiB. Every core holds its own copy of the data, so choose
`n_cores` by the memory available; on the 25,343-cell node, 4 cores were
2.9 times as fast as one, 8 cores 4.4 times and 16 cores 6.1 times.
`pvalue_method = "normal_adaptive"` reduces the number of null
replicates of the lower tests of a large tree.

## Warnings at the end of a run

- *No null replicate gave a testable split at ... node(s) of the tree*:
  the node is reported as a retained domain without a test; the message
  gives the reasons.

- *The limit on additional draws was reached at ... test(s)*: many null
  replicates were invalid there, and the p-value comes from fewer valid
  ones than planned. This happens where the spots of a node lie in many
  small separate pieces; see [`vignette("faq")`](../articles/faq.md).

- *cluster_method = ... failed on some null replicates, and k-means took
  its place there*: the domain-detection method failed there.

- *At ... node(s) of the tree the test would need more than B_cap = ...
  null replicates*: raise `B_cap` in
  [`sigdots_control()`](sigdots_control.md), or accept that node as a
  retained domain.

- *The initial candidate domains could not all be joined along the ...
  links*: the spots form separate pieces, which were joined by their
  closest spots to build the tree; see
  [`summary.sigdots()`](summary.sigdots.md).

Before computing anything, `sigdots()` checks its input and stops with a
message that names the argument at fault (for example, when `x` has as
many columns as `coords` has rows, it suggests `t(x)`). A failure of the
domain-detection method on the observed data stops the run. The warnings
and the common errors are explained in
[`vignette("faq")`](../articles/faq.md).

## References

Wang H, Cao F, Shen H, Liu Y, Yan G (2026). Statistical significance
testing for spatial domain detection in spatial transcriptomics.
Manuscript.

Kimes PK, Liu Y, Hayes DN, Marron JS (2017). Statistical significance
for hierarchical clustering. *Biometrics* 73(3), 811-821.

Vecchia AV (1988). Estimation and model identification for continuous
spatial processes. *Journal of the Royal Statistical Society Series B*
50(2), 297-312.

Katzfuss M, Guinness J (2021). A general framework for Vecchia
approximations of Gaussian processes. *Statistical Science* 36(1),
124-141.

Singhal V, Chou N, Lee J, et al. (2024). BANKSY unifies cell typing and
tissue domain segmentation for scalable spatial omics data analysis.
*Nature Genetics* 56(3), 431-441.

Zhao E, Stone MR, Ren X, et al. (2021). Spatial transcriptomics at
subspot resolution with BayesSpace. *Nature Biotechnology* 39(11),
1375-1384.

## See also

[`sigdots_control()`](sigdots_control.md) for the other settings,
[`summary.sigdots()`](summary.sigdots.md) for reading the result,
[`vignette("SigDoTS")`](../articles/SigDoTS.md) for a worked example,
[`vignette("own-data")`](../articles/own-data.md) for Seurat and
SpatialExperiment objects and the choice of settings,
[`vignette("how-it-works")`](../articles/how-it-works.md) for the method
with figures.

## Examples

``` r
# \donttest{
# k-means candidate domains need no other package; about 25 seconds on one core
fit <- sigdots(sigdots_example$x, sigdots_example$coords, K0 = 5, cluster_method = "kmeans")
#> SigDoTS: 900 spots, 200 genes; 5 initial candidate domains; testing from the root of the tree
#>   test at node 9 (900 spots, 5 candidate domains): split (115 null replicates) [15 s]
#>   test at node 8 (600 spots, 4 candidate domains): split (117 null replicates) [10 s]
#>   test at node 6 (300 spots, 2 candidate domains): no split (20 null replicates) [1 s]
#>   test at node 7 (300 spots, 2 candidate domains): no split (20 null replicates) [1 s]
fit
#> SigDoTS: 900 spots, 200 genes
#> Retained domains: 3   (spots per domain: 300, 300, 300)
#> 
#> Testing tree ([node] spots, candidate domains: decision):
#> [9] 900 spots, candidate domains 1,2,3,4,5: split
#> ├── [5] 300 spots, candidate domain 5   => DOMAIN 1
#> └── [8] 600 spots, candidate domains 1,2,3,4: split
#>     ├── [6] 300 spots, candidate domains 3,4: no split   => DOMAIN 2
#>     │   ├── candidate domain 3  94 spots
#>     │   └── candidate domain 4  206 spots
#>     └── [7] 300 spots, candidate domains 1,2: no split   => DOMAIN 3
#>         ├── candidate domain 1  153 spots
#>         └── candidate domain 2  147 spots
#> 
#> Use summary() for the tests.
summary(fit)
#> SigDoTS 0.3.1
#> Data:     900 spots x 200 genes
#> Start:    k-means on 30 principal components; 5 initial candidate domains
#> Spatial:  full-matrix computation up to 16 GiB per test, Vecchia approximation (60 neighbors) above
#> Alpha:    0.05 (overall error level)
#> P-values: Monte Carlo
#> 
#> Retained domains: 3   (spots per domain: 300, 300, 300)
#> 
#> Testing tree:
#> [9] 900 spots, candidate domains 1,2,3,4,5: split
#> ├── [5] 300 spots, candidate domain 5   => DOMAIN 1
#> └── [8] 600 spots, candidate domains 1,2,3,4: split
#>     ├── [6] 300 spots, candidate domains 3,4: no split   => DOMAIN 2
#>     │   ├── candidate domain 3  94 spots
#>     │   └── candidate domain 4  206 spots
#>     └── [7] 300 spots, candidate domains 1,2: no split   => DOMAIN 3
#>         ├── candidate domain 1  153 spots
#>         └── candidate domain 2  147 spots
#> 
#> Tests, from the root:
#>  test spots    CI null_used      p threshold decision
#>   [9]   900 0.725       115 0.0086    0.0500    split
#>   [8]   600 0.914       117 0.0085    0.0333    split
#>   [6]   300 0.959        20 0.4286    0.0166 no split
#>   [7]   300 0.959        20 0.4286    0.0166 no split
table(domain = domains(fit)$domain, true_region = sigdots_example$region)
#>       true_region
#> domain   1   2   3
#>      1   0   0 300
#>      2 300   0   0
#>      3   0 300   0
plot(fit)

plot(fit, type = "tree")


# fewer null replicates per test, on 2 cores
fit2 <- sigdots(sigdots_example$x, sigdots_example$coords, K0 = 5, cluster_method = "kmeans",
                B_min = 10, B_max = 50, n_cores = 2)
#> SigDoTS: 900 spots, 200 genes; 5 initial candidate domains; testing from the root of the tree
#>   test at node 9 (900 spots, 5 candidate domains): split (49 null replicates) [30 s]
#>   test at node 8 (600 spots, 4 candidate domains): split (50 null replicates) [32 s]
#>   test at node 6 (300 spots, 2 candidate domains): no split (10 null replicates) [4 s]
#>   test at node 7 (300 spots, 2 candidate domains): no split (10 null replicates) [4 s]

# the normal-adaptive approximation of the p-value
fit3 <- sigdots(sigdots_example$x, sigdots_example$coords, K0 = 5, cluster_method = "kmeans",
                pvalue_method = "normal_adaptive")
#> SigDoTS: 900 spots, 200 genes; 5 initial candidate domains; testing from the root of the tree
#>   test at node 9 (900 spots, 5 candidate domains): split (10 null replicates) [2 s]
#>   test at node 8 (600 spots, 4 candidate domains): split (10 null replicates) [1 s]
#>   test at node 6 (300 spots, 2 candidate domains): no split (10 null replicates) [0 s]
#>   test at node 7 (300 spots, 2 candidate domains): no split (10 null replicates) [0 s]
summary(fit3)
#> SigDoTS 0.3.1
#> Data:     900 spots x 200 genes
#> Start:    k-means on 30 principal components; 5 initial candidate domains
#> Spatial:  full-matrix computation up to 16 GiB per test, Vecchia approximation (60 neighbors) above
#> Alpha:    0.05 (overall error level)
#> P-values: normal-adaptive approximation (10 null replicates per test, 50 when p is near the threshold)
#> 
#> Retained domains: 3   (spots per domain: 300, 300, 300)
#> 
#> Testing tree:
#> [9] 900 spots, candidate domains 1,2,3,4,5: split
#> ├── [5] 300 spots, candidate domain 5   => DOMAIN 1
#> └── [8] 600 spots, candidate domains 1,2,3,4: split
#>     ├── [6] 300 spots, candidate domains 3,4: no split   => DOMAIN 2
#>     │   ├── candidate domain 3  94 spots
#>     │   └── candidate domain 4  206 spots
#>     └── [7] 300 spots, candidate domains 1,2: no split   => DOMAIN 3
#>         ├── candidate domain 1  153 spots
#>         └── candidate domain 2  147 spots
#> 
#> Tests, from the root:
#>  test spots    CI null_used        p threshold decision
#>   [9]   900 0.725        10 4.3e-260    0.0500    split
#>   [8]   600 0.914        10 8.3e-318    0.0333    split
#>   [6]   300 0.959        10   0.4596    0.0166 no split
#>   [7]   300 0.959        10   0.6020    0.0166 no split
# }
```
