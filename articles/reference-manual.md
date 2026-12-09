# Reference manual

This page is the complete documentation of SigDoTS: every function, what
it does, and every argument with its meaning, its allowed values and its
default, followed by what the function returns and an example. It is the
same text as the help pages in R ([`?sigdots`](../reference/sigdots.md),
[`?sigdots_control`](../reference/sigdots_control.md), …), gathered on
one page in the order in which you would use the functions. The same
manual as a PDF: [SigDoTS-manual.pdf](../SigDoTS-manual.pdf).

## `sigdots()`: Significance test for spatial domains

#### Description

[`sigdots()`](../reference/sigdots.md) determines which candidate
spatial domains of a spatial transcriptomics sample to retain and which
to merge. It starts from an oversegmentation of the sample into `K0`
*initial candidate domains* (more than the number of domains you
expect), arranges them in a spatially constrained hierarchy (the testing
tree) by spatial adjacency and expression similarity, and tests the
candidate splits of the tree from the root downward, each against the
single-domain null hypothesis that the node being split is one domain.
When a test rejects, the two child regions are retained and tested in
turn; when it fails to reject, they are merged. The nodes that are not
split further are the retained domains. The node-specific thresholds
control the family-wise error rate at `alpha` when the within-domain
spatial correlation does not exceed that specified by the single-domain
null model. A merge means only that the test did not reject at its
node-specific threshold, so merged candidate domains may still differ.
The section "How SigDoTS works" below describes each step.

#### Usage

``` R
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

#### Arguments

[TABLE]

#### Value

An object of class `“sigdots”`. Read it with `print(fit)` (the testing
tree), `summary(fit)` (the settings and one row per test; see
[`summary.sigdots()`](../reference/summary.sigdots.md)),
[`domains()`](../reference/domains.md) (the retained domain of every
spot as a table), `plot(fit)` (maps and the tree; see
[`plot.sigdots()`](../reference/plot.sigdots.md)) and
[`add_domains()`](../reference/add_domains.md) (writes the domains into
a Seurat or SpatialExperiment object). For programming, the object is a
list with these components:

- `domains` :

  Integer vector, one value per spot in the order of the input: the
  retained domain of the spot, numbered 1, 2, … from left to right in
  the printed tree.

- `domain_nodes` :

  The node numbers of the retained domains, in the order of their
  numbers.

- `candidate_domains`, `candidate_names` :

  The initial candidate domain of every spot, numbered 1 to `K0`, and
  the name of each candidate domain (your own label when
  `candidate_labels` was given).

- `tree` :

  A data frame with one row per node of the testing tree: `node`,
  `parent`, `left` and `right` (node numbers; `NA` where there is none),
  `is_candidate_domain` (a leaf of the tree), `spots`,
  `candidate_domains` (how many descend from the node) and `merge_score`
  (the increase in the within-region sum of squares caused by the merge
  that made the node).

- `root` :

  The node number of the root of the tree.

- `spot_indices`, `groups_under` :

  Lists named by node number: the row numbers of the spots under each
  node, and the candidate domains descending from each node.

- `tests` :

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
  [`summary.sigdots()`](../reference/summary.sigdots.md)).

- `null_statistics` :

  A list named by node number: the cluster indices of the valid null
  replicates of each test, in the order they were drawn.

- `coords`, `spot_ids`, `n_spots`, `n_genes` :

  The positions and identifiers of the spots, and the size of the data.

- `spot_pieces` :

  `NULL`, or, when the initial candidate domains could not all be joined
  along the nearest-neighbor links because the spots form separate
  pieces, the sizes of those pieces (they were then joined by their
  closest spots; see step 7 below).

- `settings` :

  A list of the arguments used, including `control`.

- `call`, `elapsed_sec`, `version` :

  The call, the run time in seconds and the version of SigDoTS.

#### How SigDoTS works

1.  **Initial candidate domains.** The spots are divided into `K0`
    initial candidate domains with `cluster_method`, or taken from
    `candidate_labels`. SigDoTS never splits a candidate domain; it
    decides which candidate domains belong together. It therefore
    assumes that each candidate domain lies inside one true domain.

2.  **The testing tree.** Each spot is linked to its `k_nn` nearest
    spots (see [`sigdots_control()`](../reference/sigdots_control.md));
    two candidate domains are adjacent when some of their spots are
    linked. Of all pairs of adjacent regions, the pair whose merge
    increases the within-region sum of squares the least (Ward linkage,
    computed on the means of the regions in the first `n_pcs` principal
    components) is merged, and this is repeated until one region is
    left. The result is a spatially constrained hierarchy, a binary tree
    whose root is the whole sample and whose leaves are the initial
    candidate domains; every merge in it joins two adjacent regions.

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
      [`sigdots_control()`](../reference/sigdots_control.md)). The
      correlation therefore spans the adjacent spots only (it is 0.48
      between adjacent spots of a Visium array). Within one section,
      spatial correlation over a longer range and a difference between
      domains cannot be attributed to either source (spatial
      confounding), so the range has to be stated in advance; variation
      over a longer range is treated as a difference between domains.

    - The gene–gene covariance is estimated from the data of the node,
      with the node’s mean and the specified spatial covariance removed,
      as a spiked covariance model: a few spikes (at most `r_cap`) plus
      independent noise of equal variance.

    - Drawing from the model needs a factor of the spatial covariance
      matrix of the node’s spots, from the full-matrix computation or
      the Vecchia approximation (`spatial_method`).

6.  **The decision.** The p-value (`pvalue_method`) is compared with the
    node-specific threshold `alpha * (m - 1) / (n - 1)` for a node of m
    of the n spots. If it is at most the threshold, the test rejects the
    single-domain null: the two child regions are retained and each is
    tested in turn. Otherwise they are merged and the node is a retained
    domain; a merge means only that the test did not reject at the
    node’s threshold, which is smaller for smaller nodes, so merged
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
    built (see [`summary.sigdots()`](../reference/summary.sigdots.md)).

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
    [`sigdots_control()`](../reference/sigdots_control.md)).

#### Choosing K0

`K0` must be larger than the number of domains you expect, and fine
enough that every candidate domain lies inside one true domain, because
a candidate domain that straddles two true domains can never be split.
About twice the expected number of domains is a reasonable start. A very
large `K0` makes the lower nodes of the tree small, and small nodes have
small thresholds, so a Monte Carlo test there needs many null replicates
to reject.

#### Run time and memory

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
`pvalue_method = “normal_adaptive”` reduces the number of null
replicates of the lower tests of a large tree.

#### Warnings at the end of a run

- *No null replicate gave a testable split at … node(s) of the tree*:
  the node is reported as a retained domain without a test; the message
  gives the reasons.

- *The limit on additional draws was reached at … test(s)*: many null
  replicates were invalid there, and the p-value comes from fewer valid
  ones than planned. This happens where the spots of a node lie in many
  small separate pieces; see `vignette(“faq”)`.

- *cluster_method = … failed on some null replicates, and k-means took
  its place there*: the domain-detection method failed there.

- *At … node(s) of the tree the test would need more than B_cap = … null
  replicates*: raise `B_cap` in
  [`sigdots_control()`](../reference/sigdots_control.md), or accept that
  node as a retained domain.

- *The initial candidate domains could not all be joined along the …
  links*: the spots form separate pieces, which were joined by their
  closest spots to build the tree; see
  [`summary.sigdots()`](../reference/summary.sigdots.md).

Before computing anything, [`sigdots()`](../reference/sigdots.md) checks
its input and stops with a message that names the argument at fault (for
example, when `x` has as many columns as `coords` has rows, it suggests
`t(x)`). A failure of the domain-detection method on the observed data
stops the run. The warnings and the common errors are explained in
`vignette(“faq”)`.

#### References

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

Singhal V, Chou N, Lee J, et al. (2024). BANKSY unifies cell typing and
tissue domain segmentation for scalable spatial omics data analysis.
*Nature Genetics* 56(3), 431-441.

Zhao E, Stone MR, Ren X, et al. (2021). Spatial transcriptomics at
subspot resolution with BayesSpace. *Nature Biotechnology* 39(11),
1375-1384.

#### See Also

[`sigdots_control()`](../reference/sigdots_control.md) for the other
settings, [`summary.sigdots()`](../reference/summary.sigdots.md) for
reading the result, `vignette(“SigDoTS”)` for a worked example,
`vignette(“own-data”)` for Seurat and SpatialExperiment objects and the
choice of settings, `vignette(“how-it-works”)` for the method with
figures.

#### Examples

``` R

# k-means candidate domains need no other package; about 25 seconds on one core
fit <- sigdots(sigdots_example$x, sigdots_example$coords, K0 = 5, cluster_method = "kmeans")
fit
summary(fit)
table(domain = domains(fit)$domain, true_region = sigdots_example$region)
plot(fit)
plot(fit, type = "tree")

# fewer null replicates per test, on 2 cores
fit2 <- sigdots(sigdots_example$x, sigdots_example$coords, K0 = 5, cluster_method = "kmeans",
                B_min = 10, B_max = 50, n_cores = 2)

# the normal-adaptive approximation of the p-value
fit3 <- sigdots(sigdots_example$x, sigdots_example$coords, K0 = 5, cluster_method = "kmeans",
                pvalue_method = "normal_adaptive")
summary(fit3)
```

## `sigdots_control()`: Settings of sigdots() that rarely need changing

#### Description

[`sigdots_control()`](../reference/sigdots_control.md) collects the
settings of [`sigdots()`](../reference/sigdots.md) that rarely need
changing. Pass its result as the `control` argument of
[`sigdots()`](../reference/sigdots.md), for example
`sigdots(x, coords, K0 = 10, control = sigdots_control(min_child_size = 8))`;
settings not named keep their defaults.

#### Usage

``` R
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

#### Arguments

|  |  |
|----|----|
| `k_nn` | The number of nearest spots each spot is linked to (a whole number, 6 by default; on the hexagonal Visium array each spot has 6 nearest neighbors). Two candidate domains are adjacent, and can be merged into one node of the tree, when some of their spots are linked. The same links are used for every null replicate. |
| `n_comp_min` | A number greater than 0 and at most 1 (0.05 by default). When the spots of a candidate domain fall into separate pieces on the nearest-neighbor links, pieces with fewer spots than this share of the candidate domain are ignored when deciding which candidate domains are adjacent, so that a few stray spots do not make distant candidate domains adjacent. If ignoring them would leave the candidate domains unconnected, all pieces are used. |
| `min_node_size` | The minimum node size, a whole number (20 by default). A node of the tree with fewer spots is not tested and is reported as a retained domain. |
| `min_child_size` | The minimum child size, a whole number (10 by default). A candidate split that would leave fewer spots than this in either child region is not tested, and the node is reported as a retained domain. A null replicate whose root split leaves fewer spots in a child region is invalid and is replaced (step 8 of "How SigDoTS works" in [`sigdots()`](../reference/sigdots.md)). |
| `B_cap` | The largest number of valid null replicates a single Monte Carlo test may use (a whole number, 5000 by default, at least `B_max`). A test on m of n spots needs about `(n - 1) / (alpha * (m - 1))` null replicates to reject, so a test on a small node of a large sample may need more than `B_cap`; that node is then reported as a retained domain without a test, and [`sigdots()`](../reference/sigdots.md) warns. Not used by `pvalue_method = “normal_adaptive”`. |
| `ell_neighbor` | Which nearest neighbor sets the length scale of the spatial covariance in the single-domain null model (a whole number, 5 by default): the length scale of a test is the median distance from a spot of the node being tested to its `ell_neighbor`-th nearest neighbor in the node. With 5, the correlation spans the adjacent spots only. A larger value lets the single-domain null model explain smooth variation over a longer range, so fewer tests reject. |
| `r_cap` | The largest number of spikes in the spiked covariance model of the gene–gene covariance (a whole number, 30 by default; the upper bound r_max of the paper). The number actually used is determined from the data at every test. |
| `ridge`, `nugget` | Small non-negative numbers added to the diagonals of the gene–gene covariance and of the spatial covariance matrices, for numerical stability (both 1e-6 by default). |
| `max_exact_memory_gib` | The largest memory, in GiB (1 GiB = 2^30 bytes), a test may need for the full-matrix computation of the spatial covariance (a positive number, 16 by default; reached at about 19,800 spots in the node being tested). With `spatial_method = “auto”`, a test estimated to need more uses the Vecchia approximation; with `“exact”`, the run stops and names the options. |
| `kmeans_fallback` | `TRUE` (the default) or `FALSE`. For `cluster_method = “banksy”` or `“bayesspace”`: when the method fails on a null replicate, k-means on the first `n_pcs` principal components takes its place for that replicate ([`summary()`](https://rdrr.io/r/base/summary.html) reports how often). With `FALSE`, such a null replicate is invalid and is replaced. A failure on the observed data always stops the run. |
| `candidate_seed` | The random seed used to make the initial candidate domains (k-means, BANKSY or BayesSpace), one number. `NULL` (the default) uses the `seed` of [`sigdots()`](../reference/sigdots.md). Setting it separately keeps the candidate domains fixed while `seed` changes the null replicates. |
| `normal_band` | For `pvalue_method = “normal_adaptive”`: a number larger than 1 (10 by default). A test whose first p-value lies between its threshold divided by `normal_band` and its threshold multiplied by `normal_band` draws more null replicates, up to `normal_n_refine`, before deciding. |

#### Details

Most analyses need none of these changed. The ones you may need:
`min_child_size`, `k_nn` and `n_comp_min`, to follow the settings of a
published analysis; `B_cap`, when [`sigdots()`](../reference/sigdots.md)
warns about it; `max_exact_memory_gib`, to use the full-matrix
computation on a large sample; `candidate_seed`, to reproduce the
candidate domains of an earlier run.

#### Value

A list of class `“sigdots_control”` holding the settings, for the
`control` argument of [`sigdots()`](../reference/sigdots.md). Every
value is checked when the list is made; an invalid one stops with a
message naming the setting.

#### See Also

[`sigdots()`](../reference/sigdots.md).

#### Examples

``` R
sigdots_control()
sigdots_control(min_child_size = 8, B_cap = 20000)
```

## `sigdots_prepare()`: Expression matrix for sigdots() from a counts matrix

#### Description

[`sigdots_prepare()`](../reference/sigdots_prepare.md) makes the
expression matrix `x` that [`sigdots()`](../reference/sigdots.md) takes
from a matrix of raw counts. It is the preparation used in the SigDoTS
paper’s simulations; any other normalization and gene selection
(Seurat’s, scran’s, …) can be used instead.

#### Usage

``` R
sigdots_prepare(counts, n_genes = 2000, scale_factor = 10000)
```

#### Arguments

|  |  |
|----|----|
| `counts` | The raw counts: one row per gene and one column per spot, as most tools return them, with the gene names as row names and the spot identifiers as column names. A matrix or a sparse `Matrix`. |
| `n_genes` | The number of genes to keep (a whole number, 2000 by default). All genes are kept when there are fewer. |
| `scale_factor` | Each spot’s counts are scaled to this total before the log transform (10,000 by default). |

#### Details

Three steps:

1.  Normalization: the counts of each spot are divided by the spot’s
    total count and multiplied by `scale_factor`.

2.  Log transform: log(1 + value), as
    [`Seurat::NormalizeData()`](https://satijalab.org/seurat/reference/NormalizeData.html)
    does by default.

3.  Gene selection: the variance of every gene’s log-normalized values
    across the spots is computed, and the `n_genes` genes with the
    largest variance are kept, in decreasing order of variance.

The values are not scaled to variance 1. A sparse `dgCMatrix` stays
sparse until the selected genes are turned into the dense result. Spots
with a total count of 0 stop the function; remove them first.

#### Value

A numeric matrix with one row per spot and one column per selected gene
(the spot identifiers as row names, the gene names as column names),
ready for [`sigdots()`](../reference/sigdots.md).

#### Examples

``` R
counts <- t(round(expm1(sigdots_example$x) * 50))   # a toy counts matrix, genes x spots
x <- sigdots_prepare(counts, n_genes = 100)
dim(x)
```

## `print() and summary()`: Print and summarize a SigDoTS result

#### Description

`print(fit)` (or typing `fit`) shows the number of retained domains and
the testing tree of a [`sigdots()`](../reference/sigdots.md) result.
`summary(fit)` shows, in addition, the settings of the run and a table
with one row per test; the table is also returned, as
`summary(fit)$tests`, for use in your own code.

#### Usage

``` R
## S3 method for class 'sigdots'
print(x, ...)

## S3 method for class 'sigdots'
summary(object, ...)

## S3 method for class 'summary.sigdots'
print(x, ...)
```

#### Arguments

|  |  |
|----|----|
| `x`, `object` | A result of [`sigdots()`](../reference/sigdots.md) (for [`print.summary.sigdots()`](../reference/summary.sigdots.md), a result of [`summary()`](https://rdrr.io/r/base/summary.html)). |
| `…` | Not used. |

#### Details

The printed summary has four parts: the settings (header lines), the
number of retained domains, the testing tree, and the tests table,
followed, where they apply, by the tests in which null replicates were
invalid and replaced, the tests in which k-means took the place of the
domain-detection method on some null replicates, the nodes whose spots
fall into separate pieces, and a note when the initial candidate domains
were supplied by you.

#### Value

[`print()`](https://rdrr.io/r/base/print.html) returns its argument
invisibly. [`summary()`](https://rdrr.io/r/base/summary.html) returns a
list of class `“summary.sigdots”` with two elements: `fit`, the result,
and `tests`, the table described above (a data frame with the columns
`node`, `spots`, `candidate_domains`, `statistic`, `null_used`,
`p_value`, `level` and `decision`). Printing it shows the summary.

#### The header lines

- `Data`: the number of spots and genes, and, for an object, where the
  expression came from.

- `Start`: how the initial candidate domains were made
  (`cluster_method`, or "labels supplied by the user") and how many
  there are (`K0`).

- `Spatial`: the computation of the spatial covariance (the full-matrix
  computation, the Vecchia approximation with its number of neighbors,
  or the automatic choice between them by the memory a test needs).

- `Alpha`: `alpha`, the overall error level.

- `P-values`: "Monte Carlo", or "normal-adaptive approximation" with its
  numbers of null replicates (see `pvalue_method` in
  [`sigdots()`](../reference/sigdots.md)).

#### The testing tree

Every line that starts with a number in brackets, `⁠[9]⁠` say, is a node
of the tree: the number of spots it holds and the candidate domains
descending from it, then the decision of the test at that node. SigDoTS
tests from the root: the whole sample first, then the two child regions
of every rejected node. `split` means that the test rejected the
single-domain null hypothesis: the two child regions are retained and
each is tested in turn. `⁠no split⁠` means that it did not reject: the
child regions are merged, and the node is a retained domain.
`⁠=> DOMAIN k⁠` marks a node that was not split further: it is the k-th
retained domain, and the lines under it list the candidate domains it
contains with their numbers of spots. A leaf (a single candidate domain)
is never tested; when its parent is split, it is a retained domain by
itself. `⁠[!] NOT TESTED⁠` marks a node for which no null replicate gave a
testable split; it is reported as a retained domain. The tree is drawn
with box-drawing characters, or with `⁠|–⁠` and `` ⁠`–⁠ `` where the console
cannot show them.

#### The tests table

One row per node of the tree that the testing reached, from the root.
The printed table shows the tested nodes; the returned table,
`summary(fit)$tests`, has every reached node, with `NA` numbers for
those not tested. The columns:

- `node` (printed as `test`): the node number used in the tree;

- `spots`: the number of spots in that node;

- `candidate_domains`: the candidate domains descending from that node
  (in the returned table only);

- `statistic` (printed as `CI`): the cluster index of the candidate
  split at that node, between 0 and 1: the within-region sum of squares
  of the two child regions divided by the total sum of squares, over all
  genes. Smaller values indicate greater separation;

- `null_used`: the number of valid null replicates the test used. An
  invalid one (its candidate domains are not all spatially connected, or
  a child region of its root split has fewer than `min_child_size`
  spots) is discarded and replaced by a new one and is not counted here;
  the summary lists the tests where this happened, with the number
  replaced and the reasons;

- `p_value` (printed as `p`): the p-value of the test. The Monte Carlo
  p-value is (1 + the number of null replicates whose cluster index was
  at most the observed one) / (1 + `null_used`), so with few null
  replicates it can take only a few values; the decision is what the
  test establishes. With the normal-adaptive approximation it is the
  normal probability of a cluster index at most the observed one, given
  the mean and standard deviation of the null replicates’ cluster
  indices; it is printed in scientific notation when below 0.0001;

- `level` (printed as `threshold`): the node-specific threshold of this
  test, `alpha * (spots - 1) / (n - 1)` for a sample of n spots, which
  controls the family-wise error rate of the whole tree at `alpha` when
  the p-values are valid;

- `decision`: `split` when `p_value <= level`, `⁠no split⁠` otherwise, or
  why the node was not tested: `⁠not tested: no valid null replicate⁠`
  (none of the null replicates gave a testable split),
  `⁠not tested: too few spots⁠` or `⁠not tested: a child region too small⁠`
  (smaller than `min_node_size` or `min_child_size` of
  [`sigdots_control()`](../reference/sigdots_control.md)),
  `⁠not tested: B_cap too small⁠` (the threshold is so small that more
  than `B_cap` null replicates would be needed), and, rarely,
  `⁠not tested: one candidate domain⁠`,
  `⁠not tested: normal-adaptive approximation impossible⁠` or
  `⁠not tested: too few null replicates⁠` (the normal-adaptive
  approximation could not be computed). A node that is not tested is
  reported as a retained domain.

#### Separate pieces

Candidate domains are merged along the nearest-neighbor links of their
spots (`k_nn` of
[`sigdots_control()`](../reference/sigdots_control.md)). The spots of a
tested node may fall into separate pieces on these links (a layer cut by
a fold of the tissue, or a few spots whose neighbors all belong to other
candidate domains). [`summary()`](https://rdrr.io/r/base/summary.html)
lists such nodes with the sizes of their pieces (for example "242, 49,
14 and 3 single spots"). A null replicate in which a piece gets a
candidate domain of its own cannot be arranged in a tree; it is invalid
and is replaced. If the initial candidate domains of the data themselves
cannot all be joined because the whole sample is in separate pieces,
SigDoTS joins each smaller piece to the rest by a link between their
closest spots before it builds the tree, and says so.

#### See Also

[`domains()`](../reference/domains.md) for the retained domain of every
spot, [`plot.sigdots()`](../reference/plot.sigdots.md) for the maps and
the tree, [`sigdots()`](../reference/sigdots.md) for the components of
the result.

#### Examples

``` R

fit <- sigdots(sigdots_example$x, sigdots_example$coords, K0 = 5, cluster_method = "kmeans",
               verbose = FALSE)
fit
summary(fit)
summary(fit)$tests
```

## `domains()`: The retained domain of every spot

#### Description

`domains(fit)` returns the result of
[`sigdots()`](../reference/sigdots.md) as a table with one row per spot,
in the order of the input data, so that it can be joined to any other
per-spot information (the true layers, cell types, a plot). For a Seurat
or SpatialExperiment object,
[`add_domains()`](../reference/add_domains.md) does this joining for
you.

#### Usage

``` R
domains(fit)
```

#### Arguments

|       |                                                     |
|-------|-----------------------------------------------------|
| `fit` | A result of [`sigdots()`](../reference/sigdots.md). |

#### Details

The retained domains are numbered by their position in the testing tree,
from left to right as `print(fit)` draws it, not by size. The spots of
domain `k` are `domains(fit)$spot[domains(fit)$domain == k]`.

#### Value

A data frame with one row per spot and three columns:

- `spot`: the spot identifier (the row name of the expression matrix, or
  the row number when there are no row names);

- `domain`: the number of the retained domain the spot belongs to, 1, 2,
  … in the order of the testing tree from left to right (as printed by
  `print(fit)`);

- `candidate_domain`: the initial candidate domain the spot was in
  before the tests (its number, or your own label when
  `candidate_labels` was given).

#### See Also

[`summary.sigdots()`](../reference/summary.sigdots.md) for the tests,
[`plot.sigdots()`](../reference/plot.sigdots.md) for a map of the
retained domains.

#### Examples

``` R

fit <- sigdots(sigdots_example$x, sigdots_example$coords, K0 = 5, cluster_method = "kmeans",
               verbose = FALSE)
head(domains(fit))
table(domains(fit)$domain)
table(domain = domains(fit)$domain, true_region = sigdots_example$region)
```

## `add_domains()`: Add the domains to a Seurat or SpatialExperiment object

#### Description

[`add_domains()`](../reference/add_domains.md) writes the result of
[`sigdots()`](../reference/sigdots.md) into the per-spot metadata of the
object the data came from, so that the domains can be used like any
other per-spot label (plotting, subsetting, differential expression).
Two columns are added: `sigdots_domain`, the retained domain of every
spot, and `sigdots_candidate_domain`, the initial candidate domain the
spot was in.

#### Usage

``` R
add_domains(object, fit, prefix = "sigdots")
```

#### Arguments

|  |  |
|----|----|
| `object` | A Seurat object, or a SpatialExperiment, SingleCellExperiment or SummarizedExperiment object. Its cells or spots must be exactly those `fit` was computed on, in the same order (which is the case when `fit` came from `sigdots(object, …)`). |
| `fit` | A result of [`sigdots()`](../reference/sigdots.md). |
| `prefix` | The first part of the two column names (`“sigdots”` by default, giving `sigdots_domain` and `sigdots_candidate_domain`). Use another prefix to keep the results of several runs side by side. |

#### Details

The spots are matched by their identifiers (the column names of the
object and the spot identifiers of `fit`), so the object may hold its
spots in a different order, but it must not hold spots that `fit` does
not have; such spots stop the function with an error naming the first of
them. Existing columns with the same names are replaced.

#### Value

The object with the two columns added: in `object[[]]` (the metadata)
for a Seurat object, in `colData(object)` for the others.

#### See Also

[`domains()`](../reference/domains.md) for the same information as a
plain table.

#### Examples

``` R

if (requireNamespace("SpatialExperiment", quietly = TRUE)) {
  spe <- SpatialExperiment::SpatialExperiment(
    assays = list(logcounts = t(sigdots_example$x)), spatialCoords = sigdots_example$coords)
  fit <- sigdots(spe, K0 = 5, verbose = FALSE)
  spe <- add_domains(spe, fit)
  table(SummarizedExperiment::colData(spe)$sigdots_domain)
}
```

## `plot()`: Plot a SigDoTS result

#### Description

`plot(fit, type = …)` draws one of three plots of a
[`sigdots()`](../reference/sigdots.md) result: a map of the retained
domains, a map of the initial candidate domains, or the testing tree.
Each plot is a ggplot2 object, so titles, colors and themes can be
changed by adding to it as usual, and it can be saved with
[`ggplot2::ggsave()`](https://ggplot2.tidyverse.org/reference/ggsave.html).

#### Usage

``` R
## S3 method for class 'sigdots'
plot(x, type = c("domains", "candidates", "tree"), point_size = NULL, ...)
```

#### Arguments

[TABLE]

#### Details

The maps draw each spot at its coordinates with equal scales on the two
axes, and the y axis pointing upwards. Image coordinates (such as the
pixel rows of a Visium image) count downwards, so a map may appear
upside down compared with the tissue image; add
[`ggplot2::scale_y_reverse()`](https://ggplot2.tidyverse.org/reference/scale_continuous.html)
to turn it. Domains are colored in the order of their numbers with a
fixed palette of eight colors (more domains use
[`grDevices::hcl.colors()`](https://rdrr.io/r/grDevices/palettes.html));
the boundaries are drawn between neighboring spots of different domains.
Each domain’s number is written inside the domain, not on a boundary:
for every spot of the domain, the distance to the nearest spot of
another domain or to the edge of the tissue is measured, and among the
spots where it is at least three quarters of its largest value, the
number goes to the one nearest the domain’s mean position. A domain in
several separate pieces is numbered once. The candidate map numbers its
candidate domains in the same way.

#### Value

A ggplot object; printing it draws the plot.

#### See Also

[`summary.sigdots()`](../reference/summary.sigdots.md) for the tests as
a table, [`domains()`](../reference/domains.md) for the retained domain
of every spot.

#### Examples

``` R

fit <- sigdots(sigdots_example$x, sigdots_example$coords, K0 = 5, cluster_method = "kmeans",
               verbose = FALSE)
plot(fit)
plot(fit, type = "candidates")
plot(fit, type = "tree")
plot(fit) + ggplot2::ggtitle("My title")
```

## `check_depth_input()`: Check the input of sigdots() for sequencing depth

#### Description

SigDoTS tests transformed expression, so a difference in sequencing
depth (library size) that remains after normalization is a difference in
its input, and a split that follows it can be retained as a domain.
[`check_depth_input()`](../reference/check_depth_input.md) correlates
the leading principal components of the expression matrix given to
[`sigdots()`](../reference/sigdots.md) with log library size per spot
(or bin, or cell). A strong correlation shows that depth remains in the
input. Run it before testing; after testing,
[`check_depth_splits()`](../reference/check_depth_splits.md) checks the
splits.

#### Usage

``` R
check_depth_input(
  x,
  counts = NULL,
  lib_size = NULL,
  n_pcs = 10,
  rho_warn = 0.5,
  verbose = TRUE
)
```

#### Arguments

|  |  |
|----|----|
| `x` | The expression matrix given to [`sigdots()`](../reference/sigdots.md): one row per spot, one column per gene (a matrix or a sparse `Matrix`). |
| `counts` | The raw counts of the same spots, one row per gene and one column per spot, as for [`sigdots_prepare()`](../reference/sigdots_prepare.md); used only for each spot’s library size (its total count). Spots are matched by name when `x` has row names and `counts` has column names, and are otherwise taken in the same order. Give `counts` or `lib_size`. |
| `lib_size` | The library size of every spot, instead of `counts`: in the row order of `x`, or named by spot. |
| `n_pcs` | The number of leading principal components to check (10 by default). |
| `rho_warn` | A component is flagged, with a warning, when the absolute value of its Spearman correlation with log library size is at least `rho_warn` (0.5 by default). A guide for reading the table, not a test. |
| `verbose` | Print the table (`TRUE` by default). |

#### Details

A flagged component explains how much of the variance is printed next to
it: depth in a minor component matters less than depth in the leading
one. When depth remains in the input, normalize with a count model that
includes library size, such as analytic Pearson residuals or regularized
negative binomial regression
([`Seurat::SCTransform()`](https://satijalab.org/seurat/reference/SCTransform.html)),
and check the splits with
[`check_depth_splits()`](../reference/check_depth_splits.md) after
testing.

#### Value

A data frame with one row per principal component (invisibly when
printed):

- `pc`: the component, 1 being the leading one;

- `var_explained`: its share of the total variance of `x`;

- `spearman_rho`: the Spearman correlation of its scores with log
  library size (the sign of a component is arbitrary);

- `flagged`: `abs(spearman_rho) >= rho_warn`.

#### See Also

[`check_depth_splits()`](../reference/check_depth_splits.md) for the
check after testing.

#### Examples

``` R
# toy counts (genes x spots, about 2,000 per spot) with a sequencing depth that varies
# from spot to spot between 20% and 100%
set.seed(1)
mu <- t(expm1(sigdots_example$x)) * 0.2
depth <- runif(ncol(mu), 0.2, 1)
counts <- matrix(rpois(length(mu), mu * rep(depth, each = nrow(mu))), nrow(mu),
                 dimnames = dimnames(mu))
x <- sigdots_prepare(counts, n_genes = 200)
check_depth_input(x, counts, n_pcs = 5)
```

## `check_depth_splits()`: Check the tested splits for sequencing depth

#### Description

SigDoTS tests transformed expression, so a difference in sequencing
depth (library size) that remains after normalization is a difference in
its input, and a split that follows it can be retained as a domain.
[`check_depth_splits()`](../reference/check_depth_splits.md) compares
log library size between the two sides of every split
[`sigdots()`](../reference/sigdots.md) tested and reports the splits
that may follow depth, with what is needed to decide whether each is
technical or biological. It only reports: the decisions of
[`sigdots()`](../reference/sigdots.md) are not changed.

#### Usage

``` R
check_depth_splits(
  fit,
  counts = NULL,
  lib_size = NULL,
  cell_type = NULL,
  coords = fit$coords,
  markers = NULL,
  domain_labels = NULL,
  auc_threshold = 0.75,
  triage = c("retained", "flagged"),
  min_cpm = 50,
  n_neighbors = 15,
  side_fraction = 0.7,
  max_neighbor_dist = Inf,
  min_spots = 10,
  seed = 1,
  verbose = TRUE
)

## S3 method for class 'sigdots_depth_check'
print(x, ...)

## S3 method for class 'sigdots_depth_check'
as.data.frame(x, ...)
```

#### Arguments

|  |  |
|----|----|
| `fit` | A result of [`sigdots()`](../reference/sigdots.md). |
| `counts` | The raw counts of the spots of `fit`, one row per gene (gene names as row names) and one column per spot, as for [`sigdots_prepare()`](../reference/sigdots_prepare.md); a matrix or a sparse `Matrix`. Spots are matched by name when the column names contain the spot identifiers of `fit` (`domains(fit)$spot`), and are otherwise taken in the order of the input of [`sigdots()`](../reference/sigdots.md). Gives each spot’s library size and is needed for the expression and thinning checks. |
| `lib_size` | The library size of every spot, in the order of the input of [`sigdots()`](../reference/sigdots.md) or named by spot. When given, it is used for the AUCs and the medians instead of the column sums of `counts`. |
| `cell_type` | Optional cell-type label of every spot (for spots with several cells, the main one), in the order of the input or named by spot. |
| `coords` | The spot coordinates, the ones given to [`sigdots()`](../reference/sigdots.md) by default. |
| `markers` | Optional marker genes for the thinning check: a character vector used for every checked split, or a list of character vectors named by node. |
| `domain_labels` | Optional names of the retained domains, one per spot (for example the names used in a figure), constant within each retained domain. By default the retained domains are D1, D2, …, numbered as by `print(fit)` and [`domains()`](../reference/domains.md). |
| `auc_threshold` | A split is flagged when the AUC of log library size between its two sides is at least this (0.75 by default, the threshold of the SigDoTS paper). |
| `triage` | `“retained”` (the default) checks the flagged splits that were retained (decision "split"); `“flagged”` checks every flagged split. |
| `min_cpm` | A gene enters the pseudobulk correlation when its mean count per million over the two sides is at least this (50 by default). |
| `n_neighbors` | The number of nearest spots of the split used to place a spot outside it (15 by default). |
| `side_fraction` | A spot outside the split is near one side when more than this fraction of those neighbors lie on that side (0.7 by default). |
| `max_neighbor_dist` | Spots outside the split whose nearest spot of the split is farther than this, in the units of `coords`, are not used (`Inf` by default: all are used). |
| `min_spots` | An outside domain enters the per-domain comparison when it has at least this many spots near each side (10 by default). |
| `seed` | The seed of the thinning (the node number is added to it); the random number state of the session is not changed. |
| `verbose` | Print the report (`TRUE` by default). |
| `x` | A result of [`check_depth_splits()`](../reference/check_depth_splits.md). |
| `…` | Not used. |

#### Details

**AUC.** For each tested split, the two sides are compared by the area
under the receiver operating characteristic curve (AUC) of log library
size, given as max(AUC, 1 - AUC): 0.5 means no difference, 1 complete
separation. A split with an AUC of at least `auc_threshold` is flagged.

**Checks of a flagged split.** For each flagged retained split (each
flagged split with `triage = “flagged”`):

- cell types (with `cell_type`): the majority cell type of each side and
  its share, and whether the two sides share it;

- expression (with `counts`): the Pearson correlation of the two sides’
  depth-normalized pseudobulk profiles, log(1 + counts per million) over
  the genes with a mean of at least `min_cpm`; over all spots of each
  side and, when the two sides share their majority cell type, over the
  spots of that type only;

- region (with coordinates): each spot outside the split, of another
  cell type than the two sides’ majority types when `cell_type` is
  given, is placed near the side that holds more than `side_fraction` of
  its `n_neighbors` nearest spots of the split. Spots near the two sides
  are compared within each outside retained domain, because domains
  differ in depth and their mix near the two sides differs:
  `outside_auc` is the probability that, of two spots of the same
  outside domain, the one near the deeper side has the larger library
  (0.5, no regional difference), and `outside_domains_lower` reads
  "k/m": in k of the m outside domains with at least `min_spots` spots
  near each side, the spots near the shallower side have the lower
  median;

- thinning (with `counts` and `markers`): the counts of the deeper side
  are thinned binomially to the library sizes of the shallower side, and
  the markers’ mean log(1 + counts per 10,000) is recompared, over the
  spots of the shared majority cell type when there is one.
  `thin_gap_closed` is the share of the deeper-minus-shallower
  differences that thinning removes, fitted by least squares over the
  markers (1, all of them; 0, none).

**Reading a flagged split.** A split between spots of one cell type with
matching profiles, in a region where spots of other cell types also have
small libraries, follows technical variation. A split whose depth
difference follows tissue composition can be biological, because library
size in spatial data can reflect tissue structure (Bhuva et al., Genome
Biology, 2024). The function gives the evidence; it does not classify.

**Columns of `splits`.**

- `node`, `split`: the node of the testing tree and the split, as
  retained domains on each side ("D1 vs D2+D3") or, for a split inside
  one retained domain, as candidate domains ("candidates 4 vs 5 within
  D2");

- `left_domains`, `right_domains`, `left_candidates`,
  `right_candidates`, `left_spots`, `right_spots`: the two sides;

- `decision`, `p_value`, `level`: the test, as in `summary(fit)`;

- `median_lib_left`, `median_lib_right`: the median library size of each
  side;

- `auc_left_gt_right`: the probability that a spot of the left side has
  the larger library (ties count one half); `auc`:
  max(`auc_left_gt_right`, 1 - `auc_left_gt_right`);

- `shallower`, `fold`: the side with the smaller libraries and the ratio
  of the two medians, deeper over shallower;

- `flagged`, `checked`: the AUC is at least `auc_threshold`; the checks
  below were made;

- `majority_type_left`, `majority_share_left`, `majority_type_right`,
  `majority_share_right`, `same_majority_type`: cell types;

- `pb_cor_all`, `pb_genes_all`, `pb_cor_type`, `pb_genes_type`: the
  pseudobulk correlation and its number of genes, over all spots and
  over the shared majority cell type;

- `outside_n_near_shallow`, `outside_n_near_deep`,
  `outside_median_near_shallow`, `outside_median_near_deep`,
  `outside_auc`, `outside_domains_lower`: region;

- `thin_gap_closed`, `thin_markers`: thinning;

- `note`: the checks in one line.

#### Value

An object of class `sigdots_depth_check` (printed as a short report,
returned invisibly when printed), a list with:

- `splits`: one row per tested split, in the order of `summary(fit)`
  (see Details); also returned by
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html);

- `regional`: for each checked split and outside domain, the spots near
  each side and their median library sizes (`NULL` without coordinates);

- `thinning`: for each checked split and marker gene, the mean
  log-normalized expression of the shallower side, the deeper side and
  the thinned deeper side (`NULL` without markers);

- `settings`: the settings used.

#### See Also

[`check_depth_input()`](../reference/check_depth_input.md) for the check
before testing; [`summary.sigdots()`](../reference/summary.sigdots.md)
for the tests.

#### Examples

``` R

fit <- sigdots(sigdots_example$x, sigdots_example$coords, K0 = 5, cluster_method = "kmeans",
               verbose = FALSE)
# toy counts (genes x spots, about 2,000 per spot) in which the spots of the left band
# have half the depth of the others
set.seed(1)
mu <- t(expm1(sigdots_example$x)) * 0.2
depth <- ifelse(sigdots_example$region == 1, 0.5, 1)
counts <- matrix(rpois(length(mu), mu * rep(depth, each = nrow(mu))), nrow(mu),
                 dimnames = dimnames(mu))
chk <- check_depth_splits(fit, counts, markers = colnames(sigdots_example$x)[1:5])
chk$splits[, c("split", "decision", "auc", "fold", "flagged")]
```

## `sigdots_example`: A small simulated dataset with three spatial domains

#### Description

900 spots on a 30 x 30 grid, 200 genes, three true domains of 300 spots
each (vertical bands). The first 40 genes ("marker" genes) have
different means in the three domains; the other 160 do not. The noise is
spatially correlated between adjacent spots (Matérn-3/2 kernel with a
length scale of sqrt(2) spot spacings, the distance to the fifth-nearest
neighbor on the grid), and the genes are correlated with each other.
Expression values are log-normalized counts simulated from this model,
as in the simulation study of the SigDoTS paper.

#### Usage

``` R
sigdots_example
```

#### Format

A list with three elements:

- x :

  Numeric matrix, 900 spots x 200 genes, log-normalized expression. Row
  names are spot identifiers; column names mark the 40 marker genes.

- coords :

  Numeric matrix, 900 x 2, the spot coordinates (columns `x`, `y`).

- region :

  Integer vector of length 900, the true domain of each spot (1, 2 or
  3). SigDoTS does not use it; it is there to compare with the result.

#### Details

`sigdots(sigdots_example$x, sigdots_example$coords, K0 = 5, cluster_method = “kmeans”)`
runs in about 25 seconds on one core and recovers the three domains;
`vignette(“SigDoTS”)` walks through it.

#### Source

Simulated for the package with the data generator of the SigDoTS paper’s
simulation study: a 30 x 30 grid of spots divided into three vertical
bands of 10 columns; for each gene, a latent log-expression with a
band-specific mean for the 40 marker genes, spatially correlated noise
(all of its variance spatially correlated; Matérn-3/2 with a length
scale of sqrt(2) spot spacings) and correlation between genes; counts
drawn from a Poisson distribution given the latent values and a
spot-specific sequencing depth; then log(1 + 10,000 x count / total
count of the spot). Random seed 20261008.

#### Examples

``` R
str(sigdots_example, max.level = 1)
table(sigdots_example$region)
```
