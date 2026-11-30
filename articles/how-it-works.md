# How SigDoTS works

This page describes, step by step, what
[`sigdots()`](../reference/sigdots.md) computes with its default
settings. The statistical background and the evaluation are in the
SigDoTS paper (in preparation).

## The question

![Two problems: a domain-detection method with K0 \> 1 divides data
simulated under the global null (a single domain throughout) into
candidate domains; a naive test of the candidate domains gives
anti-conservative p-values](figures/workflow_problems.svg)

*Figure 1a-b of the paper. Left: data simulated under the global null (a
single domain throughout), divided into two candidate domains by three
domain-detection methods. Right: testing those two candidate domains as
if they had been prespecified gives p \< 10^-300 for a difference in
mean expression that does not exist (an anti-conservative p-value).*

A domain-detection method divides the spatial units of a tissue section
(spots, cells or bins; “spots” below) into candidate domains. For each
candidate split it considers, SigDoTS tests the single-domain null
hypothesis: **could the two child regions come from one single domain?**
A *domain* here is a set of spots that share one mean expression vector;
the spots may still vary around that mean, with gene–gene covariance and
spatial correlation between nearby spots. The test has to account for
one difficulty: the two child regions were detected from the same data,
and a domain-detection method returns separated candidate domains even
when the data come from a single domain; a test that ignores this
detection step is subject to post-selection bias.

![The three steps of SigDoTS](figures/workflow_steps.svg)

*Figure 1c of the paper: the three steps described below.*

## Step 1: initial candidate domains

The upstream domain-detection method divides the spots into `K0` initial
candidate domains: by default BANKSY (or k-means on the first 30
principal components of `x`, BayesSpace, or labels you supply). `K0` is
chosen larger than the number of domains expected (an oversegmentation),
so that each candidate domain lies inside one domain.

## Step 2: a spatially constrained hierarchy

Two candidate domains are *adjacent* when some of their spots are among
each other’s 6 nearest neighbors (small pieces of a candidate domain
that are cut off from the rest of it, under 5% of its spots, are ignored
here). Starting from the candidate domains, the two adjacent groups
whose merge increases the within-group sum of squares least (Ward
linkage, computed on the group means in the first 30 principal
components) are merged, and this is repeated until one group is left.
The result is a binary tree: its leaves are the initial candidate
domains, its root is the whole analyzed region, and every internal
*node* defines a candidate split of its spots into its two child
regions.

## Step 3: the two-domain test at a node

![The test at one node: the observed candidate split and its cluster
index; the single-domain null model fitted to the node; null replicates,
each divided by the same domain-detection method; the null distribution
of the cluster index and the observed
value](figures/workflow_node_test.svg)

*The test at one node (the inset of Figure 1 of the paper). Top: the
candidate split at the node and its cluster index. Bottom: null
replicates drawn from the single-domain null model fitted to the node,
each divided into K_v candidate domains with the same pipeline, give the
null distribution of the cluster index; the observed value is compared
with it.*

At a node with m spots and K_v initial candidate domains descending from
it:

1.  **The cluster index.** The within-region sum of squares of the two
    child regions of the candidate split divided by the total sum of
    squares, over all genes. It lies between 0 and 1; smaller values
    indicate greater separation.
2.  **The single-domain null model.** A matrix-normal model is fitted to
    the node’s m spots: every spot has the same mean expression vector
    (estimated by the node’s gene means), and the deviations from that
    mean are correlated across space (spatial covariance) and across
    genes (gene–gene covariance).
    - *Across space*, the correlation of two spots at distance d is
      `k(d / ell)`, where k is the Matérn-3/2 kernel and `ell`, the
      length scale, sets the distance over which expression within one
      domain remains spatially correlated. `ell` is **specified in
      advance from the spatial coordinates, not estimated from the
      expression values**: it is the median distance from a spot of the
      node to its fifth-nearest neighbor in the node. The correlation
      therefore spans the adjacent spots only (it is 0.48 between
      adjacent spots of a Visium array) and is nearly gone a few spots
      away. The reason is that, within one tissue section, spatial
      correlation over distances comparable to the size of the regions
      also produces differences in mean expression between them, and
      such a difference cannot be attributed to either source (spatial
      confounding). The range of within-domain spatial correlation
      therefore has to be stated before the test: spatial correlation
      that extends beyond this range is treated as a difference between
      domains.
    - *Across genes*, the gene–gene covariance follows a spiked
      covariance model: a few strong directions (spikes; at most 30)
      plus a common variance in all other directions, estimated from the
      node’s data after the node’s mean and the specified spatial
      correlation are removed.
3.  **Null replicates.** Null replicates are drawn from this fitted
    single-domain null model. Each one goes through the same procedure
    as the data: the same domain-detection method divides it into K_v
    candidate domains, its own tree is built, and the cluster index of
    its root split is computed. These cluster indices form the null
    distribution: how separated a split the pipeline produces when there
    is only one domain.
4.  **The Monte Carlo p-value** is `(1 + c) / (1 + B)`, where B is the
    number of null replicates and c how many of them gave a cluster
    index at most the observed one. With
    `pvalue_method = "normal_adaptive"` (the normal-adaptive
    approximation) it is instead read from a normal distribution with
    the mean and standard deviation of the null cluster indices; each
    test then uses 10 null replicates, or 50 when this first p-value is
    within a factor of 10 of the node-specific threshold.

## Step 4: hierarchical testing from the root downward

The first test is at the root, on all n spots. If it rejects the
single-domain null, the two child regions are retained and both child
nodes are tested in turn; if not, the candidate domains of the node are
merged into one retained domain and nothing below it is tested. A test
on m spots uses the node-specific threshold `alpha * (m - 1) / (n - 1)`
(hierarchical adjustment); when the p-values at the nodes are valid,
these thresholds control the family-wise error rate, the probability of
rejecting at least one true single-domain null anywhere in the tree, at
`alpha` (the scheme of Kimes, Liu, Hayes and Marron, *Biometrics* 2017,
for hierarchical clustering). A single candidate domain (a leaf) is
never tested.

**Number of null replicates.** Each test starts with `B_min = 20` and is
allowed `B_max = 120`, raised for that test to
`ceiling(1 / threshold) - 1` when this is larger, so that the p-value
can reach the threshold. Sampling stops as soon as the decision cannot
change: when even the most favorable remaining outcomes could not make
the test reject, or when the test is already certain to reject. A test
on a small node of a large sample has a small threshold and therefore
needs many null replicates to retain a split; the normal-adaptive
approximation needs 10 or 50 at any threshold, which makes it much
faster for such trees.

## Computation

- **Spatial covariance: full-matrix computation or Vecchia
  approximation.** Drawing null replicates needs a factor of the m x m
  spatial covariance matrix. SigDoTS uses the full-matrix computation
  when a test’s estimated peak memory is at most 16 GiB (up to about
  19,800 spots in the node) and the Vecchia approximation (each spot
  conditioned on 60 neighbors), whose cost grows roughly linearly with
  m, above; `spatial_method` can force either.
- **Random numbers.** Each test, and each of its null replicates, has
  its own seed derived from `seed`, so results do not depend on the
  number of cores.
- **Nodes that are not tested.** A node with fewer than 20 spots (the
  minimum node size), or whose split leaves a child region with fewer
  than 10 spots (the minimum child size), is not tested and is retained
  as one domain.
- **Invalid null replicates.** A null replicate is valid only when the
  domain-detection pipeline gives a testable root split on it. It is
  invalid when its candidate domains are not spatially connected (they
  cannot all be joined along the links between neighboring spots), or
  when a child region of its root split has fewer than 10 spots. An
  invalid replicate is discarded and a replacement is drawn, the next
  one in seed order, up to `max(20, ceiling(B / 4))` additional draws
  for a test that uses up to B valid replicates. If that limit is
  reached, the p-value is computed from the valid replicates;
  [`summary()`](https://rdrr.io/r/base/summary.html) lists the tests
  where this happened.
- **Separate pieces.** Candidate domains are merged along the links of
  the 6-nearest-neighbor graph. If the candidate domains of the data
  cannot all be joined because the tissue is in separate pieces, the
  pieces are joined by their closest spots before the tree is built, and
  SigDoTS says so.
