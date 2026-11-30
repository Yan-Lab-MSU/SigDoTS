# Troubleshooting and FAQ

The warnings [`sigdots()`](../reference/sigdots.md) gives at the end of
a run and its common errors, what they mean, and what to do; followed by
the questions users ask most. Messages are quoted as the package prints
them.

## Errors before anything is computed

SigDoTS checks all inputs first, so these errors appear within a second.

**“`x` has 2000 rows but `coords` has 3639. `x` has 3639 columns, so it
is probably one row per gene; use t(x) to give one row per spot.”**
Expression matrices from most tools have genes in rows. SigDoTS wants
spots in rows:

``` r

fit <- sigdots(t(x), coords, K0 = 10)
```

**“`x` has 3500 rows (spots) but `coords` has 3639.”** The two matrices
describe different sets of spots. Usually some spots were filtered from
one and not the other; subset both to the same spots, in the same order:

``` r

common <- intersect(rownames(x), rownames(coords))
fit <- sigdots(x[common, ], coords[common, ], K0 = 10)
```

**“`coords` must have exactly two columns (it has 3).”** Keep the two
columns that hold the positions, for example `coords[, c("x", "y")]` or
`coords[, c("pxl_col_in_fullres", "pxl_row_in_fullres")]`.

**“At least half of the spots share their coordinates with another spot
…”** The coordinates are not the spots’ positions (for example all
zeros, or a column of indices). Check which columns you passed.

**“Give K0, the number of initial candidate domains (or
`candidate_labels`).”** `K0` has no default, because it depends on your
tissue. Choose more initial candidate domains than domains you expect;
see “How do I choose K0?” below.

**“K0 = 5, but `candidate_labels` has 8 distinct labels.”** When you
give labels, `K0` is their number of distinct values; leave `K0` out.

**“cluster_method =”banksy” needs the Bioconductor package(s) Banksy,
SingleCellExperiment, SummarizedExperiment. Install with: …“** BANKSY
(the default domain-detection method for the candidate domains) and
BayesSpace are not installed with SigDoTS. Run the printed
`BiocManager::install()` command once, then rerun; or use
`cluster_method = "kmeans"`, which needs no other package.

**“spatial_method =”exact” would need about 42.90 GiB of memory at a
test on 32000 spots, more than max_exact_memory_gib = 16. Use
spatial_method = “auto” or “vecchia”, or … raise it …“** The full
spatial covariance matrix has one row and one column per spot of the
node being tested. Use the default `spatial_method = "auto"`, which
switches to the Vecchia approximation for the tests that would need more
memory than the limit, or, on a machine with enough memory,
`control = sigdots_control(max_exact_memory_gib = 64)`.

## Warnings at the end of a run

The run completed; the warning tells you about nodes of the result that
need attention. `summary(fit)` shows the nodes concerned with their node
numbers.

**“No null replicate gave a testable split at 1 node(s) of the tree, so
these nodes were not tested and are reported as retained domains: node 9
(120 spots, candidate domains 2,5; 150 null replicates drawn: a child
region of its root split below min_child_size (150)). See summary() and
vignette(”faq”).”** A candidate split of the data is tested only when
both of its child regions have at least `min_child_size` spots, and the
candidate domains must be spatially connected (all joined along the
links between neighboring spots). SigDoTS asks the same of every null
replicate: one that does not meet this is invalid, is discarded, and is
replaced by the next one, up to `max(20, ceiling(B / 4))` additional
draws for a test that uses up to B valid replicates. Here none of the
null replicates was valid, so there is no null distribution to compare
the observed split with; the node is reported as a domain without a
test.

It has been seen where the spots of a node lie in many small separate
pieces and the null replicates are divided with a method that uses each
spot’s neighborhood (BANKSY): the spots of a small isolated piece share
most of their neighbors and tend to be grouped together even in null
replicates, which have a single domain, so the root split cuts off that
piece.

What to do: look at where the spots of that node lie
(`plot(fit, type = "candidates")`). Fewer candidate domains (a smaller
`K0`) usually give nodes whose spots lie together. Do not read such a
node as a test that failed to reject the single-domain null: it was not
tested.

**“The limit on additional draws was reached at 1 test(s), so the
p-value comes from fewer valid null replicates than planned: node 8 (95
valid of 120 planned; 55 invalid). See summary() and vignette(”faq”).”**
The same situation, less severe: many null replicates were invalid, the
limit on additional draws was reached, and the p-value was computed from
the valid replicates. The split is retained only if that p-value is at
most the node-specific threshold. `summary(fit)` lists the reasons.

**“cluster_method =”banksy” failed on some null replicates, and k-means
took its place there: node 12 (3 of 120). …“** The domain-detection
method stopped with an error on a few null replicates, and k-means on
the principal components was used for those instead. With only a few
such replicates the test is not affected much; to treat them as invalid
instead, set `control = sigdots_control(kmeans_fallback = FALSE)`. A
failure on the observed data always stops the run.

**summary() says “Spots in separate pieces on the 6-nearest-neighbor
graph”, for example “\[11\] 308 spots: pieces of 242, 49, 14 and 3
single spots”** The spots of a node of the tree fall into separate
pieces on the 6-nearest-neighbor graph (a layer cut by a fold; a few
spots whose neighbors all belong to other candidate domains). The test
is still made. A null replicate in which a piece gets a candidate domain
of its own cannot be arranged in a tree and is invalid (see above), so
such nodes tend to have more invalid null replicates. If a detached
piece is a different piece of tissue rather than a fragment of the same
layer, analyze it separately (subset its spots).

**“The initial candidate domains could not all be joined along the
6-nearest-neighbor links, because the spots form 2 separate pieces; the
pieces were joined by their closest spots to build the tree.”** The
whole sample is in separate pieces and no candidate domain lies in more
than one of them, so the tree could not be built on the links between
neighboring spots alone. SigDoTS added a link between the closest spots
of the pieces. If the pieces are different pieces of tissue, analyze
them separately.

**“At 1 node(s) of the tree the test would need more than B_cap = 5000
null replicates: node(s) 23. These nodes were not tested and are
reported as retained domains. To test them, raise B_cap in
sigdots_control().”** A test on m of the n spots uses the node-specific
threshold `alpha * (m - 1) / (n - 1)`; for a small node of a very large
sample this is tiny, and reaching it needs more than `B_cap` null
replicates. Raise `B_cap` (`sigdots_control(B_cap = 20000)`), at the
cost of time, or accept that node as a domain.

## Questions

### How do I choose K0?

`K0` is the number of initial candidate domains. SigDoTS merges
candidate domains into retained domains; it never splits a candidate
domain. So each candidate domain must lie inside one true domain, and
`K0` must be larger than the number of domains you expect. Twice the
expected number is a reasonable start. If `K0` is much too large, the
lower nodes of the tree become too small to test or need more than
`B_cap` null replicates (see the warnings above); if it is too small,
two true domains may share a candidate domain and can never be
separated. Running SigDoTS with two or three values of `K0` and
comparing `plot(fit)` is a good check of how much the retained domains
depend on `K0`.

### I have a Seurat object / a SpatialExperiment / a Scanpy file. What do I pass?

Pass the object itself: `sigdots(obj, K0 = 10)` for a Seurat object
(normalized with `NormalizeData()`, variable genes set with
`FindVariableFeatures()`), `sigdots(spe, K0 = 10, genes = hvg)` for a
SpatialExperiment with a `logcounts` assay. A Scanpy `.h5ad` file can be
read into a SingleCellExperiment with `zellkonverter::readH5AD()`; then
give the positions:
`sigdots(sce, coords = reducedDim(sce, "spatial"), K0 = 10)`.
`add_domains(obj, fit)` writes the domains back into the object. Details
and runnable examples:
[`vignette("own-data")`](../articles/own-data.md).

### Can I use labels from Seurat, BANKSY or another tool?

Yes: `sigdots(x, coords, candidate_labels = labels)`, or, for an object,
the name of the metadata column,
`sigdots(obj, candidate_labels = "seurat_clusters")`. The tree is built
from your labels. The null replicates, however, are divided with
`cluster_method` (BANKSY by default), because SigDoTS must rerun the
same domain-detection method on every null replicate. The test is
therefore calibrated for labels made the way `cluster_method` makes
them; when your labels come from a very different method, read the
p-values with this in mind. If your tool is BANKSY or BayesSpace, prefer
`cluster_method = "banksy"` or `"bayesspace"`, which applies the same
method to the data and to the null replicates.

### Why are the p-values so coarse (0.05, 0.033, 0.0909, 1)?

Each test uses only as many null replicates as needed to decide: at
least 20 and at most 120 by default, more where the threshold requires
it (`ceiling(1 / threshold) - 1`), and it stops as soon as the decision
cannot change. With B null replicates the Monte Carlo p-value is a
multiple of 1/(B + 1), so the smallest p-value of a test with 120 of
them is 1/121 = 0.0083. The decision (reject or not) is what the test
establishes; the p-value is reported for completeness. If you want finer
p-values, raise `B_min` and `B_max`; the run time grows in proportion,
and the family-wise error control does not depend on them.

### Can the tests of a large tree run faster?

The lower tests of a large tree have small thresholds, and a Monte Carlo
test needs about 1 / threshold null replicates to retain a split (about
200 for a node with a tenth of the spots).
`pvalue_method = "normal_adaptive"` (the normal-adaptive approximation)
computes the p-value from a normal distribution fitted to the null
cluster indices instead, with 10 null replicates per test, or 50 when
the result is near the threshold (`normal_n_initial`,
`normal_n_refine`). It relies on the null cluster indices being roughly
normal; the Monte Carlo p-value, the default, makes no such assumption.

### How many genes should I give, and how should they be normalized?

Use normalized, log-transformed expression (for example log(1 + counts
per 10,000)) and highly variable genes, typically 1,000 to 3,000. All
genes you give enter the cluster index with equal weight per unit of
variance; genes with larger variance count more. If you want every gene
to count equally, scale the columns of `x` to unit variance first. Do
not give raw counts.

### My tissue may be one domain. What does SigDoTS report then?

If the test at the root, on all spots, fails to reject the single-domain
null, SigDoTS retains one domain, and the tree shows `no split` at the
root with your `K0` candidate domains under it.

### Will I get the same result again?

Yes, with the same data, arguments and `seed` (default 1), on any number
of cores. SigDoTS also puts the random-number state of your session back
when it returns. Changing `K0`, the normalization or the gene set
changes the candidate domains and therefore the tree.

### How many cores should I use?

`n_cores` runs the null replicates of one test in parallel. Every core
holds its own copy of the data, so choose the number by the memory
available; on a node of 25,343 cells, 4 cores were 2.9 times as fast as
one, 8 cores 4.4 times and 16 cores 6.1 times. On Windows SigDoTS runs
on one core and says so.

### How long will it take, and how much memory?

See “Run time and memory” in [`?sigdots`](../reference/sigdots.md) (or
[`vignette("own-data")`](../articles/own-data.md)). Almost all of the
time goes into the null replicates, on each of which the
domain-detection method is rerun as on the data. For orientation, with
BANKSY candidate domains on one core, one null replicate took 1.3
seconds for a node of 1,189 spots, 30 seconds for 13,690 and 45 seconds
for 25,343 (Vecchia approximation); a test uses up to 120 of them, or
more where its threshold requires it. With the full-matrix computation,
memory grows with the square of the number of spots in the node being
tested; above about 19,800 spots SigDoTS switches to the Vecchia
approximation by itself.

### What does `=> DOMAIN 2` mean in the printed tree?

That node of the tree was not split further and is the second retained
domain. Domains are numbered from left to right in the tree;
`domains(fit)` gives the number of each spot.

### How does SigDoTS treat spatial correlation inside a domain?

The single-domain null model lets neighboring spots be correlated: its
spatial covariance is a Matérn-3/2 kernel whose length scale is the
median distance from a spot to its fifth-nearest neighbor, so that the
correlation spans the adjacent spots only (0.48 between adjacent spots
of a Visium array). This range is specified before the test from the
spatial coordinates, not estimated from the expression values: within
one section, spatial correlation over distances comparable to the size
of the regions cannot be distinguished from a difference in mean
expression between domains (spatial confounding), so spatial correlation
that extends beyond the specified range, such as a smooth expression
gradient, is treated as a difference between domains. `ell_neighbor` in
[`sigdots_control()`](../reference/sigdots_control.md) changes which
nearest neighbor sets the length scale; the SigDoTS paper uses the fifth
by default.

### On Linux, `library(SigDoTS)` fails with “libglpk.so.40: cannot open shared object file”

The igraph package, which SigDoTS uses to build the tree, needs the GLPK
library of the operating system, and minimal Linux installations (for
example small Docker images) do not have it. Install the system
libraries igraph uses, then reinstall igraph:

``` bash
sudo apt-get install libglpk-dev libgmp-dev libxml2-dev     # Ubuntu, Debian
sudo dnf install glpk-devel gmp-devel libxml2-devel          # Fedora
```

``` r

install.packages("igraph")
```

On Windows and macOS the igraph binaries from CRAN contain the library
and nothing extra is needed.

### Where do I report a problem?

Once the repository is public, open an issue on GitHub with the output
of [`sessionInfo()`](https://rdrr.io/r/utils/sessionInfo.html), the
exact call, and the full message. Until then, write to the maintainer.
