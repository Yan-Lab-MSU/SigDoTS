# Using SigDoTS on your own data

This page covers what to prepare and which options to consider when you
run SigDoTS on a real dataset. Section 1 runs on small objects built
from the example data; the rest is shown without running, because it
needs your data. A complete run on a public Visium section (human
dorsolateral prefrontal cortex, 151673) is the [real data
application](dlpfc.md). On this page, “spot” stands for any spatial
unit: a Visium spot, a cell or a bin.

## 1. Input data: what `sigdots()` accepts

[`sigdots()`](../reference/sigdots.md) takes the data in whichever of
these forms you have:

| You have | Call | Where the pieces come from |
|----|----|----|
| a **Seurat** object (Visium, Xenium, Slide-seq, … loaded with [`Load10X_Spatial()`](https://satijalab.org/seurat/reference/Load10X_Spatial.html) or similar) | `sigdots(obj, K0 = 10)` | the normalized `"data"` layer of the default assay; the variable genes from [`FindVariableFeatures()`](https://satijalab.org/seurat/reference/FindVariableFeatures.html); the positions from the object’s image or FOV |
| a **SpatialExperiment** object (Bioconductor: [`read10xVisium()`](https://rdrr.io/pkg/SpatialExperiment/man/read10xVisium.html), spatialLIBD, STexampleData, …) | `sigdots(spe, K0 = 10, genes = hvg)` | the `"logcounts"` assay; the genes you name (all genes if there are at most 5,000); `spatialCoords(spe)` |
| a **SingleCellExperiment** without positions, or an AnnData file read with `zellkonverter::readH5AD()` | `sigdots(sce, coords = xy, K0 = 10)` | the `"logcounts"` assay; `coords` given by you |
| a **counts matrix** (genes x spots) and a coordinate table | `sigdots(sigdots_prepare(counts), xy, K0 = 10)` | [`sigdots_prepare()`](../reference/sigdots_prepare.md) log-normalizes and keeps the 2,000 most variable genes |
| an **expression matrix** you normalized yourself | `sigdots(x, xy, K0 = 10)` | `x`: one row per spot, one column per gene; `xy`: one row per spot, two columns, same order |

Whatever the form, two things end up inside: an expression matrix with
one row per spot and one column per gene, normalized and
log-transformed, and the spots’ positions (any unit; SigDoTS measures
distances in units of the typical distance between neighboring spots).
`candidate_labels` can be the name of a metadata column of the object
(for example a BANKSY or Seurat clustering) instead of a vector.

The examples below build small objects from the package’s example data,
so that they run here; with real data the objects come from the loading
functions named in the table.

All three examples start from the same toy counts matrix, made from the
example data:

``` r

library(SigDoTS)
counts <- Matrix::Matrix(t(round(expm1(sigdots_example$x) * 50)), sparse = TRUE)   # genes x spots
dim(counts)
#> [1] 200 900
```

### A Seurat object

``` r

library(Seurat)
# A toy Seurat object: the counts and the spot positions as a FOV. With real data:
# obj <- Load10X_Spatial("path/to/spaceranger/outs")
obj <- CreateSeuratObject(counts = counts, assay = "Spatial")
obj[["slice1"]] <- CreateFOV(CreateCentroids(data.frame(sigdots_example$coords, cell = colnames(counts))),
                             type = "centroids", assay = "Spatial")

obj <- NormalizeData(obj, verbose = FALSE)                       # the "data" layer SigDoTS uses
obj <- FindVariableFeatures(obj, nfeatures = 150, verbose = FALSE)   # the genes SigDoTS uses

fit <- sigdots(obj, K0 = 5, cluster_method = "kmeans", verbose = FALSE)
fit
#> SigDoTS: 900 spots, 150 genes
#> Retained domains: 3   (spots per domain: 300, 300, 300)
#> 
#> Testing tree ([node] spots, candidate domains: decision):
#> [9] 900 spots, candidate domains 1,2,3,4,5: split
#> ├── [5] 300 spots, candidate domain 5   => DOMAIN 1
#> └── [8] 600 spots, candidate domains 1,2,3,4: split
#>     ├── [6] 300 spots, candidate domains 1,2: no split   => DOMAIN 2
#>     │   ├── candidate domain 1  120 spots
#>     │   └── candidate domain 2  180 spots
#>     └── [7] 300 spots, candidate domains 3,4: no split   => DOMAIN 3
#>         ├── candidate domain 3  140 spots
#>         └── candidate domain 4  160 spots
#> 
#> Use summary() for the tests.
obj <- add_domains(obj, fit)       # adds obj$sigdots_domain and obj$sigdots_candidate_domain
table(obj$sigdots_domain, sigdots_example$region)
#>    
#>       1   2   3
#>   1   0   0 300
#>   2   0 300   0
#>   3 300   0   0
```

With a Seurat object you can also name the assay (`assay = "SCT"`),
choose the genes (`genes = VariableFeatures(obj)[1:1000]`), give the
positions yourself (`coords = ...`), or start from a clustering stored
in the metadata (`candidate_labels = "seurat_clusters"`). Seurat objects
created with Seurat 4 (images of class `VisiumV1`) work the same way;
their coordinates are `imagecol` and `imagerow`, so `plot(fit)` may
appear flipped vertically relative to the tissue image (add
[`ggplot2::scale_y_reverse()`](https://ggplot2.tidyverse.org/reference/scale_continuous.html)).

### A SpatialExperiment object

``` r

library(SpatialExperiment)
library(scuttle)
library(scran)
# A toy SpatialExperiment: with real data, spe <- read10xVisium("path/to/spaceranger/outs")
spe <- SpatialExperiment(assays = list(counts = counts), spatialCoords = sigdots_example$coords)

spe <- logNormCounts(spe)                                        # the "logcounts" assay SigDoTS uses
hvg <- getTopHVGs(modelGeneVar(spe), n = 150)                    # the genes SigDoTS uses

fit <- sigdots(spe, K0 = 5, genes = hvg, cluster_method = "kmeans", verbose = FALSE)
fit
#> SigDoTS: 900 spots, 95 genes
#> Retained domains: 3   (spots per domain: 300, 305, 295)
#> 
#> Testing tree ([node] spots, candidate domains: decision):
#> [9] 900 spots, candidate domains 1,2,3,4,5: split
#> ├── [5] 300 spots, candidate domain 5   => DOMAIN 1
#> └── [8] 600 spots, candidate domains 1,2,3,4: split
#>     ├── [6] 305 spots, candidate domains 1,2: no split   => DOMAIN 2
#>     │   ├── candidate domain 1  149 spots
#>     │   └── candidate domain 2  156 spots
#>     └── [7] 295 spots, candidate domains 3,4: no split   => DOMAIN 3
#>         ├── candidate domain 3  145 spots
#>         └── candidate domain 4  150 spots
#> 
#> Use summary() for the tests.
spe <- add_domains(spe, fit)       # adds colData(spe)$sigdots_domain and $sigdots_candidate_domain
table(colData(spe)$sigdots_domain, sigdots_example$region)
#>    
#>       1   2   3
#>   1   0   0 300
#>   2   5 300   0
#>   3 295   0   0
```

Package start-up messages are not shown on this page. With Bioconductor
3.23 (scuttle 1.22, scran 1.40),
[`logNormCounts()`](https://rdrr.io/pkg/scuttle/man/logNormCounts.html),
[`modelGeneVar()`](https://rdrr.io/pkg/scran/man/modelGeneVar.html) and
[`getTopHVGs()`](https://rdrr.io/pkg/scran/man/getTopHVGs.html) print
warnings that they, or functions they use, are deprecated in favor of
the newer package scrapper; they still work, and any other normalization
and gene selection works as well.

For Visium data `spatialCoords(spe)` holds pixel positions
(`pxl_col_in_fullres`, `pxl_row_in_fullres`); any unit works. A
`SingleCellExperiment` without positions, for example from
`zellkonverter::readH5AD()` on a Scanpy file, needs `coords =`; Scanpy
keeps the positions in `obsm["spatial"]`, which becomes
`reducedDim(sce, "spatial")`.

### A counts matrix

``` r

# counts: genes x spots, raw; xy: spots x 2, rows in the same order as the columns of counts
x <- sigdots_prepare(counts, n_genes = 150)   # log(1 + counts per 10,000), 150 most variable genes
dim(x)
#> [1] 900 150
fit <- sigdots(x, sigdots_example$coords, K0 = 5, cluster_method = "kmeans", verbose = FALSE)
fit
#> SigDoTS: 900 spots, 150 genes
#> Retained domains: 3   (spots per domain: 300, 300, 300)
#> 
#> Testing tree ([node] spots, candidate domains: decision):
#> [9] 900 spots, candidate domains 1,2,3,4,5: split
#> ├── [5] 300 spots, candidate domain 5   => DOMAIN 1
#> └── [8] 600 spots, candidate domains 1,2,3,4: split
#>     ├── [6] 300 spots, candidate domains 1,2: no split   => DOMAIN 2
#>     │   ├── candidate domain 1  146 spots
#>     │   └── candidate domain 2  154 spots
#>     └── [7] 300 spots, candidate domains 3,4: no split   => DOMAIN 3
#>         ├── candidate domain 3  132 spots
#>         └── candidate domain 4  168 spots
#> 
#> Use summary() for the tests.
```

### Notes on the genes

Any normalization and gene selection can be used; the examples take
highly variable genes, as the paper’s DLPFC, ovarian Visium HD and COAD
Xenium analyses did (its liver and ovarian Visium analyses used
spatially smooth principal components instead). The genes enter two
places: the principal components used for the candidate domains and the
tree, and the cluster index, which uses **all** the genes given. Genes
with larger variance weigh more in both; scale the columns first if you
want every gene to count equally. Give at least a few hundred genes; the
null replicates need a gene–gene covariance to be estimated.

If an expression matrix has one row per gene, SigDoTS stops and tells
you to use `t(x)`.

## 2. The initial candidate domains

SigDoTS starts from an oversegmentation and tests which of its candidate
domains to retain and which to merge. It assumes that **each candidate
domain lies inside one true domain**; it can merge candidate domains,
but it cannot split one.

**With the built-in domain detection** give `K0`, the number of initial
candidate domains, larger than the number of domains you expect (twice
as many is a reasonable start):

``` r

fit <- sigdots(x, coords, K0 = 10)                                   # BANKSY (default; needs Banksy)
fit <- sigdots(x, coords, K0 = 10, cluster_method = "kmeans")        # k-means, no other package
fit <- sigdots(x, coords, K0 = 10, cluster_method = "bayesspace")    # needs BayesSpace
```

BANKSY and BayesSpace are Bioconductor packages and are not installed
with SigDoTS; if they are missing, SigDoTS stops and prints the
installation command. Arguments for them go in `cluster_args`.

**With your own labels** (for example from Seurat, Scanpy or a BANKSY
run you have already tuned):

``` r

fit <- sigdots(x, coords, candidate_labels = my_labels, cluster_method = "kmeans")
```

The tree is built from your labels. The null replicates, however, are
still divided with `cluster_method`, because SigDoTS must rerun a
domain-detection method on them. The test is therefore calibrated for
labels made the way `cluster_method` makes them; when your labels come
from a very different method, keep this in mind when you read the
p-values.

**Minimum node and child sizes.** A node with fewer than 20 spots, or
whose split would leave fewer than 10 spots in a child region, is not
tested and is retained as a domain. With many small candidate domains,
the lower nodes of the tree are small and have small thresholds, so
their tests need many null replicates. A smaller `K0` avoids this.

**A region of interest.** SigDoTS can be run on any subset of spots, for
example one anatomical layer, to ask whether that layer has
substructure. Subset `x` and `coords` to the spots of the region and run
as usual.

## 3. Full-matrix computation or Vecchia approximation

Drawing null replicates needs a factor of the spots’ spatial covariance
matrix, an n x n matrix for a node of the tree with n spots.

- `spatial_method = "auto"` (default): the full-matrix computation when
  a test’s estimated peak memory is at most
  `sigdots_control(max_exact_memory_gib = 16)`, which holds up to about
  19,800 spots in the node being tested, and the Vecchia approximation
  above. Raise the limit if your machine has more memory.
- `spatial_method = "exact"`: always the full-matrix computation. Memory
  grows with n^2 and time faster still; SigDoTS stops at a test whose
  estimated memory exceeds the limit.
- `spatial_method = "vecchia"`: always the Vecchia approximation with
  `vecchia_neighbors = 60` neighbors. Memory and time grow roughly
  linearly with n.

## 4. Large datasets: run time, cores and memory

Almost all of the time goes into the null replicates, on each of which
the domain-detection method is rerun as on the data. A test uses up to
`B_max = 120` of them, or more where its threshold requires it, and
stops early when its decision cannot change.

Measured with BANKSY candidate domains (`K0 = 15`) on one core, by the
number of spots or cells in the node being tested:

| Spots or cells in the node | Time per null replicate | Peak memory of one process |
|---:|---:|---:|
| 1,189 | 1.3 s | at most 2.6 GiB |
| 3,784 | 5.5 s | at most 3.3 GiB |
| 13,690 | 30 s | at most 14.6 GiB |
| 25,343 (Vecchia approximation) | 45 s | at most 10.3 GiB |
| 365,416 (a whole Xenium section, Vecchia approximation) | 10.1 min | 92 GiB |

Up to 25,343 spots, the memory figures are upper bounds: the process
that measured them also ran the paper’s earlier code on the same node.

- `n_cores` runs the null replicates of a test in parallel (Linux and
  macOS; on Windows SigDoTS uses one core). The result is the same for
  any number of cores.
- Every core holds its own copy of the data, so choose `n_cores` by the
  memory available. A whole Xenium section needs about 92 GiB per core:
  the paper’s analysis of one, with 8 cores, used 673 GiB in all and
  took 33 hours.
- More cores help less than in proportion. On the 25,343-cell node, 4
  cores were 2.9 times as fast as one, 8 cores 4.4 times, 16 cores 6.1
  times and 32 cores 6.3 times: 4 to 8 cores give most of the gain.
- `pvalue_method = "normal_adaptive"` (the normal-adaptive
  approximation) uses 10 null replicates per test, or 50 when the result
  is near the threshold, whatever the threshold. Use it when a large
  tree has many lower tests: their small thresholds would otherwise need
  hundreds of null replicates each (about 200 for a node with a tenth of
  the spots). It assumes that the null cluster indices are roughly
  normal; the Monte Carlo p-value, the default and the one used for the
  paper’s analyses of real data, does not.

## 5. Options you will rarely change

[`sigdots_control()`](../reference/sigdots_control.md) holds the
remaining settings. The most likely to matter:

- `min_node_size = 20`, `min_child_size = 10`: the minimum node size and
  minimum child size; nodes or child regions smaller than this are not
  tested.
- `ell_neighbor = 5`: which nearest neighbor sets the length scale of
  the spatial covariance in the single-domain null model (the fifth: the
  correlation spans the adjacent spots only).
- `r_cap = 30`: the largest number of spikes kept in the gene–gene
  covariance.
- `kmeans_fallback = TRUE`: when BANKSY or BayesSpace fails on a null
  replicate, k-means takes its place there.
- `B_cap = 5000`: the largest number of null replicates for one test. A
  test on very few of very many spots has a tiny threshold and may need
  more; SigDoTS then warns.

Other arguments of [`sigdots()`](../reference/sigdots.md): `alpha`
(0.05), `B_min`, `B_max` (20 and 120), `n_pcs` (30), `seed` (1), and
`pvalue_method` (`"monte_carlo"`, or `"normal_adaptive"` for the
normal-adaptive approximation of the p-value, which needs fewer null
replicates; see [`?sigdots`](../reference/sigdots.md)).

## 6. Reading the result

`print(fit)`, `summary(fit)`, `domains(fit)` and `plot(fit, type = ...)`
are explained in [`vignette("SigDoTS")`](../articles/SigDoTS.md).
`add_domains(object, fit)` writes the domain of every spot into a Seurat
or SpatialExperiment object; `domains(fit)` returns one row per spot in
the order of the data for anything else.

For a figure of the domains on the tissue with your own styling, take
`domains(fit)$domain` and the coordinates and draw them with ggplot2, or
add layers to `plot(fit)`, which is a ggplot object.
