
<!-- README.md is generated from README.Rmd. Edit README.Rmd, then knit it. -->

<img src="man/figures/readme_header.png" width="100%" alt="SigDoTS: statistical significance testing for domain detection in spatial transcriptomics" />

<!-- badges: start -->
<!-- When the repository is public: the R-CMD-check badge from .github/workflows/R-CMD-check.yaml. -->
<!-- badges: end -->

Domain-detection methods divide a tissue into as many domains as they
are asked for. SigDoTS tests which of these domains the data support:

- It starts from more candidate domains than you expect.
- It arranges them in a tree and tests each split against a
  single-domain model.
- It keeps a split only if it is significant, with error control over
  the whole tree.

<img src="man/figures/workflow_steps.svg" alt="The three steps of SigDoTS: initial candidate domains, a spatially constrained hierarchy, and tests from the root downward" width="100%" />

*The three steps of SigDoTS (Figure 1c of the paper).*

## Key features

- **Tests, not thresholds.** Every retained split has passed a test
  against a single-domain null model that includes spatial correlation
  between adjacent spots and gene-gene covariance; the family-wise error
  rate over all tests is controlled at `alpha` (0.05 by default).
- **Accounts for selection.** The same clustering procedure that
  produced the candidate domains is applied to every simulated dataset,
  so the “separation that clustering always finds” is part of the
  reference distribution.
- **Works with your objects.** Takes a Seurat object, a
  SpatialExperiment object, or plain matrices; writes the domains back
  with `add_domains()`.
- **Works with your pipeline.** Start from BANKSY (the default), k-means
  or BayesSpace, or from any labels you already have
  (`candidate_labels`).
- **Readable results.** `print()` draws the tested tree in the console;
  `summary()` lists every test with its statistic, p-value and level;
  `plot()` draws the domains, the candidate domains and the tree.
- **Reproducible and parallel.** Same data, arguments and seed give the
  same result on any number of cores.
- **Scales.** The full spatial covariance matrix is used while it fits
  in memory (up to about 19,800 spots in a tested part), and a Vecchia
  approximation, whose memory is roughly linear in the number of spots,
  above; a whole Xenium section of 365,416 cells has been analysed.

## Installation

SigDoTS needs R 4.3.0 or later. It depends on the CRAN packages GpGp,
igraph, irlba, Matrix, RANN and ggplot2, which are installed
automatically when SigDoTS is installed from GitHub.

``` r
# install.packages("remotes")
remotes::install_github("Yan-Lab-MSU/SigDoTS")
```

Or from a downloaded package file (the dependencies are then not
installed automatically):

``` r
install.packages(c("GpGp", "igraph", "irlba", "RANN", "ggplot2"))
install.packages("path/to/SigDoTS_0.3.0.tar.gz", repos = NULL, type = "source")
```

On a new computer, installing the dependencies takes a few minutes;
SigDoTS itself installs in seconds and contains no compiled code. GpGp
does, but on Windows and macOS CRAN provides a ready-made binary of it,
so no compiler is needed.

On Linux, igraph needs the GLPK library of the operating system. If
`library(SigDoTS)` stops with “libglpk.so.40: cannot open shared object
file”, install the system libraries igraph uses and then igraph again,
for example on Ubuntu or Debian:

``` bash
sudo apt-get install libglpk-dev libgmp-dev libxml2-dev
```

(on Fedora: `sudo dnf install glpk-devel gmp-devel libxml2-devel`).

Tested on Windows, macOS and Linux: `R CMD check --as-cran` passes on
Windows (R 4.6.2), macOS (R 4.6.2, Apple silicon) and Ubuntu (R 4.5.3, R
4.6.2 and the development version of R) on GitHub Actions, and in clean
Ubuntu 24.04 containers with R 4.6.1; the package also runs with R
4.3.2, R 4.4.2 and R 4.5.1 on Linux.

To make the candidate domains with BANKSY (the default) or BayesSpace,
also install:

``` r
install.packages("BiocManager")
BiocManager::install(c("Banksy", "SingleCellExperiment", "SummarizedExperiment"))   # or "BayesSpace"
```

## Quick start

The package includes a small simulated dataset: 900 spots on a 30 x 30
grid, 200 genes, three true domains of 300 spots each.

``` r
library(SigDoTS)
dim(sigdots_example$x)          # spots x genes
#> [1] 900 200
fit <- sigdots(sigdots_example$x, sigdots_example$coords, K0 = 5, cluster_method = "kmeans")
#> SigDoTS: 900 spots, 200 genes; 5 candidate domains; testing from the top of the tree
#>   test at node 9 (900 spots, 5 candidate domains): split (115 simulated datasets) [15 s]
#>   test at node 8 (600 spots, 4 candidate domains): split (117 simulated datasets) [8 s]
#>   test at node 6 (300 spots, 2 candidate domains): no split (20 simulated datasets) [1 s]
#>   test at node 7 (300 spots, 2 candidate domains): no split (20 simulated datasets) [1 s]
fit
#> SigDoTS: 900 spots, 200 genes
#> Number of domains: 3   (spots per domain: 300, 300, 300)
#> 
#> Split tree ([node] spots, candidate domains: decision):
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
```

The three domains match the three true regions:

``` r
table(domain = domains(fit)$domain, true_region = sigdots_example$region)
#>       true_region
#> domain   1   2   3
#>      1   0   0 300
#>      2 300   0   0
#>      3   0 300   0
```

``` r
plot(fit)
```

<img src="man/figures/README-domains-plot-1.svg" width="70%" />

``` r
plot(fit, type = "tree")
```

<img src="man/figures/README-tree-plot-1.svg" width="90%" />

`summary(fit)` adds a table of the tests (statistic, number of simulated
datasets, p-value, level, decision). The [Getting
started](https://yan-lab-msu.github.io/SigDoTS/articles/SigDoTS.html)
tutorial explains every line of this output.

## Input data format

`sigdots()` takes the data in the form you have it:

| You have                                                           | Call                                            |
|--------------------------------------------------------------------|-------------------------------------------------|
| a **Seurat** object (normalised, with variable genes set)          | `sigdots(obj, K0 = 10)`                         |
| a **SpatialExperiment** object (with a `logcounts` assay)          | `sigdots(spe, K0 = 10, genes = hvg)`            |
| a raw **counts matrix** (genes x spots) and a coordinate table     | `sigdots(sigdots_prepare(counts), xy, K0 = 10)` |
| a normalised **expression matrix** (spots x genes) and coordinates | `sigdots(x, xy, K0 = 10)`                       |

plus one number, `K0`, the number of candidate domains (more than the
number of domains you expect). Instead of `K0` you can give your own
over-segmentation with `candidate_labels`, a vector or the name of a
metadata column. `add_domains(obj, fit)` writes the domains back into a
Seurat or SpatialExperiment object. See [Using SigDoTS on your own
data](https://yan-lab-msu.github.io/SigDoTS/articles/own-data.html).

## Tutorials

- [Getting
  started](https://yan-lab-msu.github.io/SigDoTS/articles/SigDoTS.html):
  the demo above, line by line.
- [Real data
  application](https://yan-lab-msu.github.io/SigDoTS/articles/dlpfc.html):
  the paper’s two analyses of a public Visium section of human brain
  cortex with manually labelled layers, from download to the domains:
  the interior of Layer 3 (one domain) and Layer 6 (its superficial and
  deep parts).
- [Using SigDoTS on your own
  data](https://yan-lab-msu.github.io/SigDoTS/articles/own-data.html):
  the five input forms (Seurat, SpatialExperiment, Scanpy file, counts,
  matrices), the choice of the candidate domains, exact or approximate
  spatial computation, run time and memory.
- [Troubleshooting and
  FAQ](https://yan-lab-msu.github.io/SigDoTS/articles/faq.html): every
  error and warning the package can give, and what to do.
- [How SigDoTS
  works](https://yan-lab-msu.github.io/SigDoTS/articles/how-it-works.html):
  the method step by step, without formulas.

All but the real-data application are also installed with the package:
`vignette("SigDoTS")`, `vignette("own-data")`, `vignette("faq")`,
`vignette("how-it-works")`.

## How long does it take?

Almost all of the time goes into the simulated datasets, each of which
is clustered as the data were; a test uses up to 120 of them by default,
or more where its level requires it. Measured with BANKSY candidate
domains (`K0 = 15`) on one core, by the number of spots or cells in the
part being tested:

|                              Spots or cells in the part | Time per simulated dataset | Peak memory of the R process |
|--------------------------------------------------------:|---------------------------:|-----------------------------:|
|                                                   1,189 |                      1.3 s |              at most 2.6 GiB |
|                                                   3,784 |                      5.5 s |              at most 3.3 GiB |
|                                                  13,690 |                       30 s |             at most 14.6 GiB |
|                          25,343 (Vecchia approximation) |                       45 s |             at most 10.3 GiB |
| 365,416 (a whole Xenium section, Vecchia approximation) |                   10.1 min |                       92 GiB |

Several cores run the simulated datasets of a test in parallel (4 cores
were 2.9 times as fast as one on the 25,343-cell part, 8 cores 4.4
times); every core holds its own copy of the data.

## How SigDoTS works, in brief

1.  **Candidate domains.** BANKSY (or k-means on the first 30 principal
    components, BayesSpace, or your own labels) divides the spots into
    `K0` candidate domains.
2.  **Tree.** Groups that touch in space are merged pairwise, the most
    similar first (Ward’s criterion on the candidate domains’ means in
    the first 30 principal components), into a binary tree.
3.  **Tests from the top.** At each split, the statistic is the
    within-group sum of squares divided by the total sum of squares,
    over all genes (smaller means a clearer split). A single-domain
    model is fitted to the spots of that part of the tree: a
    matrix-normal model whose spatial correlation is specified in
    advance (Matérn 3/2, reaching the adjacent spots only: its length
    scale is the median distance to the fifth-nearest spot) and whose
    gene covariance is estimated about the part’s mean. Datasets
    simulated from it are clustered in the same way, and the p-value is
    (1 + the number of them that split at least as clearly as the data)
    / (1 + the number of simulated datasets); a normal approximation
    that needs fewer simulated datasets is available
    (`pvalue_method = "normal_adaptive"`). A test on m of the n spots
    uses the level `alpha * (m - 1) / (n - 1)`.
4.  **Domains.** A part is split only when its test is significant;
    otherwise it is a domain.

## Citation

Manuscript in preparation. Until it is published, please cite the
package: `citation("SigDoTS")`.

## Licence and contact

SigDoTS is released under the MIT licence ([LICENSE.md](LICENSE.md)).
Questions and bug reports: open an issue on GitHub, or write to the
maintainer (`maintainer("SigDoTS")`).
