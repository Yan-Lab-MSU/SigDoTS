# Getting started with SigDoTS

This tutorial runs SigDoTS on the simulated dataset that comes with the
package and shows how to read every part of the result. It takes about
half a minute to run.

``` r

library(SigDoTS)
```

## The example data

`sigdots_example` has 900 spots on a 30 x 30 grid and 200 genes. The
spots belong to three true domains of 300 spots each. Forty of the genes
(“marker” genes) have different means in the three domains; the noise is
correlated between adjacent spots and between genes.

``` r

str(sigdots_example, max.level = 1)
#> List of 3
#>  $ x     : num [1:900, 1:200] 4.91 5.08 4.24 3.02 3.43 ...
#>   ..- attr(*, "dimnames")=List of 2
#>  $ coords: num [1:900, 1:2] 0 0.0345 0.069 0.1034 0.1379 ...
#>   ..- attr(*, "dimnames")=List of 2
#>  $ region: int [1:900] 1 1 1 1 1 1 1 1 1 1 ...
sigdots_example$x[1:3, c(1:3, 198:200)]
#>         marker001 marker002 marker003  gene198  gene199  gene200
#> spot001  4.914224  2.709408  3.150064 3.920368 4.565912 4.580361
#> spot002  5.080150  2.737839  4.375521 4.853302 3.884944 4.671929
#> spot003  4.235001  3.674376  4.364852 5.666895 2.500645 4.960052
table(sigdots_example$region)
#> 
#>   1   2   3 
#> 300 300 300
```

SigDoTS needs two things: the expression matrix `x` (one row per spot,
one column per gene, already normalized) and the coordinates `coords`
(one row per spot, two columns, in the same order). The true regions are
not used; we keep them to compare with the result.

If your data are in a Seurat or SpatialExperiment object, pass the
object itself instead of the two matrices; see
[`vignette("own-data")`](../articles/own-data.md).

## Running SigDoTS

The main choice to make is the number of initial candidate domains,
`K0`. SigDoTS first divides the spots into `K0` initial candidate
domains with a domain-detection method. `K0` should be larger than the
number of domains you expect, so that each candidate domain lies inside
one true domain; SigDoTS then tests which candidate domains to retain
and which to merge. Here we use `K0 = 5` for three true domains.

The candidate domains are detected by BANKSY by default, which needs the
Bioconductor package Banksy. For this simulated example we use k-means
on the first 30 principal components (`cluster_method = "kmeans"`),
which needs no other package.

``` r

fit <- sigdots(sigdots_example$x, sigdots_example$coords, K0 = 5, cluster_method = "kmeans")
#> SigDoTS: 900 spots, 200 genes; 5 initial candidate domains; testing from the root of the tree
#>   test at node 9 (900 spots, 5 candidate domains): split (115 null replicates) [15 s]
#>   test at node 8 (600 spots, 4 candidate domains): split (117 null replicates) [10 s]
#>   test at node 6 (300 spots, 2 candidate domains): no split (20 null replicates) [1 s]
#>   test at node 7 (300 spots, 2 candidate domains): no split (20 null replicates) [1 s]
```

While it runs, SigDoTS prints one line per test: which node of the tree
is tested, how many spots and candidate domains that node has, the
decision, the number of null replicates it used and the time it took.
`verbose = FALSE` silences these lines.

## The testing tree

``` r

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
```

How to read the tree:

- Each line starting with a number in brackets is a *node* of the tree,
  with its number of spots and the candidate domains it contains.
- `split` or `no split` is the decision of the test at that node:
  `split` means the test rejected the single-domain null and the two
  child regions are retained; `no split` means it failed to reject and
  the candidate domains below are merged. SigDoTS tests from the root
  downward: the whole sample first; the two child nodes of a retained
  split are tested in turn.
- `=> DOMAIN k` marks a node that was not split further: it is the k-th
  retained domain. Inside a domain, only the candidate domains and their
  sizes are listed.
- A single candidate domain (a leaf; here candidate domain 5, `[5]`) is
  never tested; when the split of its parent is retained, it becomes a
  retained domain by itself.

## The tests

``` r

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
```

The table has one row per test: `CI` is the cluster index of the
observed split (between 0 and 1; smaller values indicate greater
separation), `null_used` the number of null replicates the test used,
`p` the p-value, `threshold` the node-specific threshold of this test,
and `decision` the outcome. The split is retained when `p <= threshold`.
The threshold of a test on m of the n spots is
`alpha * (m - 1) / (n - 1)` (here `alpha = 0.05` and n = 900); this
hierarchical adjustment controls the family-wise error rate, the
probability of rejecting at least one true single-domain null in the
whole tree, at `alpha` when the p-values are valid. Every column is
explained in [`?summary.sigdots`](../reference/summary.sigdots.md).

By default each test draws at least 20 and at most 120 null replicates
(`B_min`, `B_max`), more where the p-value could not otherwise reach the
test’s threshold, and stops as soon as the decision cannot change: a
test that clearly fails to reject stops after 20.

The table is also returned as a data frame:

``` r

summary(fit)$tests
#>   node spots candidate_domains statistic null_used     p_value      level
#> 1    9   900         1,2,3,4,5 0.7253203       115 0.008620690 0.05000000
#> 2    8   600           1,2,3,4 0.9136916       117 0.008474576 0.03331479
#> 3    6   300               3,4 0.9590927        20 0.428571429 0.01662959
#> 4    7   300               1,2 0.9594429        20 0.428571429 0.01662959
#>   decision
#> 1    split
#> 2    split
#> 3 no split
#> 4 no split
```

## Getting the domains

``` r

head(domains(fit))
#>      spot domain candidate_domain
#> 1 spot001      2                4
#> 2 spot002      2                3
#> 3 spot003      2                3
#> 4 spot004      2                4
#> 5 spot005      2                4
#> 6 spot006      2                4
table(domain = domains(fit)$domain, true_region = sigdots_example$region)
#>       true_region
#> domain   1   2   3
#>      1   0   0 300
#>      2 300   0   0
#>      3   0 300   0
```

The three retained domains are the three true regions. `domains(fit)`
has one row per spot in the order of the data, so it can be joined to
any other per-spot information. If the data came from a Seurat or
SpatialExperiment object, `add_domains(object, fit)` writes the domain
of every spot into the object.

## Plots

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws three
kinds of plots, all ggplot2 objects that you can modify as usual.

The retained domains, with the domain numbers and the boundaries between
domains:

``` r

plot(fit)
```

![](SigDoTS_files/figure-html/plot-domains-1.svg)

The initial candidate domains, with the boundaries of the retained
domains, showing which candidate domains were merged:

``` r

plot(fit, type = "candidates")
```

![](SigDoTS_files/figure-html/plot-candidates-1.svg)

The testing tree, with each test’s decision, p-value and threshold:

``` r

plot(fit, type = "tree")
```

![](SigDoTS_files/figure-html/plot-tree-1.svg)

## Reproducibility

The same data, arguments and `seed` (default 1) give the same result,
whatever the number of cores (`n_cores`). SigDoTS does not change the
random-number state of your session.

## Invalid null replicates

Every null replicate goes through the same domain detection and tree
building as the data. Some give no testable split: their candidate
domains are not spatially connected (they cannot all be joined along the
links between neighboring spots), or a child region of their root split
has fewer than `min_child_size` spots. Such a null replicate is invalid;
it is discarded, and a replacement is drawn, up to a limit.
[`summary()`](https://rdrr.io/r/base/summary.html) lists the tests where
this happened and why; [`vignette("faq")`](../articles/faq.md) explains
when it does.

## Next

- [`vignette("own-data", package = "SigDoTS")`](../articles/own-data.md):
  preparing your own data and choosing the options.
- [`vignette("faq", package = "SigDoTS")`](../articles/faq.md): every
  error and warning, and the questions users ask most.
- [`vignette("how-it-works", package = "SigDoTS")`](../articles/how-it-works.md):
  what SigDoTS computes, step by step.
