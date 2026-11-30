# Real data application: human dorsolateral prefrontal cortex (Visium)

This tutorial repeats the two analyses of human dorsolateral prefrontal
cortex (DLPFC) in the SigDoTS paper, on the public 10x Genomics Visium
section 151673 of Maynard et al. (2021). The cortex is organized in
layers, and every spot of this section is labeled by hand with its layer
(Layer 1 to Layer 6 and white matter). As in the paper, these manual
labels serve only to define the analyzed regions and to interpret the
retained domains:

- **The Layer 3 interior, a negative control.** The interior of Layer 3
  has limited evidence of discrete molecular substructure. BANKSY still
  divides it into two, three or four candidate domains when asked to;
  the question is whether SigDoTS merges them into one retained domain.
  In the paper it did so in this section and in five of the seven other
  sections that contain Layers 2 and 4, at every `K0`; in sections
  151674 and 151676 it retained two domains, which the paper counts as
  false splits.
- **Layer 6, a reported subdivision.** Previous studies reported
  molecularly distinct superficial (next to Layer 5) and deep (next to
  the white matter) subdomains of Layer 6; the question is whether
  SigDoTS retains this subdivision. In the paper it did so in this
  section and the three other sections from the same donor, but in only
  one of the eight sections from two other donors, and the retained
  boundary divides a gradual transition from neuronal to oligodendrocyte
  and myelination signal.

The four runs below took 8, 6, 7 and 35 seconds on 8 cores (25 November
2026, SigDoTS 0.3.0, R 4.5.1, BANKSY 1.4.0). To keep this page quick to
build, the code is shown as it was run and the results are loaded from a
saved file. From the public data, this code computes exactly the
expression matrices and coordinates of the paper’s analyses, and BANKSY
gives the same candidate domains, so the retained domains are those of
the paper. The p-values can differ slightly from the published ones,
because the two stop drawing null replicates at different points: the
paper’s runs drew them in batches of 40, one per core, and checked
whether the decision was settled only after each batch, whereas the
package checks after every replicate, in the same order on any number of
cores. At the root of the Layer 6 test, for example, the paper drew 120
null replicates (p = 1/121 = 0.008) and the package stops at 115 (p =
1/116 = 0.0086); for the Layer 3 interior the paper reports 0.976, 0.976
and 1.000 (from 40 replicates) and the package 1.000, 0.952 and 1.000
(from 20). The decisions are the same.

As in the paper, the candidate domains come from BANKSY, a spatial
domain-detection method that combines each spot’s expression with
information from neighboring spots, so that its candidate domains are
spatially coherent (`cluster_method = "banksy"`; the Banksy package
needs R 4.4 or later).

## The data

The 12 DLPFC sections of Maynard et al. are available as one
`SpatialExperiment` object from the Bioconductor package spatialLIBD. It
holds the counts, the spot positions, the manual layers
(`layer_guess_reordered`) and log-normalized counts (`logcounts`). The
download is about 400 MB and is kept in a cache, so it happens once.

``` r

# install.packages("BiocManager")
# BiocManager::install(c("spatialLIBD", "scran", "Banksy"))
library(SigDoTS)
library(spatialLIBD)
library(scran)

spe <- fetch_data(type = "spe")                  # the 12 sections of Maynard et al. (2021); downloaded once
spe <- spe[, spe$sample_id == "151673"]          # section 151673
layer <- spe$layer_guess_reordered               # the manual layer of each spot
table(layer, useNA = "ifany")
```

    #> layer
    #> Layer1 Layer2 Layer3 Layer4 Layer5 Layer6     WM   <NA> 
    #>    273    253    989    218    673    692    513     28

![The spots of section 151673 colored by their manually annotated
cortical layer](dlpfc_files/figure-html/layers-map-1.svg)

## Preparing the data

As in the paper, the expression of a gene in a spot is log(1 + 10,000 ×
count / spot total), where the spot total is taken over all genes, and
SigDoTS uses the 2,000 highly variable genes, those with the largest
biological variance as estimated by scran’s
[`modelGeneVar()`](https://rdrr.io/pkg/scran/man/modelGeneVar.html) from
spatialLIBD’s `logcounts`.

``` r

lib <- Matrix::colSums(counts(spe))              # each spot's total count, over all genes
hvg <- getTopHVGs(modelGeneVar(spe), n = 2000)   # the 2,000 most variable genes
spe <- spe[hvg, ]
assay(spe, "logcpm") <- log1p(t(t(as.matrix(counts(spe))) / lib) * 1e4)   # log(1 + 10,000 x count / total)
```

The positions are pixel coordinates in the tissue image, where rows
count downwards. Flipping the row axis makes the plots below appear the
same way up as the image; the test does not care, because it uses only
distances between spots.

``` r

xy <- spatialCoords(spe)
coords <- cbind(x = xy[, "pxl_col_in_fullres"], y = -xy[, "pxl_row_in_fullres"])
```

The settings of the paper’s analysis code differ from the package’s
defaults in three places, which every call below gives explicitly: the
tree is built on 15 principal components (`n_pcs = 15`; the default is
30); BANKSY uses 20 principal components
(`cluster_args = list(npcs = 20)`; by default the smaller of `n_pcs` and
20); and a candidate split is tested only if each child region has at
least 8 spots (the minimum child size,
`sigdots_control(min_child_size = 8)`; the default is 10). Everything
else is the default: BANKSY’s λ = 0.2 and 15 neighbors, 20 to 120 null
replicates per test, an overall error level of 0.05 for the whole tree,
seed 1.

## The Layer 3 interior

The paper keeps the Layer 3 spots that lie away from both of its
boundaries. For each Layer 3 spot, the distance to the nearest Layer 2
spot, divided by the sum of the distances to the nearest Layer 2 spot
and to the nearest Layer 4 spot, is its normalized cortical depth: 0 at
Layer 2, 1 at Layer 4. The spots with normalized depth between 0.25 and
0.75 form the Layer 3 interior.

``` r

relative_depth <- function(target, inner, outer) {
  d_inner <- apply(target, 1, function(p) min(sqrt((inner[, 1] - p[1])^2 + (inner[, 2] - p[2])^2)))
  d_outer <- apply(target, 1, function(p) min(sqrt((outer[, 1] - p[1])^2 + (outer[, 2] - p[2])^2)))
  d_inner / (d_inner + d_outer)
}
l3 <- which(layer == "Layer3")
depth <- relative_depth(coords[l3, ], coords[which(layer == "Layer2"), ], coords[which(layer == "Layer4"), ])
l3_interior <- l3[depth >= 0.25 & depth <= 0.75]
```

This keeps 536 of the 989 Layer 3 spots:

![Section 151673: the Layer 3 spots, and among them the interior band
that is analyzed](dlpfc_files/figure-html/interior-map-1.svg)

SigDoTS with two, three and four initial candidate domains:

``` r

fit_l3 <- lapply(2:4, function(K0)
  sigdots(spe[, l3_interior], coords = coords[l3_interior, ], K0 = K0, assay = "logcpm",
          cluster_method = "banksy", cluster_args = list(npcs = 20), n_pcs = 15,
          control = sigdots_control(min_child_size = 8), n_cores = 8))
names(fit_l3) <- paste0("K0_", 2:4)
fit_l3[["K0_3"]]
```

    #> SigDoTS: 536 spots, 2000 genes
    #> Retained domains: 1   (spots per domain: 536)
    #> 
    #> Testing tree ([node] spots, candidate domains: decision):
    #> [5] 536 spots, candidate domains 1,2,3: no split   => DOMAIN 1
    #> ├── candidate domain 2  183 spots
    #> └── candidate domains 1,3  353 spots
    #>     ├── candidate domain 1  65 spots
    #>     └── candidate domain 3  288 spots
    #> 
    #> Use summary() for the tests.

With every value of `K0`, the test at the root, which asks whether all
536 spots come from a single domain, fails to reject the single-domain
null, so SigDoTS retains the Layer 3 interior as one domain and does not
test the splits below:

    #>   K0 candidate_domains p_value clearer null_used domains
    #> 1  2                 2   1.000      20        20       1
    #> 2  3                 3   0.952      19        20       1
    #> 3  4                 4   1.000      20        20       1

`clearer` is the number of null replicates whose root split was at least
as clear as the observed one (a cluster index at most the observed one),
out of `null_used`. With `K0 = 3`, BANKSY’s three candidate domains
(left) and the one domain that SigDoTS retains (right):

![Layer 3 interior: BANKSY's three initial candidate domains (left) and
the one domain SigDoTS retains
(right)](dlpfc_files/figure-html/map-l3-1.svg)

## Layer 6

All 692 spots labeled Layer 6, with three initial candidate domains:

``` r

l6 <- which(layer == "Layer6")
fit_l6 <- sigdots(spe[, l6], coords = coords[l6, ], K0 = 3, assay = "logcpm",
                  cluster_method = "banksy", cluster_args = list(npcs = 20), n_pcs = 15,
                  control = sigdots_control(min_child_size = 8), n_cores = 8)
fit_l6
```

    #> SigDoTS: 692 spots, 2000 genes
    #> Retained domains: 2   (spots per domain: 187, 505)
    #> 
    #> Testing tree ([node] spots, candidate domains: decision):
    #> [5] 692 spots, candidate domains 1,2,3: split
    #> ├── [3] 187 spots, candidate domain 3   => DOMAIN 1
    #> └── [4] 505 spots, candidate domains 1,2: no split   => DOMAIN 2
    #>     ├── candidate domain 1  260 spots
    #>     └── candidate domain 2  245 spots
    #> 
    #> Use summary() for the tests.

The test at the root, on the candidate split between candidate domain 3
(187 spots) and candidate domains 1 and 2 (505 spots), rejects the
single-domain null: 0 of the 115 null replicates split as clearly (p =
0.0086, below the threshold 0.05). The second test, inside those 505
spots, fails to reject (p = 0.24, against its threshold 0.036), so
candidate domains 1 and 2 are merged. The two retained domains are
superficial and deep Layer 6. For a spot of domain 1, the median
distance to the nearest white-matter spot is 275 pixels and to the
nearest Layer 5 spot 1,040 pixels: it is the deep Layer 6 domain. For
domain 2, the two distances are 1,077 and 478 pixels: the superficial
Layer 6 domain.

![Layer 6: BANKSY's three initial candidate domains (left) and the two
domains SigDoTS retains (right)](dlpfc_files/figure-html/map-l6-1.svg)

The tests:

    #> SigDoTS 0.3.0
    #> Data:     692 spots x 2000 genes (SpatialExperiment, assay "logcpm", 2000 genes)
    #> Start:    BANKSY; 3 initial candidate domains
    #> Spatial:  full-matrix computation up to 16 GiB per test, Vecchia approximation (60 neighbors) above
    #> Alpha:    0.05 (overall error level)
    #> P-values: Monte Carlo
    #> 
    #> Retained domains: 2   (spots per domain: 187, 505)
    #> 
    #> Testing tree:
    #> [5] 692 spots, candidate domains 1,2,3: split
    #> ├── [3] 187 spots, candidate domain 3   => DOMAIN 1
    #> └── [4] 505 spots, candidate domains 1,2: no split   => DOMAIN 2
    #>     ├── candidate domain 1  260 spots
    #>     └── candidate domain 2  245 spots
    #> 
    #> Tests, from the root:
    #>  test spots    CI null_used      p threshold decision
    #>   [5]   692 0.975       115 0.0086    0.0500    split
    #>   [4]   505 0.986        20 0.2381    0.0365 no split

![The testing tree of the Layer 6
run](dlpfc_files/figure-html/tree-l6-1.svg)

The two tests used different numbers of null replicates (`null_used`),
because SigDoTS stops drawing them as soon as the decision is certain.
At the second test, 4 of the first 20 were already at least as clear as
the observed split, so its p-value could no longer fall below its
threshold; at the first, none of 115 was, which is enough to know that
the p-value would end below 0.05 even with all 120.

In both analyses, the spatial correlation of the single-domain null
model spans the adjacent spots only: its length scale (`ell` in
`fit$tests`) is the median distance from a spot of the node being tested
to its fifth-nearest neighbor, which on the Visium grid is one of its
six adjacent spots (138.8 pixels here).

The paper also applied these analyses to the other sections of this
dataset: the Layer 6 analysis to all 12 sections from three donors, and
the Layer 3 interior analysis to the eight sections that contain Layers
2 and 4. Replace `"151673"` in the second line of the code to run
another section; the Layer 3 interior analysis needs a section with
Layers 2 and 4.

## Writing the result back

[`add_domains()`](../reference/add_domains.md) puts the retained domain
of every spot into the object, next to the other per-spot information,
for whatever you do next:

``` r

spe_l6 <- add_domains(spe[, l6], fit_l6)
head(colData(spe_l6)[, c("layer_guess_reordered", "sigdots_domain", "sigdots_candidate_domain")])
```

## Versions used for this page

    #>                        SigDoTS                              R 
    #>                        "0.3.0" "R version 4.5.1 (2025-06-13)" 
    #>                         Banksy                    spatialLIBD 
    #>                        "1.4.0"                       "1.22.0" 
    #>                          scran              SpatialExperiment 
    #>                       "1.38.1"                       "1.20.0" 
    #>                          irlba                         Matrix 
    #>                        "2.3.7"                        "1.7.4"
