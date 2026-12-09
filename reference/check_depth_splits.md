# Check the tested splits for sequencing depth

SigDoTS tests transformed expression, so a difference in sequencing
depth (library size) that remains after normalization is a difference in
its input, and a split that follows it can be retained as a domain.
`check_depth_splits()` compares log library size between the two sides
of every split [`sigdots()`](sigdots.md) tested and reports the splits
that may follow depth, with what is needed to decide whether each is
technical or biological. It only reports: the decisions of
[`sigdots()`](sigdots.md) are not changed.

## Usage

``` r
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

# S3 method for class 'sigdots_depth_check'
print(x, ...)

# S3 method for class 'sigdots_depth_check'
as.data.frame(x, ...)
```

## Arguments

- fit:

  A result of [`sigdots()`](sigdots.md).

- counts:

  The raw counts of the spots of `fit`, one row per gene (gene names as
  row names) and one column per spot, as for
  [`sigdots_prepare()`](sigdots_prepare.md); a matrix or a sparse
  `Matrix`. Spots are matched by name when the column names contain the
  spot identifiers of `fit` (`domains(fit)$spot`), and are otherwise
  taken in the order of the input of [`sigdots()`](sigdots.md). Gives
  each spot's library size and is needed for the expression and thinning
  checks.

- lib_size:

  The library size of every spot, in the order of the input of
  [`sigdots()`](sigdots.md) or named by spot. When given, it is used for
  the AUCs and the medians instead of the column sums of `counts`.

- cell_type:

  Optional cell-type label of every spot (for spots with several cells,
  the main one), in the order of the input or named by spot.

- coords:

  The spot coordinates, the ones given to [`sigdots()`](sigdots.md) by
  default.

- markers:

  Optional marker genes for the thinning check: a character vector used
  for every checked split, or a list of character vectors named by node.

- domain_labels:

  Optional names of the retained domains, one per spot (for example the
  names used in a figure), constant within each retained domain. By
  default the retained domains are D1, D2, ..., numbered as by
  `print(fit)` and [`domains()`](domains.md).

- auc_threshold:

  A split is flagged when the AUC of log library size between its two
  sides is at least this (0.75 by default, the threshold of the SigDoTS
  paper).

- triage:

  `"retained"` (the default) checks the flagged splits that were
  retained (decision "split"); `"flagged"` checks every flagged split.

- min_cpm:

  A gene enters the pseudobulk correlation when its mean count per
  million over the two sides is at least this (50 by default).

- n_neighbors:

  The number of nearest spots of the split used to place a spot outside
  it (15 by default).

- side_fraction:

  A spot outside the split is near one side when more than this fraction
  of those neighbors lie on that side (0.7 by default).

- max_neighbor_dist:

  Spots outside the split whose nearest spot of the split is farther
  than this, in the units of `coords`, are not used (`Inf` by default:
  all are used).

- min_spots:

  An outside domain enters the per-domain comparison when it has at
  least this many spots near each side (10 by default).

- seed:

  The seed of the thinning (the node number is added to it); the random
  number state of the session is not changed.

- verbose:

  Print the report (`TRUE` by default).

- x:

  A result of `check_depth_splits()`.

- ...:

  Not used.

## Value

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

## Details

**AUC.** For each tested split, the two sides are compared by the area
under the receiver operating characteristic curve (AUC) of log library
size, given as max(AUC, 1 - AUC): 0.5 means no difference, 1 complete
separation. A split with an AUC of at least `auc_threshold` is flagged.

**Checks of a flagged split.** For each flagged retained split (each
flagged split with `triage = "flagged"`):

- cell types (with `cell_type`): the majority cell type of each side and
  its share, and whether the two sides share it;

- expression (with `counts`): the Pearson correlation of the two sides'
  depth-normalized pseudobulk profiles, log(1 + counts per million) over
  the genes with a mean of at least `min_cpm`; over all spots of each
  side and, when the two sides share their majority cell type, over the
  spots of that type only;

- region (with coordinates): each spot outside the split, of another
  cell type than the two sides' majority types when `cell_type` is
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
  the markers' mean log(1 + counts per 10,000) is recompared, over the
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

## See also

[`check_depth_input()`](check_depth_input.md) for the check before
testing; [`summary.sigdots()`](summary.sigdots.md) for the tests.

## Examples

``` r
# \donttest{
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
#> Sequencing depth of the tested splits (a report: the decisions of sigdots() are unchanged)
#> 4 tested splits, 2 retained. AUC of log library size >= 0.75: 1 (1 retained).
#> 
#>  node split                       decision AUC  median_left median_right fold
#>  9    D1 vs D2+D3                 split    0.74 1,996       1,490        1.34
#>  8    D2 vs D3                    split    1.00 1,000       1,996        2.00
#>  6    candidates 3 vs 4 within D2 no split 0.53 1,000       1,000        1.00
#>  7    candidates 1 vs 2 within D3 no split 0.56 2,001       1,989        1.01
#>  flag
#>      
#>  *   
#>      
#>      
#> 
#> Checks of the flagged splits:
#>   node 8, D2 vs D3 (AUC 1.00; D2 shallower, 2.00-fold):
#>     pseudobulk r = -0.624 (all spots, 200 genes)
#>     spots of other domains near the split: no domain has 10 or more near each side
#>     thinning the deeper side removes 0% of the marker differences (5 markers)
#> 
#> A flagged split between spots of one cell type with matching profiles, in a region where other
#> cell types also have small libraries, follows technical variation; one whose depth difference
#> follows tissue composition can be biological.
chk$splits[, c("split", "decision", "auc", "fold", "flagged")]
#>                         split decision       auc     fold flagged
#> 1                 D1 vs D2+D3    split 0.7409361 1.339148   FALSE
#> 2                    D2 vs D3    split 1.0000000 1.995502    TRUE
#> 3 candidates 3 vs 4 within D2 no split 0.5308820 1.000000   FALSE
#> 4 candidates 1 vs 2 within D3 no split 0.5628474 1.006033   FALSE
# }
```
