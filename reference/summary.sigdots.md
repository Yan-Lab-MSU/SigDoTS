# Print and summarize a SigDoTS result

`print(fit)` (or typing `fit`) shows the number of retained domains and
the testing tree of a [`sigdots()`](sigdots.md) result. `summary(fit)`
shows, in addition, the settings of the run and a table with one row per
test; the table is also returned, as `summary(fit)$tests`, for use in
your own code.

## Usage

``` r
# S3 method for class 'sigdots'
print(x, ...)

# S3 method for class 'sigdots'
summary(object, ...)

# S3 method for class 'summary.sigdots'
print(x, ...)
```

## Arguments

- x, object:

  A result of [`sigdots()`](sigdots.md) (for `print.summary.sigdots()`,
  a result of [`summary()`](https://rdrr.io/r/base/summary.html)).

- ...:

  Not used.

## Value

[`print()`](https://rdrr.io/r/base/print.html) returns its argument
invisibly. [`summary()`](https://rdrr.io/r/base/summary.html) returns a
list of class `"summary.sigdots"` with two elements: `fit`, the result,
and `tests`, the table described above (a data frame with the columns
`node`, `spots`, `candidate_domains`, `statistic`, `null_used`,
`p_value`, `level` and `decision`). Printing it shows the summary.

## Details

The printed summary has four parts: the settings (header lines), the
number of retained domains, the testing tree, and the tests table,
followed, where they apply, by the tests in which null replicates were
invalid and replaced, the tests in which k-means took the place of the
domain-detection method on some null replicates, the nodes whose spots
fall into separate pieces, and a note when the initial candidate domains
were supplied by you.

## The header lines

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
  [`sigdots()`](sigdots.md)).

## The testing tree

Every line that starts with a number in brackets, `[9]` say, is a node
of the tree: the number of spots it holds and the candidate domains
descending from it, then the decision of the test at that node. SigDoTS
tests from the root: the whole sample first, then the two child regions
of every rejected node. `split` means that the test rejected the
single-domain null hypothesis: the two child regions are retained and
each is tested in turn. `no split` means that it did not reject: the
child regions are merged, and the node is a retained domain.
`=> DOMAIN k` marks a node that was not split further: it is the k-th
retained domain, and the lines under it list the candidate domains it
contains with their numbers of spots. A leaf (a single candidate domain)
is never tested; when its parent is split, it is a retained domain by
itself. `[!] NOT TESTED` marks a node for which no null replicate gave a
testable split; it is reported as a retained domain. The tree is drawn
with box-drawing characters, or with `|--` and `` `-- `` where the
console cannot show them.

## The tests table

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
  the mean and standard deviation of the null replicates' cluster
  indices; it is printed in scientific notation when below 0.0001;

- `level` (printed as `threshold`): the node-specific threshold of this
  test, `alpha * (spots - 1) / (n - 1)` for a sample of n spots, which
  controls the family-wise error rate of the whole tree at `alpha` when
  the p-values are valid;

- `decision`: `split` when `p_value <= level`, `no split` otherwise, or
  why the node was not tested: `not tested: no valid null replicate`
  (none of the null replicates gave a testable split),
  `not tested: too few spots` or `not tested: a child region too small`
  (smaller than `min_node_size` or `min_child_size` of
  [`sigdots_control()`](sigdots_control.md)),
  `not tested: B_cap too small` (the threshold is so small that more
  than `B_cap` null replicates would be needed), and, rarely,
  `not tested: one candidate domain`,
  `not tested: normal-adaptive approximation impossible` or
  `not tested: too few null replicates` (the normal-adaptive
  approximation could not be computed). A node that is not tested is
  reported as a retained domain.

## Separate pieces

Candidate domains are merged along the nearest-neighbor links of their
spots (`k_nn` of [`sigdots_control()`](sigdots_control.md)). The spots
of a tested node may fall into separate pieces on these links (a layer
cut by a fold of the tissue, or a few spots whose neighbors all belong
to other candidate domains).
[`summary()`](https://rdrr.io/r/base/summary.html) lists such nodes with
the sizes of their pieces (for example "242, 49, 14 and 3 single
spots"). A null replicate in which a piece gets a candidate domain of
its own cannot be arranged in a tree; it is invalid and is replaced. If
the initial candidate domains of the data themselves cannot all be
joined because the whole sample is in separate pieces, SigDoTS joins
each smaller piece to the rest by a link between their closest spots
before it builds the tree, and says so.

## See also

[`domains()`](domains.md) for the retained domain of every spot,
[`plot.sigdots()`](plot.sigdots.md) for the maps and the tree,
[`sigdots()`](sigdots.md) for the components of the result.

## Examples

``` r
# \donttest{
fit <- sigdots(sigdots_example$x, sigdots_example$coords, K0 = 5, cluster_method = "kmeans",
               verbose = FALSE)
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
#> SigDoTS 0.3.0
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
# }
```
