# Plot a SigDoTS result

`plot(fit, type = ...)` draws one of three plots of a
[`sigdots()`](sigdots.md) result: a map of the retained domains, a map
of the initial candidate domains, or the testing tree. Each plot is a
ggplot2 object, so titles, colors and themes can be changed by adding to
it as usual, and it can be saved with
[`ggplot2::ggsave()`](https://ggplot2.tidyverse.org/reference/ggsave.html).

## Usage

``` r
# S3 method for class 'sigdots'
plot(x, type = c("domains", "candidates", "tree"), point_size = NULL, ...)
```

## Arguments

- x:

  A result of [`sigdots()`](sigdots.md).

- type:

  Which plot to draw, one of:

  - `"domains"` (the default): a map of the spots at their coordinates,
    each colored by its retained domain, with the domain numbers and the
    boundaries between domains drawn in.

  - `"candidates"`: the same map colored by initial candidate domain,
    with the boundaries of the retained domains drawn in, so that you
    can see which candidate domains were merged.

  - `"tree"`: the testing tree, as `print(x)` shows it, as a diagram:
    every tested node with its decision, p-value and node-specific
    threshold; the nodes that became retained domains in the colors of
    `"domains"`; the initial candidate domains (the leaves) along the
    bottom.

- point_size:

  For the two maps: the size of the points, a positive number. `NULL`
  (the default) means `45 / sqrt(number of spots)`, kept between 0.2 and
  3.

- ...:

  Not used.

## Value

A ggplot object; printing it draws the plot.

## Details

The maps draw each spot at its coordinates with equal scales on the two
axes, and the y axis pointing upwards. Image coordinates (such as the
pixel rows of a Visium image) count downwards, so a map may appear
upside down compared with the tissue image; add
[`ggplot2::scale_y_reverse()`](https://ggplot2.tidyverse.org/reference/scale_continuous.html)
to turn it. Domains are colored in the order of their numbers with a
fixed palette of eight colors (more domains use
[`grDevices::hcl.colors()`](https://rdrr.io/r/grDevices/palettes.html));
the boundaries are drawn between neighboring spots of different domains.
Each domain's number is written inside the domain, not on a boundary:
for every spot of the domain, the distance to the nearest spot of
another domain or to the edge of the tissue is measured, and among the
spots where it is at least three quarters of its largest value, the
number goes to the one nearest the domain's mean position. A domain in
several separate pieces is numbered once. The candidate map numbers its
candidate domains in the same way.

## See also

[`summary.sigdots()`](summary.sigdots.md) for the tests as a table,
[`domains()`](domains.md) for the retained domain of every spot.

## Examples

``` r
# \donttest{
fit <- sigdots(sigdots_example$x, sigdots_example$coords, K0 = 5, cluster_method = "kmeans",
               verbose = FALSE)
plot(fit)

plot(fit, type = "candidates")

plot(fit, type = "tree")

plot(fit) + ggplot2::ggtitle("My title")

# }
```
