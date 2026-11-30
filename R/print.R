# Characters for drawing the tree: box-drawing characters where the console can show them,
# plain ASCII otherwise. Written as escapes so the R code itself stays ASCII.
.tree_glyphs <- function(unicode = isTRUE(l10n_info()[["UTF-8"]])) {
  if (unicode) list(tee = "\u251c\u2500\u2500 ", last = "\u2514\u2500\u2500 ", pipe = "\u2502   ",
                    blank = "    ", mark = "[!]")
  else list(tee = "|-- ", last = "`-- ", pipe = "|   ", blank = "    ", mark = "[!]")
}

.candidates_text <- function(g) if (length(g) == 1L) sprintf("candidate domain %s", g) else
  sprintf("candidate domains %s", paste(g, collapse = ","))

# The testing tree as lines of text. Above the retained domains every node shows its test's
# decision; inside a retained domain only the candidate domains and their sizes are listed.
.tree_lines <- function(fit, g = .tree_glyphs()) {
  tr <- fit$tree
  t <- fit$tests
  out <- character(0)
  rec <- function(id, prefix, last, root, inside) {
    i <- match(id, tr$node)
    groups <- fit$candidate_names[fit$groups_under[[as.character(id)]]]
    line <- if (inside) {
      sprintf("%s  %d spots", .candidates_text(groups), tr$spots[i])
    } else {
      k <- match(id, t$node)
      dom <- match(id, fit$domain_nodes)
      head <- sprintf("[%d] %d spots, %s", id, tr$spots[i], .candidates_text(groups))
      mid <- if (!is.na(k)) switch(t$decision[k],
          "split" = ": split",
          "no split" = ": no split",
          "not tested: no valid null replicate" =
            sprintf(": %s NOT TESTED (no valid null replicate)", g$mark),
          sprintf(": %s", t$decision[k])) else ""
      tail <- if (!is.na(dom)) sprintf("   => DOMAIN %d", dom) else ""
      paste0(head, mid, tail)
    }
    out <<- c(out, if (root) line else paste0(prefix, if (last) g$last else g$tee, line))
    kids <- c(tr$left[i], tr$right[i])
    kids <- kids[!is.na(kids)]
    pre <- if (root) "" else paste0(prefix, if (last) g$blank else g$pipe)
    now_inside <- inside || id %in% fit$domain_nodes || id %in% fit$untested_nodes
    for (j in seq_along(kids)) rec(kids[j], pre, j == length(kids), FALSE, now_inside)
  }
  rec(fit$root, "", TRUE, TRUE, FALSE)
  out
}

.domain_line <- function(fit) {
  sizes <- tabulate(fit$domains[!is.na(fit$domains)], nbins = length(fit$domain_nodes))
  s <- if (length(sizes)) sprintf("Retained domains: %d   (spots per domain: %s)", length(fit$domain_nodes),
                                  paste(sizes, collapse = ", ")) else "Retained domains: 0"
  s
}

#' Print and summarize a SigDoTS result
#'
#' `print(fit)` (or typing `fit`) shows the number of retained domains and the testing tree of
#' a [sigdots()] result. `summary(fit)` shows, in addition, the settings of the run and a table
#' with one row per test; the table is also returned, as `summary(fit)$tests`, for use in your
#' own code.
#'
#' @param x,object A result of [sigdots()] (for `print.summary.sigdots()`, a result of
#'   `summary()`).
#' @param ... Not used.
#'
#' @details
#' The printed summary has four parts: the settings (header lines), the number of retained
#' domains, the testing tree, and the tests table, followed, where they apply, by the tests in
#' which null replicates were invalid and replaced, the tests in which k-means took the place of
#' the domain-detection method on some null replicates, the nodes whose spots fall into separate
#' pieces, and a note when the initial candidate domains were supplied by you.
#'
#' @section The header lines:
#' * `Data`: the number of spots and genes, and, for an object, where the expression came from.
#' * `Start`: how the initial candidate domains were made (`cluster_method`, or "labels supplied
#'   by the user") and how many there are (`K0`).
#' * `Spatial`: the computation of the spatial covariance (the full-matrix computation, the
#'   Vecchia approximation with its number of neighbors, or the automatic choice between them by
#'   the memory a test needs).
#' * `Alpha`: `alpha`, the overall error level.
#' * `P-values`: "Monte Carlo", or "normal-adaptive approximation" with its numbers of null
#'   replicates (see `pvalue_method` in [sigdots()]).
#'
#' @section The testing tree:
#' Every line that starts with a number in brackets, `[9]` say, is a node of the tree: the
#' number of spots it holds and the candidate domains descending from it, then the decision of
#' the test at that node. SigDoTS tests from the root: the whole sample first, then the two
#' child regions of every rejected node. `split` means that the test rejected the single-domain
#' null hypothesis: the two child regions are retained and each is tested in turn. `no split`
#' means that it did not reject: the child regions are merged, and the node is a retained
#' domain. `=> DOMAIN k` marks a node that was not split further: it is the k-th retained
#' domain, and the lines under it list the candidate domains it contains with their numbers of
#' spots. A leaf (a single candidate domain) is never tested; when its parent is split, it is a
#' retained domain by itself. `[!] NOT TESTED` marks a node for which no null replicate gave a
#' testable split; it is reported as a retained domain. The tree is drawn with box-drawing
#' characters, or with `|--` and `` `-- `` where the console cannot show them.
#'
#' @section The tests table:
#' One row per node of the tree that the testing reached, from the root. The printed table
#' shows the tested nodes; the returned table, `summary(fit)$tests`, has every reached node,
#' with `NA` numbers for those not tested. The columns:
#' * `node` (printed as `test`): the node number used in the tree;
#' * `spots`: the number of spots in that node;
#' * `candidate_domains`: the candidate domains descending from that node (in the returned table
#'   only);
#' * `statistic` (printed as `CI`): the cluster index of the candidate split at that node,
#'   between 0 and 1: the within-region sum of squares of the two child regions divided by the
#'   total sum of squares, over all genes. Smaller values indicate greater separation;
#' * `null_used`: the number of valid null replicates the test used. An invalid one (its
#'   candidate domains are not all spatially connected, or a child region of its root split has
#'   fewer than `min_child_size` spots) is discarded and replaced by a new one and is not counted
#'   here; the summary lists the tests where this happened, with the number replaced and the
#'   reasons;
#' * `p_value` (printed as `p`): the p-value of the test. The Monte Carlo p-value is
#'   (1 + the number of null replicates whose cluster index was at most the observed one) /
#'   (1 + `null_used`), so with few null replicates it can take only a few values; the
#'   decision is what the test establishes. With the normal-adaptive approximation it is the
#'   normal probability of a cluster index at most the observed one, given the mean and standard
#'   deviation of the null replicates' cluster indices; it is printed in scientific notation when
#'   below 0.0001;
#' * `level` (printed as `threshold`): the node-specific threshold of this test,
#'   `alpha * (spots - 1) / (n - 1)` for a sample of n spots, which controls the family-wise
#'   error rate of the whole tree at `alpha` when the p-values are valid;
#' * `decision`: `split` when `p_value <= level`, `no split` otherwise, or why the node was not
#'   tested: `not tested: no valid null replicate` (none of the null replicates gave a testable
#'   split), `not tested: too few spots` or `not tested: a child region too small` (smaller than
#'   `min_node_size` or `min_child_size` of [sigdots_control()]),
#'   `not tested: B_cap too small` (the threshold is so small that more than `B_cap` null
#'   replicates would be needed), and, rarely, `not tested: one candidate domain`,
#'   `not tested: normal-adaptive approximation impossible` or
#'   `not tested: too few null replicates` (the normal-adaptive approximation could not be
#'   computed). A node that is not tested is reported as a retained domain.
#'
#' @section Separate pieces:
#' Candidate domains are merged along the nearest-neighbor links of their spots (`k_nn` of
#' [sigdots_control()]). The spots of a tested node may fall into separate pieces on these links
#' (a layer cut by a fold of the tissue, or a few spots whose neighbors all belong to other
#' candidate domains). `summary()` lists such nodes with the sizes of their pieces (for example
#' "242, 49, 14 and 3 single spots"). A null replicate in which a piece gets a candidate domain
#' of its own cannot be arranged in a tree; it is invalid and is replaced. If the initial
#' candidate domains of the data themselves cannot all be joined because the whole sample is in
#' separate pieces, SigDoTS joins each smaller piece to the rest by a link between their closest
#' spots before it builds the tree, and says so.
#'
#' @return `print()` returns its argument invisibly. `summary()` returns a list of class
#'   `"summary.sigdots"` with two elements: `fit`, the result, and `tests`, the table described
#'   above (a data frame with the columns `node`, `spots`, `candidate_domains`, `statistic`,
#'   `null_used`, `p_value`, `level` and `decision`). Printing it shows the summary.
#' @seealso [domains()] for the retained domain of every spot, [plot.sigdots()] for the maps and
#'   the tree, [sigdots()] for the components of the result.
#' @examples
#' \donttest{
#' fit <- sigdots(sigdots_example$x, sigdots_example$coords, K0 = 5, cluster_method = "kmeans",
#'                verbose = FALSE)
#' fit
#' summary(fit)
#' summary(fit)$tests
#' }
#' @name summary.sigdots
NULL

#' @rdname summary.sigdots
#' @method print sigdots
#' @export
print.sigdots <- function(x, ...) {
  cat(sprintf("SigDoTS: %d spots, %d genes\n", x$n_spots, x$n_genes))
  writeLines(.domain_line(x))
  cat("\nTesting tree ([node] spots, candidate domains: decision):\n")
  writeLines(.tree_lines(x))
  cat("\nUse summary() for the tests.\n")
  invisible(x)
}

#' @rdname summary.sigdots
#' @method summary sigdots
#' @export
summary.sigdots <- function(object, ...) {
  structure(list(fit = object, tests = .summary_tests(object)), class = "summary.sigdots")
}

#' @rdname summary.sigdots
#' @method print summary.sigdots
#' @export
print.summary.sigdots <- function(x, ...) {
  fit <- x$fit
  s <- fit$settings
  t <- fit$tests
  cat(sprintf("SigDoTS %s\n", fit$version))
  cat(sprintf("Data:     %d spots x %d genes%s\n", fit$n_spots, fit$n_genes,
              if (!is.null(s$input) && s$input != "matrices") paste0(" (", s$input, ")") else ""))
  cat(sprintf("Start:    %s; %d initial candidate domains\n",
              if (isTRUE(s$candidate_labels_supplied)) "labels supplied by the user"
              else if (s$cluster_method == "kmeans") sprintf("k-means on %d principal components", s$n_pcs)
              else if (s$cluster_method == "banksy") "BANKSY"
              else if (s$cluster_method == "bayesspace") "BayesSpace"
              else s$cluster_method, s$K0))
  cat(sprintf("Spatial:  %s\n", switch(s$spatial_method,
    exact = "full-matrix computation",
    vecchia = sprintf("Vecchia approximation (%d neighbors)", s$vecchia_neighbors),
    sprintf("full-matrix computation up to %g GiB per test, Vecchia approximation (%d neighbors) above",
            s$control$max_exact_memory_gib, s$vecchia_neighbors))))
  cat(sprintf("Alpha:    %g (overall error level)\n", s$alpha))
  cat(sprintf("P-values: %s\n\n", if (identical(s$pvalue_method, "normal_adaptive"))
    sprintf("normal-adaptive approximation (%d null replicates per test, %d when p is near the threshold)",
            s$normal_n_initial, s$normal_n_refine) else "Monte Carlo"))
  writeLines(.domain_line(fit))
  cat("\nTesting tree:\n")
  writeLines(.tree_lines(fit))

  tested <- t[t$tested, , drop = FALSE]
  if (nrow(tested)) {
    cat("\nTests, from the root:\n")
    tab <- data.frame(test = sprintf("[%d]", tested$node), spots = tested$spots,
                      CI = formatC(tested$statistic, format = "f", digits = 3),
                      null_used = tested$null_used,
                      p = .format_p(tested$p_value),
                      threshold = formatC(tested$level, format = "f", digits = 4),
                      decision = tested$decision, check.names = FALSE)
    print(tab, row.names = FALSE, right = TRUE)
  }
  repl <- t[!is.na(t$null_replaced) & t$null_replaced > 0L, , drop = FALSE]
  if (nrow(repl)) {
    cat("\nInvalid null replicates (discarded; replaced by the next ones in seed order):\n")
    writeLines(sprintf("  [%d] %d invalid, %d valid%s: %s", repl$node, repl$null_replaced,
                       ifelse(is.na(repl$null_used), 0L, repl$null_used),
                       ifelse(repl$limit_reached, sprintf(" of %d planned (limit on additional draws reached)", repl$null_max), ""),
                       repl$null_invalid_reasons))
  }
  fb <- t[!is.na(t$null_kmeans_fallback) & t$null_kmeans_fallback > 0L, , drop = FALSE]
  if (nrow(fb)) {
    cat(sprintf("\nNull replicates on which %s failed and k-means took its place:\n", s$cluster_method))
    writeLines(sprintf("  [%d] %d of %d", fb$node, fb$null_kmeans_fallback, fb$null_used))
  }
  disc <- t[!is.na(t$pieces), , drop = FALSE]
  if (length(fit$spot_pieces) > 1L || nrow(disc)) {
    cat(sprintf("\nSpots in separate pieces on the %d-nearest-neighbor graph:\n", s$control$k_nn))
    if (length(fit$spot_pieces) > 1L)
      cat(sprintf("  all spots: pieces of %s (joined by their closest spots to build the tree)\n", .pieces_text(fit$spot_pieces)))
    if (nrow(disc)) writeLines(sprintf("  [%d] %d spots: pieces of %s", disc$node, disc$spots,
                                       vapply(strsplit(disc$pieces, ","), function(v) .pieces_text(as.integer(v)), character(1))))
  }
  if (isTRUE(s$candidate_labels_supplied))
    cat(sprintf("\nThe initial candidate domains were supplied; the null replicates were divided with %s.\n", s$cluster_method))
  invisible(x)
}

# "242, 49, 14 and 3 single spots": the piece sizes, with single spots counted rather than listed.
.pieces_text <- function(sizes) {
  sizes <- sort(as.integer(sizes), decreasing = TRUE)
  big <- sizes[sizes > 1L]; n1 <- sum(sizes == 1L)
  paste0(paste(big, collapse = ", "),
         if (n1) sprintf("%s%d single spot%s", if (length(big)) " and " else "", n1, if (n1 > 1) "s" else "") else "")
}
