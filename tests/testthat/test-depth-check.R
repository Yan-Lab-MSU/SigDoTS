# check_depth_input() and check_depth_splits(): the AUCs equal a direct computation, the result of
# sigdots() is not changed, spots are matched by name, and a depth difference is flagged.

depth_counts <- function(n_spots, depth, n_genes = 40, seed = 2) {
  set.seed(seed)
  prof <- stats::rgamma(n_genes, 2)
  prof <- prof / sum(prof)
  matrix(stats::rpois(n_genes * n_spots, outer(prof, depth)), n_genes, n_spots,
         dimnames = list(paste0("g", seq_len(n_genes)), NULL))
}

test_that("check_depth_splits() reports every tested split and changes no decision", {
  d <- make_bands()   # 12 x 12
  fit <- suppressWarnings(sigdots(d$x, d$coords, K0 = 5, cluster_method = "kmeans", B_min = 5, B_max = 5,
                                  verbose = FALSE))
  fit0 <- fit
  depth <- ifelse(d$coords[, 1] <= 6, 100, 300)   # the left half of the grid has a third of the depth
  counts <- depth_counts(nrow(d$x), depth)
  colnames(counts) <- rownames(d$x)
  chk <- check_depth_splits(fit, counts, cell_type = rep("A", nrow(d$x)), markers = c("g1", "g2"),
                            verbose = FALSE)
  expect_identical(fit, fit0)
  tested <- fit$tests[fit$tests$tested, ]
  expect_identical(chk$splits$node, tested$node)
  expect_identical(chk$splits$decision, tested$decision)
  lib <- colSums(counts)
  for (i in seq_len(nrow(chk$splits))) {
    k <- match(chk$splits$node[i], fit$tree$node)
    a <- fit$spot_indices[[as.character(fit$tree$left[k])]]
    b <- fit$spot_indices[[as.character(fit$tree$right[k])]]
    w <- stats::wilcox.test(log(lib[a]), log(lib[b]), exact = FALSE)$statistic / (length(a) * length(b))
    expect_equal(chk$splits$auc_left_gt_right[i], unname(w))
  }
  expect_true(all(chk$splits$auc >= 0.5 & chk$splits$auc <= 1))
  expect_identical(chk$splits$flagged, chk$splits$auc >= 0.75)
  expect_identical(chk$splits$checked, chk$splits$flagged & chk$splits$decision == "split")
  expect_identical(as.data.frame(chk), chk$splits)
  expect_output(print(chk), "tested splits")

  # spots are matched by name; a library-size vector gives the same AUCs
  chk2 <- check_depth_splits(fit, counts[, rev(seq_len(ncol(counts)))], verbose = FALSE)
  expect_equal(chk2$splits$auc, chk$splits$auc)
  chk3 <- check_depth_splits(fit, lib_size = lib, verbose = FALSE)
  expect_equal(chk3$splits$auc, chk$splits$auc)
  expect_error(check_depth_splits(fit, t(unname(counts)), verbose = FALSE), "transpose")
})

test_that("check_depth_input() flags a component that follows depth", {
  depth <- rep(c(100, 300), each = 200)
  counts <- depth_counts(400, depth, n_genes = 50, seed = 1)
  colnames(counts) <- paste0("s", 1:400)
  x <- sigdots_prepare(counts, n_genes = 50)
  expect_warning(check_depth_input(x, counts, n_pcs = 3, verbose = FALSE), "library size")
  res <- suppressWarnings(check_depth_input(x, counts, n_pcs = 3, verbose = FALSE))
  expect_identical(names(res), c("pc", "var_explained", "spearman_rho", "flagged"))
  expect_true(any(res$flagged))
  expect_true(max(abs(res$spearman_rho)) > 0.5)
  expect_true(all(res$var_explained > 0 & res$var_explained < 1))
  expect_output(suppressWarnings(check_depth_input(x, counts, n_pcs = 3)), "variance")
})
