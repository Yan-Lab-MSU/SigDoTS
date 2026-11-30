# The datasets come from make_bands() (helper-data.R); candidate domains by k-means, which needs
# no other package (the default, BANKSY, needs Bioconductor's Banksy).

test_that("a 20 x 20 three-band dataset runs end to end and the accessors agree", {
  d <- make_bands(nx = 20, ny = 20)
  fit <- sigdots(d$x, d$coords, K0 = 5, cluster_method = "kmeans", B_min = 5, B_max = 5, verbose = FALSE)
  expect_s3_class(fit, "sigdots")
  dm <- domains(fit)
  expect_equal(nrow(dm), nrow(d$x))
  expect_identical(dm$spot, rownames(d$x))
  expect_false(anyNA(dm$domain))
  expect_setequal(unique(dm$domain), seq_along(fit$domain_nodes))
  expect_identical(names(dm), c("spot", "domain", "candidate_domain"))
  # the domains are exactly the spots under the domain nodes, in the tree's order
  for (k in seq_along(fit$domain_nodes))
    expect_setequal(fit$spot_ids[fit$spot_indices[[as.character(fit$domain_nodes[k])]]], dm$spot[dm$domain == k])
  st <- summary(fit)$tests
  expect_identical(names(st), c("node", "spots", "candidate_domains", "statistic", "null_used", "p_value", "level", "decision"))
  tt <- fit$tests
  expect_true(tt$tested[1])
  # the p-value is (1 + clearer) / (1 + null_used) at every test
  ok <- tt$tested
  expect_equal(st$p_value[ok], (1 + tt$clearer[ok]) / (1 + st$null_used[ok]))
  # every simulated dataset drawn was either used or invalid
  expect_identical(tt$null_drawn[ok], tt$null_used[ok] + tt$null_replaced[ok])
  # each test's level is alpha * (m - 1) / (n - 1)
  expect_equal(st$level[ok], 0.05 * (st$spots[ok] - 1) / (nrow(d$x) - 1))
  # without the limit on extra draws being reached, a node is split exactly when p <= level
  expect_false(any(tt$limit_reached))
  expect_identical(st$decision[ok] == "split", st$p_value[ok] <= st$level[ok])
  expect_output(print(fit), "Retained domains")
  out <- capture.output(print(summary(fit)))
  expect_true(any(out == paste("SigDoTS", utils::packageVersion("SigDoTS"))))
  expect_true(any(grepl("Tests, from the root:", out)))
  expect_true(any(grepl("k-means on 30 principal components", out)))
  expect_false(any(grepl("clearer|null_median", out)))
  expect_identical(fit$version, as.character(packageVersion("SigDoTS")))
})

test_that("the three true bands are found and the result is one domain per band", {
  d <- make_bands(nx = 20, ny = 20)
  fit <- sigdots(d$x, d$coords, K0 = 5, cluster_method = "kmeans", B_min = 10, B_max = 50, verbose = FALSE)
  tab <- table(domains(fit)$domain, d$band)
  expect_identical(dim(tab), c(3L, 3L))
  expect_identical(sum(tab > 0), 3L)
})

test_that("the length scale of a test is the median distance to the fifth-nearest spot of its part", {
  d <- make_bands(nx = 20, ny = 20)   # unit grid: 4 spots at distance 1, 4 at sqrt(2), 4 at 2
  fit <- sigdots(d$x, d$coords, K0 = 5, cluster_method = "kmeans", B_min = 5, B_max = 5, verbose = FALSE)
  expect_equal(fit$tests$ell[1], sqrt(2))
  # every tested part uses its own spots
  for (i in which(fit$tests$tested)) {
    idx <- fit$spot_indices[[as.character(fit$tests$node[i])]]
    expect_equal(fit$tests$ell[i], stats::median(RANN::nn2(d$coords[idx, ], k = 6)$nn.dists[, 6]))
  }
  # another neighbour
  fit9 <- sigdots(d$x, d$coords, K0 = 5, cluster_method = "kmeans", B_min = 5, B_max = 5, verbose = FALSE,
                  control = sigdots_control(ell_neighbor = 9))
  expect_equal(fit9$tests$ell[1], 2)
  expect_error(sigdots_control(ell_neighbor = 0), "ell_neighbor")
})

test_that("the result does not depend on the number of cores, and the user's seed is kept", {
  skip_on_os("windows")
  d <- make_bands()
  set.seed(123); before <- .Random.seed
  f1 <- suppressWarnings(sigdots(d$x, d$coords, K0 = 5, cluster_method = "kmeans", B_min = 5, B_max = 5, n_cores = 1, verbose = FALSE))
  expect_identical(.Random.seed, before)
  f2 <- suppressWarnings(sigdots(d$x, d$coords, K0 = 5, cluster_method = "kmeans", B_min = 5, B_max = 5, n_cores = 2, verbose = FALSE))
  expect_identical(f1$tests, f2$tests)
  expect_identical(f1$null_statistics, f2$null_statistics)
  expect_identical(f1$domains, f2$domains)
  # 3 cores as well, except under R CMD check --as-cran, which allows at most 2 (parallel stops with
  # "simultaneous processes spawned" when _R_CHECK_LIMIT_CORES_ is set).
  chk <- tolower(Sys.getenv("_R_CHECK_LIMIT_CORES_"))
  if (!nzchar(chk) || chk == "false") {
    f3 <- suppressWarnings(sigdots(d$x, d$coords, K0 = 5, cluster_method = "kmeans", B_min = 5, B_max = 5, n_cores = 3, verbose = FALSE))
    expect_identical(f1$tests, f3$tests)
    expect_identical(f1$null_statistics, f3$null_statistics)
    expect_identical(f1$domains, f3$domains)
  }
})

test_that("the normal approximation computes its p-values as defined, on any number of cores", {
  skip_on_os("windows")
  d <- make_bands(nx = 20, ny = 20)
  f1 <- suppressWarnings(sigdots(d$x, d$coords, K0 = 5, cluster_method = "kmeans", pvalue_method = "normal_adaptive", verbose = FALSE))
  f2 <- suppressWarnings(sigdots(d$x, d$coords, K0 = 5, cluster_method = "kmeans", pvalue_method = "normal_adaptive", n_cores = 2,
                                 verbose = FALSE))
  expect_identical(f1$tests, f2$tests)
  expect_identical(f1$null_statistics, f2$null_statistics)
  t <- f1$tests[f1$tests$tested, ]
  expect_gt(nrow(t), 0L)
  for (i in seq_len(nrow(t))) {
    nul <- f1$null_statistics[[as.character(t$node[i])]]
    # 10 valid simulated datasets, or 50 when the first p-value lies within a factor of 10 of the level
    near <- t$p_initial[i] >= t$level[i] / 10 && t$p_initial[i] <= 10 * t$level[i]
    expect_identical(t$refined[i], near)
    expect_identical(length(nul), if (near) 50L else 10L)
    expect_identical(t$null_used[i], length(nul))
    expect_equal(t$p_initial[i], stats::pnorm(t$statistic[i], mean(nul[1:10]), stats::sd(nul[1:10])))
    expect_equal(t$p_value[i], stats::pnorm(t$statistic[i], mean(nul), stats::sd(nul)))
    expect_identical(t$decision[i] == "split", t$p_value[i] <= t$level[i])
  }
  # the first valid simulated datasets of a test are those of the Monte Carlo run with the same seed
  fm <- suppressWarnings(sigdots(d$x, d$coords, K0 = 5, cluster_method = "kmeans", B_min = 10, B_max = 10, verbose = FALSE))
  root <- as.character(f1$root)
  expect_identical(f1$null_statistics[[root]][1:10], fm$null_statistics[[root]][1:10])
  expect_identical(f1$settings$pvalue_method, "normal_adaptive")
  expect_output(print(summary(f1)),
                "normal-adaptive approximation \\(10 null replicates per test, 50 when p is near the threshold\\)")
  expect_output(print(summary(fm)), "P-values: Monte Carlo")
  expect_error(sigdots(d$x, d$coords, K0 = 5, cluster_method = "kmeans", pvalue_method = "normal_adaptive", normal_n_initial = 1),
               "normal_n_initial")
  expect_error(sigdots(d$x, d$coords, K0 = 5, cluster_method = "kmeans", normal_n_initial = 20, normal_n_refine = 10), "normal_n_refine")
  expect_error(sigdots_control(normal_band = 1), "normal_band")
})

test_that("the spatial computation is chosen by memory, and supplied labels are used as the candidate domains", {
  d <- make_bands(nx = 20, ny = 20)
  labs <- stats::kmeans(prcomp(d$x)$x[, 1:5], centers = 5, nstart = 5)$cluster
  fit <- sigdots(d$x, d$coords, candidate_labels = paste0("g", labs), cluster_method = "kmeans",
                 spatial_method = "exact", B_min = 5, B_max = 5, verbose = FALSE)
  expect_equal(fit$settings$K0, 5L)
  expect_true(fit$settings$candidate_labels_supplied)
  expect_identical(fit$tests$backend[1], "dense_chol")
  # the user's own labels come back, spot by spot
  expect_identical(domains(fit)$candidate_domain, paste0("g", labs))
  expect_output(print(summary(fit)), "labels supplied by the user")
  # the default chooses: the full matrix here, the Vecchia approximation when the limit is below what a test needs
  fa <- sigdots(d$x, d$coords, candidate_labels = paste0("g", labs), cluster_method = "kmeans",
                B_min = 5, B_max = 5, verbose = FALSE)
  expect_identical(fa$settings$spatial_method, "auto")
  expect_identical(fa$tests, fit$tests)
  fv <- sigdots(d$x, d$coords, candidate_labels = paste0("g", labs), cluster_method = "kmeans",
                B_min = 5, B_max = 5, verbose = FALSE, control = sigdots_control(max_exact_memory_gib = 1e-6))
  expect_true(all(fv$tests$backend[fv$tests$tested] == "vecchia"))
  fv2 <- sigdots(d$x, d$coords, candidate_labels = paste0("g", labs), cluster_method = "kmeans",
                 spatial_method = "vecchia", B_min = 5, B_max = 5, verbose = FALSE)
  expect_identical(fv2$tests, fv$tests)
})

test_that("parts too small to test are domains, and every spot has a domain", {
  d <- make_bands(nx = 6, ny = 5, p = 20, q_signal = 10)   # 30 spots
  fit <- suppressWarnings(sigdots(d$x, d$coords, K0 = 3, cluster_method = "kmeans", B_min = 5, B_max = 5, verbose = FALSE))
  expect_false(anyNA(domains(fit)$domain))
  expect_gte(length(fit$domain_nodes), 1L)
  d2 <- make_bands()   # 12 x 12
  fit2 <- suppressWarnings(sigdots(d2$x, d2$coords, K0 = 5, cluster_method = "kmeans", B_min = 5, B_max = 5, verbose = FALSE))
  expect_false(anyNA(domains(fit2)$domain))
  nt <- fit2$tests[!fit2$tests$tested, , drop = FALSE]
  expect_true(all(grepl("^not tested: ", nt$decision)))
  expect_true(all(nt$node %in% fit2$domain_nodes))
})

test_that("an invalid null replicate is replaced by the next one, on any number of cores", {
  skip_on_os("windows")
  d <- make_bands(nx = 20, ny = 20)
  # With min_child_size = 60 some null replicates have a root split with a child region below 60.
  ctl <- sigdots_control(min_child_size = 60)
  f1 <- suppressWarnings(sigdots(d$x, d$coords, K0 = 5, cluster_method = "kmeans", B_min = 10, B_max = 10, n_cores = 1,
                                 verbose = FALSE, control = ctl))
  t1 <- f1$tests
  i <- which(t1$tested & t1$null_replaced > 0L)
  expect_gt(length(i), 0L)
  i <- i[1]
  node <- as.character(t1$node[i])
  # the invalid ones are not counted, and the p-value is defined on the valid ones
  expect_length(f1$null_statistics[[node]], t1$null_used[i])
  expect_equal(t1$p_value[i], (1 + t1$clearer[i]) / (1 + t1$null_used[i]))
  expect_identical(t1$null_drawn[i], t1$null_used[i] + t1$null_replaced[i])
  expect_match(t1$null_invalid_reasons[i], "a child region of its root split below min_child_size")
  expect_false(anyNA(domains(f1)$domain))
  expect_output(print(summary(f1)), "Invalid null replicates")
  # the same result on 2 cores
  f2 <- suppressWarnings(sigdots(d$x, d$coords, K0 = 5, cluster_method = "kmeans", B_min = 10, B_max = 10, n_cores = 2,
                                 verbose = FALSE, control = ctl))
  expect_identical(f1$tests, f2$tests)
  expect_identical(f1$null_statistics, f2$null_statistics)
})

test_that("additional draws are limited, and a node with no valid null replicate is a domain without a test", {
  d <- make_bands(nx = 20, ny = 20)
  # With min_child_size = 120 the test on 260 spots (child regions of 120 and 140) is still made,
  # but null replicates do not split that evenly.
  expect_warning(fit <- sigdots(d$x, d$coords, K0 = 5, cluster_method = "kmeans", B_min = 10, B_max = 10, verbose = FALSE,
                                control = sigdots_control(min_child_size = 120)),
                 "No null replicate gave a testable split|limit on additional draws")
  tt <- fit$tests
  k <- which(tt$limit_reached | tt$skip_reason %in% "all_null_replicates_failed")
  expect_gte(length(k), 1L)
  # the test drew its planned number plus max(20, a quarter of it), and no more
  expect_identical(tt$null_drawn[k], tt$null_max[k] + pmax(20L, as.integer(ceiling(tt$null_max[k] / 4))))
  expect_false(anyNA(domains(fit)$domain))
  none <- which(tt$skip_reason %in% "all_null_replicates_failed")
  if (length(none)) {
    expect_identical(tt$decision[none], rep("not tested: no valid null replicate", length(none)))
    expect_true(all(tt$node[none] %in% fit$domain_nodes))
    expect_output(print(fit), "[!] NOT TESTED (no valid null replicate)", fixed = TRUE)
  }
  expect_output(print(summary(fit)), "Invalid null replicates")
  expect_s3_class(plot(fit, type = "tree"), "ggplot")
})

test_that("spots in separate pieces: reported, and joined only when the tree needs it", {
  d <- make_bands(nx = 20, ny = 20)
  cut <- d$coords[, 1] %in% c(10, 11)              # remove two columns: two pieces of 180 spots
  # k-means candidate domains follow the bands; the middle band lies in both pieces, so the candidate
  # domains can be joined along the spot links and nothing is added
  fit <- suppressWarnings(sigdots(d$x[!cut, ], d$coords[!cut, ], K0 = 4, cluster_method = "kmeans", B_min = 5, B_max = 5,
                                  verbose = FALSE))
  expect_null(fit$spot_pieces)
  expect_false(anyNA(domains(fit)$domain))
  expect_output(print(summary(fit)), "pieces of 180, 180")
  # candidate domains that each lie in one piece cannot be joined: the pieces are joined by their closest spots
  left <- d$coords[!cut, 1] < 10
  labs <- ifelse(left, ifelse(d$coords[!cut, 2] <= 10, "a", "b"), ifelse(d$coords[!cut, 2] <= 10, "c", "d"))
  expect_warning(fit2 <- sigdots(d$x[!cut, ], d$coords[!cut, ], candidate_labels = labs, cluster_method = "kmeans",
                                 B_min = 5, B_max = 5, verbose = FALSE),
                 "joined by their closest spots")
  expect_identical(fit2$spot_pieces, c(180L, 180L))
  expect_false(anyNA(domains(fit2)$domain))
  expect_output(print(summary(fit2)), "all spots: pieces of 180, 180")
  # the joining itself: two pieces become one, by one added edge
  g <- SigDoTS:::build_knn_graph(d$coords[!cut, ], 6L)
  expect_equal(igraph::components(g$graph)$no, 2L)
  g2 <- SigDoTS:::.connect_pieces(g, d$coords[!cut, ])
  expect_equal(igraph::components(g2$graph)$no, 1L)
  expect_equal(sum(g2$adj) - sum(g$adj), 2L)
  expect_identical(SigDoTS:::.connect_pieces(g2, d$coords[!cut, ])$adj, g2$adj)
})

test_that("the default clustering method is BANKSY and asks for its package when it is missing", {
  expect_identical(eval(formals(sigdots)$cluster_method)[1], "banksy")
  skip_if(requireNamespace("Banksy", quietly = TRUE), "Banksy is installed")
  d <- make_bands()
  expect_error(sigdots(d$x, d$coords, K0 = 5, verbose = FALSE), "needs the Bioconductor package")
})

test_that("input mistakes are reported in terms of the user's arguments", {
  d <- make_bands()
  expect_error(sigdots(t(d$x), d$coords, K0 = 5, cluster_method = "kmeans", verbose = FALSE), "use t\\(x\\)")
  expect_error(sigdots(d$x, cbind(d$coords, 1), K0 = 5, cluster_method = "kmeans", verbose = FALSE), "exactly two columns")
  expect_error(sigdots(d$x, d$coords, cluster_method = "kmeans", verbose = FALSE), "Give K0")
  expect_error(sigdots(d$x, d$coords, K0 = 4, candidate_labels = rep(1:5, length.out = nrow(d$x)),
                       cluster_method = "kmeans", verbose = FALSE), "distinct labels")
  dup <- d$coords; dup[seq(2, nrow(dup), 2), ] <- dup[seq(1, nrow(dup), 2), ]
  expect_error(sigdots(d$x, dup, K0 = 5, cluster_method = "kmeans", verbose = FALSE), "share their coordinates")
  expect_error(sigdots_control(kmeans_fallback = NA), "kmeans_fallback")
  # the full matrix stops, naming the options, when its memory estimate exceeds the limit
  expect_error(sigdots(d$x, d$coords, K0 = 5, cluster_method = "kmeans", spatial_method = "exact", verbose = FALSE,
                      control = sigdots_control(max_exact_memory_gib = 1e-6)), "max_exact_memory_gib")
})
