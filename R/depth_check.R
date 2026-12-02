# Checks for splits that follow sequencing depth (library size): check_depth_input() before
# testing, check_depth_splits() after. Both only report; neither changes a decision of
# sigdots(). They follow the procedure of the SigDoTS paper's Supplementary Note "Sequencing
# depth in the real-data analyses".

#' Check the input of sigdots() for sequencing depth
#'
#' SigDoTS tests transformed expression, so a difference in sequencing depth (library size)
#' that remains after normalization is a difference in its input, and a split that follows it
#' can be retained as a domain. `check_depth_input()` correlates the leading principal
#' components of the expression matrix given to [sigdots()] with log library size per spot (or
#' bin, or cell). A strong correlation shows that depth remains in the input. Run it before
#' testing; after testing, [check_depth_splits()] checks the splits.
#'
#' @param x The expression matrix given to [sigdots()]: one row per spot, one column per gene
#'   (a matrix or a sparse `Matrix`).
#' @param counts The raw counts of the same spots, one row per gene and one column per spot, as
#'   for [sigdots_prepare()]; used only for each spot's library size (its total count). Spots
#'   are matched by name when `x` has row names and `counts` has column names, and are otherwise
#'   taken in the same order. Give `counts` or `lib_size`.
#' @param lib_size The library size of every spot, instead of `counts`: in the row order of `x`,
#'   or named by spot.
#' @param n_pcs The number of leading principal components to check (10 by default).
#' @param rho_warn A component is flagged, with a warning, when the absolute value of its
#'   Spearman correlation with log library size is at least `rho_warn` (0.5 by default). A guide
#'   for reading the table, not a test.
#' @param verbose Print the table (`TRUE` by default).
#' @return A data frame with one row per principal component (invisibly when printed):
#'   * `pc`: the component, 1 being the leading one;
#'   * `var_explained`: its share of the total variance of `x`;
#'   * `spearman_rho`: the Spearman correlation of its scores with log library size (the sign of
#'     a component is arbitrary);
#'   * `flagged`: `abs(spearman_rho) >= rho_warn`.
#' @details A flagged component explains how much of the variance is printed next to it: depth
#'   in a minor component matters less than depth in the leading one. When depth remains in the
#'   input, normalize with a count model that includes library size, such as analytic Pearson
#'   residuals or regularized negative binomial regression (`Seurat::SCTransform()`), and check
#'   the splits with [check_depth_splits()] after testing.
#' @seealso [check_depth_splits()] for the check after testing.
#' @examples
#' # toy counts (genes x spots, about 2,000 per spot) with a sequencing depth that varies
#' # from spot to spot between 20% and 100%
#' set.seed(1)
#' mu <- t(expm1(sigdots_example$x)) * 0.2
#' depth <- runif(ncol(mu), 0.2, 1)
#' counts <- matrix(rpois(length(mu), mu * rep(depth, each = nrow(mu))), nrow(mu),
#'                  dimnames = dimnames(mu))
#' x <- sigdots_prepare(counts, n_genes = 200)
#' check_depth_input(x, counts, n_pcs = 5)
#' @export
check_depth_input <- function(x, counts = NULL, lib_size = NULL, n_pcs = 10, rho_warn = 0.5,
                              verbose = TRUE) {
  if (is.data.frame(x)) x <- as.matrix(x)
  if (!(is.matrix(x) || inherits(x, "Matrix"))) stop("`x` must be a matrix: one row per spot, one column per gene.", call. = FALSE)
  ids <- rownames(x) %||% as.character(seq_len(nrow(x)))
  lib <- if (!is.null(lib_size)) .depth_lib_from_vector(lib_size, ids) else
    if (!is.null(counts)) Matrix::rowSums(.depth_counts(counts, ids)) else
      stop("Give `counts` or `lib_size`.", call. = FALSE)
  .depth_check_lib(lib)
  n_pcs <- as.integer(min(n_pcs, min(dim(x)) - 1L))
  if (n_pcs < 1L) stop("`x` needs at least two rows and two columns.", call. = FALSE)

  pca <- .with_local_seed(1L, .depth_pca(x, n_pcs))
  rank_lib <- rank(lib)
  rho <- apply(pca$scores, 2, function(s) stats::cor(rank(s), rank_lib))
  out <- data.frame(pc = seq_len(n_pcs), var_explained = pca$var_explained,
                    spearman_rho = as.numeric(rho), flagged = abs(as.numeric(rho)) >= rho_warn)

  if (verbose) {
    cat("Leading principal components of x against log library size (Spearman correlation):\n")
    print(data.frame(PC = out$pc,
                     variance = sprintf("%.1f%%", 100 * out$var_explained),
                     rho = sprintf("%.2f", out$spearman_rho),
                     flag = ifelse(out$flagged, "*", "")),
          row.names = FALSE, right = FALSE)
    cat(sprintf("* |rho| >= %.2f\n", rho_warn))
  }
  if (any(out$flagged)) {
    f <- out[out$flagged, , drop = FALSE]
    warning(sprintf(paste0(
      "%s correlate%s with log library size: %s. Sequencing depth remains in the input, and ",
      "sigdots() may retain splits that follow it. Consider a count-model normalization (analytic ",
      "Pearson residuals, regularized negative binomial regression), and check the splits with ",
      "check_depth_splits() after testing."),
      paste0("PC", f$pc, collapse = ", "), if (nrow(f) == 1L) "s" else "",
      paste(sprintf("PC%d rho = %.2f (%.1f%% of the variance)", f$pc, f$spearman_rho,
                    100 * f$var_explained), collapse = ", ")), call. = FALSE)
  }
  if (verbose) invisible(out) else out
}

#' Check the tested splits for sequencing depth
#'
#' SigDoTS tests transformed expression, so a difference in sequencing depth (library size)
#' that remains after normalization is a difference in its input, and a split that follows it
#' can be retained as a domain. `check_depth_splits()` compares log library size between the
#' two sides of every split [sigdots()] tested and reports the splits that may follow depth,
#' with what is needed to decide whether each is technical or biological. It only reports: the
#' decisions of [sigdots()] are not changed.
#'
#' @param fit A result of [sigdots()].
#' @param counts The raw counts of the spots of `fit`, one row per gene (gene names as row
#'   names) and one column per spot, as for [sigdots_prepare()]; a matrix or a sparse `Matrix`.
#'   Spots are matched by name when the column names contain the spot identifiers of `fit`
#'   (`domains(fit)$spot`), and are otherwise taken in the order of the input of [sigdots()].
#'   Gives each spot's library size and is needed for the expression and thinning checks.
#' @param lib_size The library size of every spot, in the order of the input of [sigdots()] or
#'   named by spot. When given, it is used for the AUCs and the medians instead of the column
#'   sums of `counts`.
#' @param cell_type Optional cell-type label of every spot (for spots with several cells, the
#'   main one), in the order of the input or named by spot.
#' @param coords The spot coordinates, the ones given to [sigdots()] by default.
#' @param markers Optional marker genes for the thinning check: a character vector used for
#'   every checked split, or a list of character vectors named by node.
#' @param domain_labels Optional names of the retained domains, one per spot (for example the
#'   names used in a figure), constant within each retained domain. By default the retained
#'   domains are D1, D2, ..., numbered as by `print(fit)` and [domains()].
#' @param auc_threshold A split is flagged when the AUC of log library size between its two
#'   sides is at least this (0.75 by default, the threshold of the SigDoTS paper).
#' @param triage `"retained"` (the default) checks the flagged splits that were retained
#'   (decision "split"); `"flagged"` checks every flagged split.
#' @param min_cpm A gene enters the pseudobulk correlation when its mean count per million over
#'   the two sides is at least this (50 by default).
#' @param n_neighbors The number of nearest spots of the split used to place a spot outside it
#'   (15 by default).
#' @param side_fraction A spot outside the split is near one side when more than this fraction
#'   of those neighbors lie on that side (0.7 by default).
#' @param max_neighbor_dist Spots outside the split whose nearest spot of the split is farther
#'   than this, in the units of `coords`, are not used (`Inf` by default: all are used).
#' @param min_spots An outside domain enters the per-domain comparison when it has at least this
#'   many spots near each side (10 by default).
#' @param seed The seed of the thinning (the node number is added to it); the random number
#'   state of the session is not changed.
#' @param verbose Print the report (`TRUE` by default).
#' @return An object of class `sigdots_depth_check` (printed as a short report, returned
#'   invisibly when printed), a list with:
#'   * `splits`: one row per tested split, in the order of `summary(fit)` (see Details); also
#'     returned by `as.data.frame()`;
#'   * `regional`: for each checked split and outside domain, the spots near each side and their
#'     median library sizes (`NULL` without coordinates);
#'   * `thinning`: for each checked split and marker gene, the mean log-normalized expression of
#'     the shallower side, the deeper side and the thinned deeper side (`NULL` without markers);
#'   * `settings`: the settings used.
#' @details
#' **AUC.** For each tested split, the two sides are compared by the area under the receiver
#' operating characteristic curve (AUC) of log library size, given as max(AUC, 1 - AUC): 0.5
#' means no difference, 1 complete separation. A split with an AUC of at least `auc_threshold`
#' is flagged.
#'
#' **Checks of a flagged split.** For each flagged retained split (each flagged split with
#' `triage = "flagged"`):
#' * cell types (with `cell_type`): the majority cell type of each side and its share, and
#'   whether the two sides share it;
#' * expression (with `counts`): the Pearson correlation of the two sides' depth-normalized
#'   pseudobulk profiles, log(1 + counts per million) over the genes with a mean of at least
#'   `min_cpm`; over all spots of each side and, when the two sides share their majority cell
#'   type, over the spots of that type only;
#' * region (with coordinates): each spot outside the split, of another cell type than the two
#'   sides' majority types when `cell_type` is given, is placed near the side that holds more
#'   than `side_fraction` of its `n_neighbors` nearest spots of the split. Spots near the two
#'   sides are compared within each outside retained domain, because domains differ in depth
#'   and their mix near the two sides differs: `outside_auc` is the probability that, of two
#'   spots of the same outside domain, the one near the deeper side has the larger library (0.5,
#'   no regional difference), and `outside_domains_lower` reads "k/m": in k of the m outside
#'   domains with at least `min_spots` spots near each side, the spots near the shallower side
#'   have the lower median;
#' * thinning (with `counts` and `markers`): the counts of the deeper side are thinned
#'   binomially to the library sizes of the shallower side, and the markers' mean log(1 + counts
#'   per 10,000) is recompared, over the spots of the shared majority cell type when there is
#'   one. `thin_gap_closed` is the share of the deeper-minus-shallower differences that thinning
#'   removes, fitted by least squares over the markers (1, all of them; 0, none).
#'
#' **Reading a flagged split.** A split between spots of one cell type with matching profiles,
#' in a region where spots of other cell types also have small libraries, follows technical
#' variation. A split whose depth difference follows tissue composition can be biological,
#' because library size in spatial data can reflect tissue structure (Bhuva et al., Genome
#' Biology, 2024). The function gives the evidence; it does not classify.
#'
#' **Columns of `splits`.**
#' * `node`, `split`: the node of the testing tree and the split, as retained domains on each
#'   side ("D1 vs D2+D3") or, for a split inside one retained domain, as candidate domains
#'   ("candidates 4 vs 5 within D2");
#' * `left_domains`, `right_domains`, `left_candidates`, `right_candidates`, `left_spots`,
#'   `right_spots`: the two sides;
#' * `decision`, `p_value`, `level`: the test, as in `summary(fit)`;
#' * `median_lib_left`, `median_lib_right`: the median library size of each side;
#' * `auc_left_gt_right`: the probability that a spot of the left side has the larger library
#'   (ties count one half); `auc`: max(`auc_left_gt_right`, 1 - `auc_left_gt_right`);
#' * `shallower`, `fold`: the side with the smaller libraries and the ratio of the two medians,
#'   deeper over shallower;
#' * `flagged`, `checked`: the AUC is at least `auc_threshold`; the checks below were made;
#' * `majority_type_left`, `majority_share_left`, `majority_type_right`,
#'   `majority_share_right`, `same_majority_type`: cell types;
#' * `pb_cor_all`, `pb_genes_all`, `pb_cor_type`, `pb_genes_type`: the pseudobulk correlation
#'   and its number of genes, over all spots and over the shared majority cell type;
#' * `outside_n_near_shallow`, `outside_n_near_deep`, `outside_median_near_shallow`,
#'   `outside_median_near_deep`, `outside_auc`, `outside_domains_lower`: region;
#' * `thin_gap_closed`, `thin_markers`: thinning;
#' * `note`: the checks in one line.
#' @seealso [check_depth_input()] for the check before testing; [summary.sigdots()] for the
#'   tests.
#' @examples
#' \donttest{
#' fit <- sigdots(sigdots_example$x, sigdots_example$coords, K0 = 5, cluster_method = "kmeans",
#'                verbose = FALSE)
#' # toy counts (genes x spots, about 2,000 per spot) in which the spots of the left band
#' # have half the depth of the others
#' set.seed(1)
#' mu <- t(expm1(sigdots_example$x)) * 0.2
#' depth <- ifelse(sigdots_example$region == 1, 0.5, 1)
#' counts <- matrix(rpois(length(mu), mu * rep(depth, each = nrow(mu))), nrow(mu),
#'                  dimnames = dimnames(mu))
#' chk <- check_depth_splits(fit, counts, markers = colnames(sigdots_example$x)[1:5])
#' chk$splits[, c("split", "decision", "auc", "fold", "flagged")]
#' }
#' @export
check_depth_splits <- function(fit, counts = NULL, lib_size = NULL, cell_type = NULL,
                               coords = fit$coords, markers = NULL, domain_labels = NULL,
                               auc_threshold = 0.75, triage = c("retained", "flagged"),
                               min_cpm = 50, n_neighbors = 15, side_fraction = 0.7,
                               max_neighbor_dist = Inf, min_spots = 10, seed = 1,
                               verbose = TRUE) {
  if (!inherits(fit, "sigdots")) stop("`fit` must be a result of sigdots().", call. = FALSE)
  triage <- match.arg(triage)
  n <- fit$n_spots
  ids <- fit$spot_ids %||% as.character(seq_len(n))

  # ---- inputs, in the spot order of fit ----
  X <- if (!is.null(counts)) .depth_counts(counts, ids) else NULL
  lib <- if (!is.null(lib_size)) .depth_lib_from_vector(lib_size, ids) else
    if (!is.null(X)) Matrix::rowSums(X) else stop("Give `counts` or `lib_size`.", call. = FALSE)
  .depth_check_lib(lib)
  loglib <- log(lib)
  integer_counts <- !is.null(X) && .depth_is_integer_counts(X)
  if (!is.null(X) && !integer_counts)
    warning("`counts` are not non-negative whole numbers: library sizes and pseudobulk profiles assume raw counts, ",
            "and the thinning check is skipped.", call. = FALSE)
  if (!is.null(cell_type)) cell_type <- as.character(.depth_by_spot(cell_type, ids, "cell_type"))
  if (!is.null(coords)) {
    coords <- as.matrix(coords)
    if (nrow(coords) != n) stop(sprintf("`coords` has %d rows; the result has %d spots.", nrow(coords), n), call. = FALSE)
    storage.mode(coords) <- "double"
  }
  if (!is.null(markers) && is.null(X)) warning("`markers` need `counts`; the thinning check is skipped.", call. = FALSE)

  # ---- retained domains ----
  dom_id <- fit$domains
  if (anyNA(dom_id)) stop("Some spots of `fit` have no retained domain.", call. = FALSE)
  K <- length(fit$domain_nodes)
  dom_names <- if (is.null(domain_labels)) paste0("D", seq_len(K)) else {
    domain_labels <- as.character(.depth_by_spot(domain_labels, ids, "domain_labels"))
    nm <- vapply(seq_len(K), function(k) {
      u <- unique(domain_labels[dom_id == k])
      if (length(u) != 1L)
        stop(sprintf("`domain_labels` is not constant within retained domain %d (%s).", k,
                     paste(utils::head(u, 5), collapse = ", ")), call. = FALSE)
      u
    }, character(1))
    if (anyDuplicated(nm)) stop("`domain_labels` gives two retained domains the same name: ",
                                paste(unique(nm[duplicated(nm)]), collapse = ", "), call. = FALSE)
    nm
  }
  dom_pos <- integer(K)
  dom_pos[.depth_natural_order(dom_names)] <- seq_len(K)
  spot_domain <- dom_names[dom_id]

  # ---- one row per tested split ----
  tests <- fit$tests[fit$tests$tested, , drop = FALSE]
  if (!nrow(tests)) stop("`fit` has no tested split.", call. = FALSE)
  rows <- vector("list", nrow(tests))
  regional <- list()
  thinning <- list()
  for (i in seq_len(nrow(tests))) {
    v <- tests$node[i]
    k <- match(v, fit$tree$node)
    ch <- c(fit$tree$left[k], fit$tree$right[k])
    a <- as.integer(fit$spot_indices[[as.character(ch[1])]])
    b <- as.integer(fit$spot_indices[[as.character(ch[2])]])
    side_doms <- function(u) { d <- unique(dom_id[u]); dom_names[d[order(dom_pos[d])]] }
    da <- side_doms(a)
    db <- side_doms(b)
    ca <- paste(fit$candidate_names[fit$groups_under[[as.character(ch[1])]]], collapse = ",")
    cb <- paste(fit$candidate_names[fit$groups_under[[as.character(ch[2])]]], collapse = ",")
    within <- length(union(da, db)) == 1L
    lab_a <- if (within) paste("candidates", ca) else paste(da, collapse = "+")
    lab_b <- if (within) paste("candidates", cb) else paste(db, collapse = "+")
    split_label <- if (within) sprintf("candidates %s vs %s within %s", ca, cb, da) else
      sprintf("%s vs %s", lab_a, lab_b)

    auc_ab <- .depth_auc(loglib[a], loglib[b])
    left_shallow <- auc_ab < 0.5
    shallow <- if (left_shallow) a else b
    deep <- if (left_shallow) b else a
    med_a <- stats::median(lib[a])
    med_b <- stats::median(lib[b])
    row <- data.frame(
      node = v, split = split_label,
      left_domains = paste(da, collapse = "+"), right_domains = paste(db, collapse = "+"),
      left_candidates = ca, right_candidates = cb,
      left_spots = length(a), right_spots = length(b),
      decision = tests$decision[i], p_value = tests$p_value[i], level = tests$level[i],
      median_lib_left = med_a, median_lib_right = med_b,
      auc_left_gt_right = auc_ab, auc = max(auc_ab, 1 - auc_ab),
      shallower = if (left_shallow) lab_a else lab_b,
      fold = if (left_shallow) med_b / med_a else med_a / med_b,
      flagged = max(auc_ab, 1 - auc_ab) >= auc_threshold, checked = FALSE,
      majority_type_left = NA_character_, majority_share_left = NA_real_,
      majority_type_right = NA_character_, majority_share_right = NA_real_, same_majority_type = NA,
      pb_cor_all = NA_real_, pb_genes_all = NA_integer_, pb_cor_type = NA_real_, pb_genes_type = NA_integer_,
      outside_n_near_shallow = NA_integer_, outside_n_near_deep = NA_integer_,
      outside_median_near_shallow = NA_real_, outside_median_near_deep = NA_real_,
      outside_auc = NA_real_, outside_domains_lower = NA_character_,
      thin_gap_closed = NA_real_, thin_markers = NA_integer_, note = NA_character_,
      stringsAsFactors = FALSE)

    if (row$flagged && (row$decision == "split" || triage == "flagged")) {
      row$checked <- TRUE
      note <- character(0)
      shared_type <- NA_character_
      exclude_types <- character(0)

      if (!is.null(cell_type)) {
        ma <- .depth_majority(cell_type[a])
        mb <- .depth_majority(cell_type[b])
        row$majority_type_left <- ma$type
        row$majority_share_left <- ma$share
        row$majority_type_right <- mb$type
        row$majority_share_right <- mb$share
        row$same_majority_type <- !is.na(ma$type) && identical(ma$type, mb$type)
        if (row$same_majority_type) shared_type <- ma$type
        exclude_types <- c(ma$type, mb$type)
        exclude_types <- exclude_types[!is.na(exclude_types)]
        note <- c(note, sprintf("majority cell type %s (%.0f%%) | %s (%.0f%%)",
                                ma$type, 100 * ma$share, mb$type, 100 * mb$share))
      }

      if (!is.null(X)) {
        pb <- .depth_pseudobulk_cor(X, a, b, min_cpm)
        row$pb_cor_all <- pb[["r"]]
        row$pb_genes_all <- as.integer(pb[["n_genes"]])
        txt <- sprintf("pseudobulk r = %.3f (all spots, %s genes)", pb[["r"]], .depth_fmt(pb[["n_genes"]]))
        if (!is.na(shared_type)) {
          pbt <- .depth_pseudobulk_cor(X, a[cell_type[a] %in% shared_type], b[cell_type[b] %in% shared_type], min_cpm)
          row$pb_cor_type <- pbt[["r"]]
          row$pb_genes_type <- as.integer(pbt[["n_genes"]])
          txt <- sprintf("pseudobulk r = %.3f (%s, %s genes), %.3f over all spots", pbt[["r"]], shared_type,
                         .depth_fmt(pbt[["n_genes"]]), pb[["r"]])
        }
        note <- c(note, txt)
      }

      if (!is.null(coords)) {
        node_spots <- c(a, b)
        outside <- setdiff(seq_len(n), node_spots)
        if (length(exclude_types)) outside <- outside[!(cell_type[outside] %in% exclude_types)]
        rg <- .depth_regional(coords, node_spots, shallow, outside, lib, loglib, spot_domain, dom_pos,
                              dom_names, n_neighbors, side_fraction, max_neighbor_dist, min_spots)
        row$outside_n_near_shallow <- rg$n_near_shallow
        row$outside_n_near_deep <- rg$n_near_deep
        row$outside_median_near_shallow <- rg$median_near_shallow
        row$outside_median_near_deep <- rg$median_near_deep
        row$outside_auc <- rg$auc
        row$outside_domains_lower <- rg$domains_lower
        if (!is.null(rg$per_domain))
          regional[[length(regional) + 1L]] <- cbind(data.frame(node = v, split = split_label,
                                                                stringsAsFactors = FALSE), rg$per_domain)
        note <- c(note, if (rg$n_near_shallow + rg$n_near_deep == 0L) {
          "no spots outside the split near it"
        } else if (is.na(rg$auc)) {
          sprintf("spots of other domains near the split: no domain has %d or more near each side", as.integer(min_spots))
        } else {
          sprintf(paste0("spots of other domains near %s: lower than spots of the same domain near the deeper side ",
                         "in %s domains (within-domain AUC %.2f)"), row$shallower, rg$domains_lower, rg$auc)
        })
      }

      mk <- if (is.list(markers)) markers[[as.character(v)]] else markers
      if (length(mk) && !is.null(X) && integer_counts) {
        ts <- if (is.na(shared_type)) shallow else shallow[cell_type[shallow] %in% shared_type]
        td <- if (is.na(shared_type)) deep else deep[cell_type[deep] %in% shared_type]
        th <- .with_local_seed(as.integer(seed) + as.integer(v), .depth_thin_check(X, ts, td, mk))
        if (!is.null(th)) {
          thinning[[length(thinning) + 1L]] <- cbind(
            data.frame(node = v, split = split_label, spots_used = if (is.na(shared_type)) "all" else shared_type,
                       shallower = row$shallower, stringsAsFactors = FALSE), th)
          row$thin_gap_closed <- attr(th, "gap_closed")
          row$thin_markers <- nrow(th)
          note <- c(note, sprintf("thinning the deeper side removes %.0f%% of the marker differences (%d markers)",
                                  round(100 * row$thin_gap_closed) + 0, nrow(th)))
        }
      }
      row$note <- if (length(note)) paste(note, collapse = "; ") else NA_character_
    }
    rows[[i]] <- row
  }

  splits <- do.call(rbind, rows)
  rownames(splits) <- NULL
  out <- structure(list(
    splits = splits,
    regional = if (length(regional)) .depth_rbind(regional) else NULL,
    thinning = if (length(thinning)) .depth_rbind(thinning) else NULL,
    settings = list(auc_threshold = auc_threshold, triage = triage, min_cpm = min_cpm,
                    n_neighbors = as.integer(n_neighbors), side_fraction = side_fraction,
                    max_neighbor_dist = max_neighbor_dist, min_spots = as.integer(min_spots),
                    seed = as.integer(seed), lib_size = if (!is.null(lib_size)) "lib_size" else "column sums of counts",
                    domain_names = dom_names)
  ), class = "sigdots_depth_check")
  if (verbose) print(out)
  invisible(out)
}

#' @rdname check_depth_splits
#' @param x A result of `check_depth_splits()`.
#' @param ... Not used.
#' @method print sigdots_depth_check
#' @export
print.sigdots_depth_check <- function(x, ...) {
  s <- x$splits
  cat("Sequencing depth of the tested splits (a report: the decisions of sigdots() are unchanged)\n")
  cat(sprintf("%d tested splits, %d retained. AUC of log library size >= %.2f: %d (%d retained).\n\n",
              nrow(s), sum(s$decision == "split"), x$settings$auc_threshold, sum(s$flagged),
              sum(s$flagged & s$decision == "split")))
  print(data.frame(node = s$node, split = s$split, decision = s$decision, AUC = sprintf("%.2f", s$auc),
                   median_left = .depth_fmt(s$median_lib_left), median_right = .depth_fmt(s$median_lib_right),
                   fold = sprintf("%.2f", s$fold), flag = ifelse(s$flagged, "*", ""), stringsAsFactors = FALSE),
        row.names = FALSE, right = FALSE)
  chk <- s[s$checked, , drop = FALSE]
  if (nrow(chk)) {
    cat("\nChecks of the flagged splits:\n")
    for (i in seq_len(nrow(chk))) {
      cat(sprintf("  node %d, %s (AUC %.2f; %s shallower, %.2f-fold):\n", chk$node[i], chk$split[i], chk$auc[i],
                  chk$shallower[i], chk$fold[i]))
      if (!is.na(chk$note[i])) cat(paste0("    ", strsplit(chk$note[i], "; ", fixed = TRUE)[[1]], "\n"), sep = "")
    }
  }
  cat(paste0("\nA flagged split between spots of one cell type with matching profiles, in a region where other\n",
             "cell types also have small libraries, follows technical variation; one whose depth difference\n",
             "follows tissue composition can be biological.\n"))
  invisible(x)
}

#' @rdname check_depth_splits
#' @method as.data.frame sigdots_depth_check
#' @export
as.data.frame.sigdots_depth_check <- function(x, ...) x$splits

# ---- helpers -----------------------------------------------------------------------------------

.depth_fmt <- function(x) {
  vapply(x, function(v) if (is.na(v)) "NA" else
    formatC(v, format = "f", digits = if (abs(v) < 10) 1L else 0L, big.mark = ","), character(1))
}

.depth_rbind <- function(lst) {
  out <- do.call(rbind, lst)
  rownames(out) <- NULL
  out
}

# Counts (genes x spots) as a sparse spots x genes matrix in the order `ids`.
.depth_counts <- function(counts, ids) {
  if (is.data.frame(counts)) counts <- as.matrix(counts)
  if (!(is.matrix(counts) || inherits(counts, "Matrix")))
    stop("`counts` must be a matrix: one row per gene, one column per spot.", call. = FALSE)
  n <- length(ids)
  if (!is.null(colnames(counts)) && all(ids %in% colnames(counts))) {
    counts <- counts[, match(ids, colnames(counts)), drop = FALSE]
  } else if (ncol(counts) != n) {
    stop(sprintf("`counts` has %d columns; there are %d spots.%s", ncol(counts), n,
                 if (nrow(counts) == n) " `counts` must have one row per gene and one column per spot: transpose it with t()." else ""),
         call. = FALSE)
  }
  if (is.null(rownames(counts))) rownames(counts) <- paste0("gene", seq_len(nrow(counts)))
  Matrix::t(methods::as(methods::as(methods::as(counts, "CsparseMatrix"), "generalMatrix"), "dMatrix"))
}

.depth_by_spot <- function(v, ids, what) {
  if (!is.null(names(v)) && all(ids %in% names(v))) return(v[match(ids, names(v))])
  if (length(v) != length(ids)) stop(sprintf("`%s` has length %d; there are %d spots.", what, length(v), length(ids)), call. = FALSE)
  v
}

.depth_lib_from_vector <- function(lib_size, ids) as.numeric(.depth_by_spot(lib_size, ids, "lib_size"))

.depth_check_lib <- function(lib) {
  if (any(!is.finite(lib)) || any(lib < 0)) stop("Library sizes must be finite and non-negative.", call. = FALSE)
  if (any(lib == 0)) warning(sprintf("%d spot(s) have library size 0.", sum(lib == 0)), call. = FALSE)
  invisible(lib)
}

.depth_is_integer_counts <- function(X) {
  v <- X@x[is.finite(X@x)]
  all(v >= 0) && all(abs(v - round(v)) < 1e-8)
}

.depth_pca <- function(x, k) {
  n <- nrow(x)
  p <- ncol(x)
  cm <- Matrix::colMeans(x)
  ss <- 0
  for (j in split(seq_len(p), ceiling(seq_len(p) / 512))) ss <- ss + sum(x[, j, drop = FALSE]^2)
  total_var <- (ss - n * sum(cm^2)) / (n - 1)
  if (k < min(n, p) / 2) {
    pr <- irlba::prcomp_irlba(x, n = k, center = TRUE, scale. = FALSE)
  } else {
    pr <- stats::prcomp(as.matrix(x), center = TRUE, scale. = FALSE, rank. = k)
  }
  list(scores = pr$x[, seq_len(k), drop = FALSE], var_explained = pr$sdev[seq_len(k)]^2 / total_var)
}

# P(a > b) + P(a = b) / 2, from ranks (Mann-Whitney).
.depth_auc <- function(a, b) {
  na <- length(a)
  nb <- length(b)
  if (na == 0L || nb == 0L) return(NA_real_)
  r <- rank(c(a, b))
  (sum(r[seq_len(na)]) - na * (na + 1) / 2) / (na * nb)
}

.depth_natural_order <- function(x) {
  num <- suppressWarnings(as.numeric(sub("^\\D*(\\d+).*$", "\\1", x)))
  order(sub("\\d.*$", "", x), num, x)
}

.depth_majority <- function(x) {
  tb <- sort(table(x, useNA = "no"), decreasing = TRUE)
  if (!length(tb)) return(list(type = NA_character_, share = NA_real_))
  list(type = names(tb)[1], share = as.numeric(tb[1]) / length(x))
}

# Pearson correlation of the log(1 + CPM) pseudobulk profiles of spot sets a and b.
.depth_pseudobulk_cor <- function(X, a, b, min_cpm) {
  if (!length(a) || !length(b)) return(c(r = NA_real_, n_genes = 0))
  G <- Matrix::sparseMatrix(i = c(a, b), j = rep(1:2, c(length(a), length(b))), x = 1, dims = c(nrow(X), 2L))
  pb <- as.matrix(Matrix::crossprod(G, X))
  tot <- rowSums(pb)
  if (any(tot <= 0)) return(c(r = NA_real_, n_genes = 0))
  cpm <- 1e6 * pb / tot
  keep <- colMeans(cpm) >= min_cpm
  if (sum(keep) < 3L) return(c(r = NA_real_, n_genes = sum(keep)))
  c(r = stats::cor(log1p(cpm[1, keep]), log1p(cpm[2, keep])), n_genes = sum(keep))
}

# Spots outside a split near each of its sides, and their library sizes within each outside domain.
.depth_regional <- function(coords, node_spots, shallow, outside, lib, loglib, spot_domain, dom_pos, dom_names,
                            n_neighbors, side_fraction, max_neighbor_dist, min_spots) {
  empty <- list(n_near_shallow = 0L, n_near_deep = 0L, median_near_shallow = NA_real_, median_near_deep = NA_real_,
                auc = NA_real_, domains_lower = NA_character_, per_domain = NULL)
  if (!length(outside)) return(empty)
  k <- min(as.integer(n_neighbors), length(node_spots))
  nn <- RANN::nn2(data = coords[node_spots, , drop = FALSE], query = coords[outside, , drop = FALSE], k = k)
  on_shallow <- node_spots %in% shallow
  frac <- rowMeans(matrix(on_shallow[as.vector(nn$nn.idx)], nrow = nrow(nn$nn.idx)))
  near <- nn$nn.dists[, 1] <= max_neighbor_dist
  ns <- outside[near & frac > side_fraction]
  nd <- outside[near & frac < 1 - side_fraction]
  if (!length(ns) && !length(nd)) return(empty)

  doms <- unique(spot_domain[c(ns, nd)])
  doms <- doms[order(dom_pos[match(doms, dom_names)])]
  per <- do.call(rbind, lapply(doms, function(d) {
    s <- ns[spot_domain[ns] == d]
    e <- nd[spot_domain[nd] == d]
    compared <- length(s) >= min_spots && length(e) >= min_spots
    data.frame(domain = d,
               n_near_shallow = length(s), median_near_shallow = if (length(s)) stats::median(lib[s]) else NA_real_,
               n_near_deep = length(e), median_near_deep = if (length(e)) stats::median(lib[e]) else NA_real_,
               compared = compared,
               auc_deep_gt_shallow = if (compared) .depth_auc(loglib[e], loglib[s]) else NA_real_,
               stringsAsFactors = FALSE)
  }))
  per$lower_near_shallow <- ifelse(per$compared, per$median_near_shallow < per$median_near_deep, NA)
  # within-domain AUC over the compared domains, weighted by their numbers of pairs
  w <- ifelse(per$compared, as.numeric(per$n_near_shallow) * per$n_near_deep, 0)
  list(n_near_shallow = length(ns), n_near_deep = length(nd),
       median_near_shallow = if (length(ns)) stats::median(lib[ns]) else NA_real_,
       median_near_deep = if (length(nd)) stats::median(lib[nd]) else NA_real_,
       auc = if (sum(w) > 0) sum(w * per$auc_deep_gt_shallow, na.rm = TRUE) / sum(w) else NA_real_,
       domains_lower = sprintf("%d/%d", sum(per$lower_near_shallow, na.rm = TRUE), sum(per$compared)),
       per_domain = per)
}

# Thin each row (spot) of a dgCMatrix binomially to a target total.
.depth_thin_rows <- function(M, target) {
  s <- Matrix::rowSums(M)
  p <- ifelse(s > 0, pmin(1, target / s), 1)
  M@x <- as.numeric(stats::rbinom(length(M@x), M@x, p[M@i + 1L]))
  Matrix::drop0(M)
}

.depth_lognorm_means <- function(M, genes) {
  s <- Matrix::rowSums(M)
  s[s == 0] <- 1
  as.numeric(Matrix::colMeans(log1p(Matrix::Diagonal(x = 1e4 / s) %*% M[, genes, drop = FALSE])))
}

# Thin the deeper spots to the library sizes of the shallower spots and recompare the markers'
# mean log-normalized expression.
.depth_thin_check <- function(X, shallow, deep, markers) {
  genes <- intersect(markers, colnames(X))
  if (length(genes) < length(markers))
    warning("Markers not among the genes of `counts`: ", paste(setdiff(markers, colnames(X)), collapse = ", "),
            call. = FALSE)
  if (!length(genes) || !length(shallow) || !length(deep)) return(NULL)
  Ms <- X[shallow, , drop = FALSE]
  Md <- X[deep, , drop = FALSE]
  lib_s <- Matrix::rowSums(Ms)
  Mt <- .depth_thin_rows(Md, lib_s[sample.int(length(lib_s), nrow(Md), replace = TRUE)])
  m_s <- .depth_lognorm_means(Ms, genes)
  m_d <- .depth_lognorm_means(Md, genes)
  m_t <- .depth_lognorm_means(Mt, genes)
  gap <- m_d - m_s
  out <- data.frame(gene = genes, mean_shallow = m_s, mean_deep = m_d, mean_deep_thinned = m_t,
                    # per marker; NA when the sides differ by less than 0.1 (the ratio is unstable)
                    gap_closed = ifelse(abs(gap) >= 0.1, (m_d - m_t) / gap, NA_real_),
                    median_lib_shallow = stats::median(lib_s), median_lib_deep = stats::median(Matrix::rowSums(Md)),
                    median_lib_deep_thinned = stats::median(Matrix::rowSums(Mt)), stringsAsFactors = FALSE)
  # least-squares share of the marker differences that thinning removes
  attr(out, "gap_closed") <- if (sum(gap^2) > 0) sum(gap * (m_d - m_t)) / sum(gap^2) else NA_real_
  out
}
