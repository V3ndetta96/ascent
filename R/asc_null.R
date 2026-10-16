#' Null Models for Multi-Layer Functional Shifts
#'
#' @description
#' Tests each ASC-CFD layer (position, dispersion, volume) against two
#' complementary null models, and dispatches on the class of \code{x}:
#' \itemize{
#'   \item objects from \code{\link{asc_paired}} get one set of tests per
#'     contrast (reference vs comparison);
#'   \item objects from \code{\link{asc_pairwise}} get a single
#'     \strong{global test} over all communities at once (no p-value per pair).
#' }
#' The letters differ from version 0.1.x: A is now the sampling null model and
#' B the stratified trait null model. The 0.1.x models (Curveball, SAD
#' reshuffle and trait shuffle), written A0, B0 and C0 since 0.2.0, were removed.
#'
#' @section Null model A (sampling):
#' H0: the communities are samples of the same community. Individuals are
#' pooled and reassigned at random keeping sample sizes. When both states of
#' a contrast have replicates, whole replicates are permuted instead (A by
#' samples), which accounts for variation among replicates (individuals that
#' are captured in groups inflate A by individuals). A needs \strong{counts of
#' individuals}; with relative abundances it is skipped with a warning.
#'
#' @section Null model B (traits, stratified):
#' H0: the shift does not depend on which traits the species have. Abundances
#' are kept and species coordinates are permuted only among species of similar
#' abundance (groups of \code{stratum_size} species ranked by mean abundance).
#' Stratification removes the bias of unrestricted trait permutation in
#' empirical trait spaces. Upper tail: the shift is directed by traits.
#' Lower tail: the shift is smaller than expected from the traits
#' (compensation). B has low power for compensation between similar species:
#' use \code{entities} for that. In the validation, B was slightly liberal for
#' dispersion (6.5\% false positives at alpha = 0.05) and when individuals are
#' captured in groups (7.2\%); interpret p-values close to 0.05 with caution.
#' \code{stratum_size = Inf} gives the unstratified permutation among the
#' species present, which was biased in empirical trait spaces and is not
#' recommended.
#'
#' @section Entities:
#' With \code{entities} (from \code{\link{asc_entities}} or a named vector
#' assigning each species to an entity), A is repeated on counts summed by
#' entity. "A significant for species but not for entities", together with a
#' large fraction of the shift occurring within entities
#' (\code{\link{asc_transitions}}), indicates replacement among functionally
#' similar species (redundancy or compensation).
#'
#' @section Global test (pairwise objects):
#' Statistics: mean distance of the community centroids to their common
#' centroid (position), and the standard deviation among communities of FDis
#' (dispersion) and FRic (volume). A global reassigns individuals among
#' communities; B global applies one stratified trait permutation to all
#' communities. Upper tail of A: communities differ more than samples of one
#' community. Upper tail of B: the variation is organised by traits. Lower
#' tail of B: less variation than expected from the traits (compensation among
#' communities). The distance of each community to the common centroid is
#' returned as a descriptive contribution.
#'
#' @param x An object of class \code{ascfcd} (from \code{asc_paired}) or
#'   \code{ascfcd_pw} (from \code{asc_pairwise}).
#' @param n_perm Integer. Number of permutations. Default is 999.
#' @param seed Integer or \code{NULL}. If given, results are reproducible and
#'   the user's random number stream is left unchanged.
#' @param stratum_size Integer. Number of species per abundance stratum in
#'   null model B. Default 5 (the validated value). Strata group species of
#'   similar abundance; larger values approach the unstratified permutation.
#' @param entities Optional. An object from \code{\link{asc_entities}} or a
#'   named vector (names = species) giving each species' entity.
#'
#' @return The input object with \code{null_models} appended: a data frame
#'   with one row per contrast, test and layer, and columns \code{Contrast},
#'   \code{Test}, \code{Layer}, \code{Observed}, \code{Null_mean},
#'   \code{Null_sd}, \code{SES}, \code{P_upper}, \code{P_lower} and
#'   \code{P_two} (two-tailed, centred on the null mean). P-values are
#'   \eqn{(b + 1)/(n + 1)} and are not rounded. For pairwise objects,
#'   \code{site_contribution} is also appended. \code{null_settings} records
#'   the options used. Use \code{summary()} for a reading of each test.
#'
#' @references
#' Gower, J. C. (1971). A general coefficient of similarity and some of its
#' properties. Biometrics, 27, 857-871.
#'
#' @examples
#' \donttest{
#' # Paired contrasts (see ?birds_sim): five surveys per state at each site
#' res <- asc_paired(birds_sim$traits, birds_sim$counts,
#'                   sites = birds_sim$samples$site,
#'                   time = birds_sim$samples$time, ref_time = "Before")
#' res <- asc_null(res, n_perm = 99, seed = 1)
#'
#' # The Reading column interprets each test. At "Logged", A (sampling) and
#' # B (traits) detect the shift in position: the change is real and directed
#' # by the species' traits. At "Control" there is no evidence of change.
#' summary(res)
#'
#' # The full table (one row per contrast, test and layer)
#' res$null_models[res$null_models$Layer == "Position", ]
#'
#' # Many communities: one global test per layer instead of one p per pair
#' pw <- asc_pairwise(birds_sim$traits, birds_sim$landscape)
#' pw <- asc_null(pw, n_perm = 99, seed = 1)
#' summary(pw)
#' }
#'
#' @export
asc_null <- function(x, n_perm = 999, seed = NULL, stratum_size = 5, entities = NULL) {

  if (!inherits(x, c("ascfcd", "ascfcd_pw"))) {
    stop("Input object must be of class 'ascfcd' or 'ascfcd_pw'.")
  }
  n_perm <- as.integer(n_perm)
  if (length(n_perm) != 1L || is.na(n_perm) || n_perm < 9L) stop("'n_perm' must be an integer >= 9.")
  if (!is.numeric(stratum_size) || length(stratum_size) != 1L || stratum_size < 2) {
    stop("'stratum_size' must be a number >= 2 (or Inf).")
  }

  if (!is.null(seed)) {
    return(withr::with_seed(seed, .asc_null_run(x, n_perm, stratum_size, entities, seed)))
  }
  .asc_null_run(x, n_perm, stratum_size, entities, seed)
}

# ------------------------------------------------------------------------------
# Dispatcher (internal)
# ------------------------------------------------------------------------------
.asc_null_run <- function(x, n_perm, stratum_size, entities, seed) {
  F_mat <- x$F_space
  counts <- x$counts
  ent <- .entity_vector(entities, rownames(F_mat))

  if (is.null(counts)) {
    warning("The object has no counts of individuals (abundances are not whole numbers): ",
            "null model A is skipped and only B is evaluated.")
  }

  if (inherits(x, "ascfcd_pw")) {
    if (!is.null(ent)) message("Entities are not used in the global test; they are ignored.")
    X_use <- if (!is.null(counts)) counts else x$original_abund
    tests <- list()
    if (!is.null(counts)) tests$A <- .null_A_global(counts, F_mat, n_perm)
    tests$B <- .null_B_global(X_use, F_mat, n_perm, stratum_size)
    out <- do.call(rbind, tests)
    out <- cbind(Contrast = "Global", out, stringsAsFactors = FALSE)
    rownames(out) <- NULL
    x$null_models <- out
    x$site_contribution <- .site_contribution(X_use, F_mat)
  } else {
    res <- lapply(unique(x$sites), function(s) {
      i_r <- which(x$sites == s & x$time == x$ref_time)
      i_c <- which(x$sites == s & x$time != x$ref_time)
      if (!length(i_r) || !length(i_c) || is.null(x$p_ref[[s]])) return(NULL)
      replicates <- length(i_r) > 1 && length(i_c) > 1
      parts <- list()
      if (!is.null(counts)) {
        R_mat <- counts[i_r, , drop = FALSE]; C_mat <- counts[i_c, , drop = FALSE]
        parts$A <- if (replicates) .null_A_samples(R_mat, C_mat, F_mat, n_perm)
                   else .null_A_individuals(colSums(R_mat), colSums(C_mat), F_mat, n_perm)
      }
      p_r <- as.numeric(x$p_ref[[s]]); p_c <- as.numeric(x$p_comp[[s]])
      parts$B <- .null_B(p_r, p_c, F_mat, n_perm, stratum_size)
      if (!is.null(ent) && !is.null(counts)) {
        parts$E <- if (replicates) .null_A_samples_entities(R_mat, C_mat, F_mat, ent, n_perm)
                   else .null_A_entities(colSums(R_mat), colSums(C_mat), F_mat, ent, n_perm)
      }
      cbind(Contrast = s, do.call(rbind, parts), stringsAsFactors = FALSE)
    })
    out <- do.call(rbind, res[!vapply(res, is.null, logical(1))])
    rownames(out) <- NULL
    x$null_models <- out
  }
  x$null_settings <- list(n_perm = n_perm, stratum_size = stratum_size, seed = seed,
                          n_entities = if (is.null(ent)) NULL else length(unique(ent)))
  x
}

# ------------------------------------------------------------------------------
# Layers and evaluation (internal)
# ------------------------------------------------------------------------------
.layers <- function(p_r, p_c, F_mat) {
  p_r <- p_r / sum(p_r); p_c <- p_c / sum(p_c)
  v <- as.numeric((p_c - p_r) %*% F_mat)
  tr <- .calc_core_topology(p_r, F_mat)
  tc <- .calc_core_topology(p_c, F_mat)
  c(pos = sqrt(sum(v^2)), fdis = tc$FDis - tr$FDis, fric = tc$FRic - tr$FRic)
}

.eval_null <- function(obs, null_dist) {
  null_dist <- null_dist[is.finite(null_dist)]
  n <- length(null_dist)
  empty <- c(Observed = obs, Null_mean = NA, Null_sd = NA, SES = NA,
             P_upper = NA, P_lower = NA, P_two = NA)
  if (!is.finite(obs) || n < 2) return(empty)
  m <- mean(null_dist); s <- stats::sd(null_dist)
  if (s < 1e-12) { empty[c("Null_mean", "Null_sd", "SES")] <- c(m, s, NaN); return(empty) }
  c(Observed = obs, Null_mean = m, Null_sd = s, SES = (obs - m) / s,
    P_upper = (sum(null_dist >= obs) + 1) / (n + 1),
    P_lower = (sum(null_dist <= obs) + 1) / (n + 1),
    P_two   = (sum(abs(null_dist - m) >= abs(obs - m)) + 1) / (n + 1))
}

.LAYER_NAMES <- c(pos = "Position", fdis = "Dispersion", fric = "Volume")

.layer_table <- function(obs, null_mat, test) {
  do.call(rbind, lapply(c("pos", "fdis", "fric"), function(k) {
    e <- .eval_null(obs[[k]], null_mat[, k])
    data.frame(Test = test, Layer = .LAYER_NAMES[[k]], t(e), row.names = NULL,
               stringsAsFactors = FALSE)
  }))
}

# ------------------------------------------------------------------------------
# Null model A (internal)
# ------------------------------------------------------------------------------
.null_A_individuals <- function(x_r, x_c, F_mat, n_perm, test = "A_individuals") {
  S <- length(x_r); tot <- x_r + x_c
  lab <- rep.int(seq_len(S), tot); N <- length(lab); n_r <- sum(x_r)
  nul <- matrix(NA_real_, n_perm, 3, dimnames = list(NULL, c("pos", "fdis", "fric")))
  for (i in seq_len(n_perm)) {
    xr <- tabulate(lab[sample.int(N, n_r)], S)
    nul[i, ] <- .layers(xr, tot - xr, F_mat)
  }
  .layer_table(.layers(x_r, x_c, F_mat), nul, test)
}

.null_A_samples <- function(R_mat, C_mat, F_mat, n_perm, test = "A_samples") {
  rel <- function(M) M / rowSums(M)
  A <- rbind(rel(R_mat), rel(C_mat)); k_r <- nrow(R_mat); K <- nrow(A)
  avg <- function(idx) colMeans(A[idx, , drop = FALSE])
  obs <- .layers(avg(seq_len(k_r)), avg((k_r + 1):K), F_mat)
  n_comb <- choose(K, k_r)
  if (n_comb <= n_perm) {
    combs <- utils::combn(K, k_r, simplify = FALSE)
    combs <- combs[!vapply(combs, function(cc) identical(cc, seq_len(k_r)), logical(1))]
  } else {
    combs <- replicate(n_perm, sort(sample.int(K, k_r)), simplify = FALSE)
  }
  nul <- t(vapply(combs, function(cc) .layers(avg(cc), avg(setdiff(seq_len(K), cc)), F_mat),
                  numeric(3)))
  colnames(nul) <- c("pos", "fdis", "fric")
  .layer_table(obs, nul, test)
}

# ------------------------------------------------------------------------------
# Null model B, stratified (internal)
# ------------------------------------------------------------------------------
.abundance_strata <- function(p_mean, idx, stratum_size) {
  ord <- idx[order(p_mean[idx], decreasing = TRUE)]
  g <- ceiling(seq_along(ord) / stratum_size)
  # a last stratum with a single species is merged with the previous one
  if (length(g) > 1 && sum(g == max(g)) == 1) g[g == max(g)] <- max(g) - 1
  split(ord, g)
}

.null_B <- function(p_r, p_c, F_mat, n_perm, stratum_size, test = "B_stratified") {
  idx <- which(p_r > 0 | p_c > 0)
  strata <- .abundance_strata((p_r / sum(p_r) + p_c / sum(p_c)) / 2, idx, stratum_size)
  nul <- matrix(NA_real_, n_perm, 3, dimnames = list(NULL, c("pos", "fdis", "fric")))
  for (i in seq_len(n_perm)) {
    Fp <- F_mat
    for (gr in strata) if (length(gr) > 1) Fp[gr, ] <- F_mat[gr[sample.int(length(gr))], , drop = FALSE]
    nul[i, ] <- .layers(p_r, p_c, Fp)
  }
  .layer_table(.layers(p_r, p_c, F_mat), nul, test)
}

# ------------------------------------------------------------------------------
# Entities (internal)
# ------------------------------------------------------------------------------
.entity_vector <- function(entities, species) {
  if (is.null(entities)) return(NULL)
  if (inherits(entities, "ascfcd_entities")) entities <- entities$membership
  if (is.null(names(entities)) || !all(species %in% names(entities))) {
    stop("'entities' must assign an entity to every species (a named vector or an asc_entities() object).")
  }
  entities[species]
}

.aggregate_entities <- function(x, F_mat, group) {
  x_e <- tapply(x, group, sum)
  G <- rowsum(F_mat, group) / as.vector(table(group))
  list(x = as.numeric(x_e[rownames(G)]), G = G)
}

.null_A_entities <- function(x_r, x_c, F_mat, group, n_perm) {
  ar <- .aggregate_entities(x_r, F_mat, group); ac <- .aggregate_entities(x_c, F_mat, group)
  .null_A_individuals(ar$x, ac$x, ar$G, n_perm, test = "A_entities")
}

.null_A_samples_entities <- function(R_mat, C_mat, F_mat, group, n_perm) {
  agg <- function(M) t(rowsum(t(M), group))
  G <- rowsum(F_mat, group) / as.vector(table(group))
  Ra <- agg(R_mat)[, rownames(G), drop = FALSE]; Ca <- agg(C_mat)[, rownames(G), drop = FALSE]
  .null_A_samples(Ra, Ca, G, n_perm, test = "A_entities_samples")
}

# ------------------------------------------------------------------------------
# Global test for pairwise objects (internal)
# ------------------------------------------------------------------------------
.layers_global <- function(X, F_mat) {
  P <- X / rowSums(X)
  C <- P %*% F_mat
  Cbar <- colMeans(C)
  topo <- lapply(seq_len(nrow(P)), function(k) .calc_core_topology(P[k, ], F_mat))
  fdis <- vapply(topo, `[[`, numeric(1), "FDis"); fric <- vapply(topo, `[[`, numeric(1), "FRic")
  c(pos  = mean(sqrt(rowSums(sweep(C, 2, Cbar)^2))),
    fdis = stats::sd(fdis),
    fric = if (sum(is.finite(fric)) >= 2) stats::sd(fric, na.rm = TRUE) else NA_real_)
}

.site_contribution <- function(X, F_mat) {
  P <- X / rowSums(X); C <- P %*% F_mat; Cbar <- colMeans(C)
  d <- sqrt(rowSums(sweep(C, 2, Cbar)^2))
  data.frame(Community = rownames(X), Distance_to_common_centroid = d,
             Fraction = d / sum(d), row.names = NULL, stringsAsFactors = FALSE)
}

.null_A_global <- function(X, F_mat, n_perm) {
  S <- ncol(X); n_k <- rowSums(X); K <- nrow(X)
  lab <- rep.int(seq_len(S), colSums(X)); site <- rep.int(seq_len(K), n_k)
  nul <- matrix(NA_real_, n_perm, 3, dimnames = list(NULL, c("pos", "fdis", "fric")))
  for (i in seq_len(n_perm)) {
    Xp <- matrix(tabulate((site - 1L) * S + sample(lab), K * S), K, S, byrow = TRUE)
    nul[i, ] <- .layers_global(Xp, F_mat)
  }
  .layer_table(.layers_global(X, F_mat), nul, "A_global")
}

.null_B_global <- function(X, F_mat, n_perm, stratum_size) {
  present <- which(colSums(X) > 0)
  strata <- .abundance_strata(colMeans(X / rowSums(X)), present, stratum_size)
  nul <- matrix(NA_real_, n_perm, 3, dimnames = list(NULL, c("pos", "fdis", "fric")))
  for (i in seq_len(n_perm)) {
    Fp <- F_mat
    for (gr in strata) if (length(gr) > 1) Fp[gr, ] <- F_mat[gr[sample.int(length(gr))], , drop = FALSE]
    nul[i, ] <- .layers_global(X, Fp)
  }
  .layer_table(.layers_global(X, F_mat), nul, "B_global_stratified")
}
