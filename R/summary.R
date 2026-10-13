#' Summary for Paired Functional Centroid Displacement
#'
#' @description
#' Provides a concise, multi-layer overview of the paired ASC-CFD analysis,
#' including null models and top functional drivers.
#'
#' @param object An object of class \code{ascfcd}.
#' @param ... Further arguments passed to or from other methods.
#'
#' @return Invisibly returns a data frame with the displacement metrics.
#' @export
summary.ascfcd <- function(object, ...) {
  cat("==================================================\n")
  cat(" ASC-CFD: Multidimensional Functional Restructuring \n")
  cat("==================================================\n\n")

  cat(sprintf("Number of Contrasts: %d\n", length(object$rDelta_C)))
  cat(sprintf("Functional Dimensionality (k): %d (Explaining %.1f%% of variance)\n",
              object$k_retained, object$var_retained * 100))
  cat(sprintf("PCoA Quality: %.1f%%\n", object$quality * 100))

  df_dist <- data.frame(
    Contrast = names(object$rDelta_C),
    Layer1_rDeltaC = round(object$rDelta_C, 2),
    Layer2_DeltaFDis = round(sapply(object$site_results, function(x) x$Delta_FDis), 4),
    Layer3_DeltaFRic = round(sapply(object$site_results, function(x) x$Delta_FRic), 4)
  )

  cat("\n--- Functional Shift Overview ---\n")
  print(df_dist, row.names = FALSE)
  cat("\n")

  if (!is.null(object$null_models)) {
    cat("--- Null Models (D: sampling | C: traits, stratified) ---\n")
    print(.read_null_tests(object$null_models, global = FALSE), row.names = FALSE)
    cat("\n")
    .null_reading_guide(global = FALSE)
  } else {
    cat("Null models not evaluated. Run asc_null() to test each layer against sampling (D) and traits (C).\n\n")
  }

  # TOP 5 DRIVERS (Leverage Preview)
  cat("--- Top Functional Drivers (Leverage, midpoint reference) ---\n")
  trans <- asc_transitions(object)
  df_drivers <- data.frame(Contrast = character(), Top_5_Drivers = character(), stringsAsFactors = FALSE)

  for(s in names(trans)) {
    top5 <- utils::head(trans[[s]]$species_leverage, 5)
    drivers_str <- paste(sprintf("%s (%+.2f)", top5$Species, top5$Leverage), collapse = ", ")
    df_drivers <- rbind(df_drivers, data.frame(Contrast = s, Top_5_Drivers = drivers_str))
  }
  print(df_drivers, row.names = FALSE)
  cat("\n")

  invisible(df_dist)
}


#' Summary for Pairwise Functional Spatial Divergence
#'
#' @description
#' Provides a comprehensive overview of the spatial network ASC-CFD analysis.
#'
#' @param object An object of class \code{ascfcd_pw}.
#' @param ... Further arguments passed to or from other methods.
#'
#' @return Invisibly returns the pairwise results data frame.
#' @export
summary.ascfcd_pw <- function(object, ...) {
  cat("==================================================\n")
  cat(" ASC-CFD: Pairwise Spatial Functional Network \n")
  cat("==================================================\n\n")

  n_com <- nrow(object$cwm_global)
  n_pairs <- nrow(object$pairwise_results)

  cat(sprintf("Communities Analyzed: %d | Spatial Contrasts: %d\n", n_com, n_pairs))
  cat(sprintf("Functional Dimensionality (k): %d (Explaining %.1f%% of variance)\n",
              object$k_retained, object$var_retained * 100))
  cat(sprintf("PCoA Quality: %.1f%%\n\n", object$quality * 100))

  cat("--- Global Divergence Summary ---\n")
  rdelta <- object$pairwise_results$rDelta_C_pct
  fdis_shifts <- object$pairwise_results$Delta_FDis
  fric_shifts <- object$pairwise_results$Delta_FRic

  cat(sprintf(" Mean Position Shift (rDelta_C): %6.2f%%\n", mean(rdelta, na.rm = TRUE)))
  cat(sprintf(" Mean Dispersion Shift (Delta_FDis): %6.4f\n", mean(fdis_shifts, na.rm = TRUE)))
  cat(sprintf(" Mean Volume Shift (Delta_FRic): %s\n\n",
              if(all(is.na(fric_shifts))) "NA" else sprintf("%6.4f", mean(fric_shifts, na.rm = TRUE))))

  if (!is.null(object$null_models)) {
    cat("--- Global Test Over All Communities (D: sampling | C: traits, stratified) ---\n")
    print(.read_null_tests(object$null_models, global = TRUE), row.names = FALSE)
    cat("\n")
    if (!is.null(object$site_contribution)) {
      cat("--- Distance of Each Community to the Common Centroid ---\n")
      sc <- object$site_contribution[order(-object$site_contribution$Distance_to_common_centroid), ]
      sc[, -1] <- round(sc[, -1], 4)
      print(utils::head(sc, 10), row.names = FALSE)
      cat("\n")
    }
    .null_reading_guide(global = TRUE)
  }

  # TOP 5 DRIVERS ESPACIALES (Leverage Preview)
  cat("--- Top Functional Drivers (Leverage, midpoint reference - Head) ---\n")
  trans <- asc_transitions(object)
  df_drivers <- data.frame(Contrast = character(), Top_5_Drivers = character(), stringsAsFactors = FALSE)

  for(s in names(trans)) {
    top5 <- utils::head(trans[[s]]$species_leverage, 5)
    drivers_str <- paste(sprintf("%s (%+.2f)", top5$Species, top5$Leverage), collapse = ", ")
    df_drivers <- rbind(df_drivers, data.frame(Contrast = s, Top_5_Drivers = drivers_str))
  }
  print(utils::head(df_drivers, 5), row.names = FALSE)
  cat("\n")

  invisible(object$pairwise_results)
}


#' Summary for Baseline Functional Entities
#'
#' @description
#' Provides an overview of the baseline functional topology of the evaluated entities.
#'
#' @param object An object of class \code{ascfcd_base}.
#' @param ... Further arguments passed to or from other methods.
#'
#' @return Invisibly returns the entities results data frame.
#' @export
summary.ascfcd_base <- function(object, ...) {
  cat("==================================================\n")
  cat(" ASC-CFD: Baseline Functional Topology \n")
  cat("==================================================\n\n")

  cat(sprintf("Entities Analyzed: %d\n", nrow(object$entities_results)))
  cat(sprintf("Functional Dimensionality (k): %d (Explaining %.1f%% of variance)\n",
              object$k_retained, object$var_retained * 100))
  cat(sprintf("PCoA Quality: %.1f%%\n\n", object$quality * 100))

  cat("--- Absolute Entity Metrics ---\n")

  # Redondeo para limpieza visual en consola
  print_df <- object$entities_results
  num_cols <- sapply(print_df, is.numeric)
  print_df[, num_cols] <- round(print_df[, num_cols], 4)

  print(print_df, row.names = FALSE)
  cat("\n")

  invisible(object$entities_results)
}

#' Summary for Functional Entities Classification
#'
#' @description
#' Provides an overview of the species clustering into functional entities.
#'
#' @param object An object of class \code{ascfcd_entities}.
#' @param ... Further arguments passed to or from other methods.
#'
#' @return Invisibly returns the classification data frame.
#' @export
summary.ascfcd_entities <- function(object, ...) {
  cat("==================================================\n")
  cat(" ASC-CFD: Functional Entities Classification \n")
  cat("==================================================\n\n")

  df <- object$entity_classification
  cat(sprintf("Total Species: %d | Functional Entities: %d\n", nrow(df), length(unique(df$Entity_ID))))
  cat(sprintf("Distance Metric: %s | Clustering Method: %s\n",
              tools::toTitleCase(object$metric), object$method))
  if (!is.null(object$suggestions)) {
    cat(sprintf("Suggested k -> silhouette: %d (max. mean silhouette %.2f) | Mojena: %d | gap: %d\n",
                object$suggestions[["silhouette"]], object$silhouette_max,
                object$suggestions[["mojena"]], object$suggestions[["gap"]]))
    cat("Silhouette guide: > 0.5 clear groups; 0.25-0.5 weak; < 0.25 no clear groups. Gap = 1: no natural groups.\n")
  }
  cat("\n--- Species per Entity ---\n")
  print(table(df$Entity_ID))
  cat("\n--- Classification Preview (Head) ---\n")
  print(utils::head(df, 5), row.names = FALSE)
  cat("\n")

  invisible(df)
}

#' Summary for Functional Transitions
#'
#' @description
#' For each contrast, shows the species with the largest leverage, the
#' partition of the centroid displacement among shared, gained and lost
#' species (with its range across reference points) and, if entities were
#' given, the split between and within entities.
#'
#' @param object An object of class \code{ascfcd_transitions}.
#' @param n_sp Integer. Number of top species to display per contrast. Default is 5.
#' @param ... Further arguments passed to or from other methods.
#'
#' @return Invisibly returns the object.
#' @export
summary.ascfcd_transitions <- function(object, n_sp = 5, ...) {
  cat("==================================================\n")
  cat(" ASC-CFD: Functional Transitions \n")
  cat("==================================================\n\n")
  cat(sprintf("Contrasts Analyzed: %d\n\n", length(object)))

  for (s in names(object)) {
    o <- object[[s]]
    cat(sprintf("--- %s (shift = %.4f, reference point: %s) ---\n", s, o$shift, o$ref))
    df <- utils::head(o$species_leverage, n_sp)
    num_cols <- vapply(df, is.numeric, logical(1))
    df[, num_cols] <- round(df[, num_cols], 4)
    print(df, row.names = FALSE)
    cat("Partition of the shift:\n")
    pt <- o$partition
    pt[, -1] <- round(pt[, -1], 3)
    print(pt, row.names = FALSE)
    if (!is.null(o$entities)) {
      cat(sprintf("Entities: between = %.4f | within = %.4f | within fraction = %.2f\n",
                  o$entities[["Between"]], o$entities[["Within"]], o$entities[["Within_fraction"]]))
    }
    cat("\n")
  }
  cat("A wide Min-Max range across reference points means the partition depends on the reference: interpret with caution.\n\n")
  invisible(object)
}

# ==============================================================================
# READING OF NULL MODEL TESTS (internal)
# ==============================================================================
#' @noRd
.read_null_tests <- function(tab, global = FALSE, alpha = 0.05) {
  isD <- grepl("^D", tab$Test)
  if (global) {
    p_used <- tab$P_upper
    reading <- ifelse(!isD & !is.na(tab$P_lower) & tab$P_lower <= alpha,
                      "less variation than expected from traits (compensation)",
               ifelse(is.na(p_used) | p_used > alpha, "no evidence",
               ifelse(isD, "more variation than sampling", "variation organised by traits")))
  } else {
    pos <- tab$Layer == "Position"
    p_used <- ifelse(pos, tab$P_upper, tab$P_two)
    reading <- ifelse(pos & !isD & !is.na(tab$P_lower) & tab$P_lower <= alpha,
                      "smaller than expected from traits (compensation)",
               ifelse(is.na(p_used) | p_used > alpha, "no evidence",
               ifelse(isD, ifelse(pos, "larger than sampling",
                                  ifelse(tab$SES > 0, "increase beyond sampling", "decrease beyond sampling")),
                      ifelse(pos, "directed by traits",
                             ifelse(tab$SES > 0, "increase linked to traits", "decrease linked to traits")))))
  }
  data.frame(Contrast = tab$Contrast, Test = tab$Test, Layer = tab$Layer,
             Observed = signif(tab$Observed, 4), SES = round(tab$SES, 2),
             P = signif(p_used, 3), P_lower = signif(tab$P_lower, 3), Reading = reading,
             stringsAsFactors = FALSE)
}

#' @noRd
.null_reading_guide <- function(global = FALSE) {
  if (global) {
    cat("P = upper tail. C lower tail (P_lower) <= 0.05: less variation among communities than\n",
        "expected from the traits (compensation among communities).\n\n", sep = "")
  } else {
    cat("Position: P = upper tail (C lower tail = compensation). Dispersion, volume: P = two-tailed.\n",
        "Guide: D no -> no evidence of change beyond sampling | D yes + C upper -> directed by traits |\n",
        "D yes + C no -> real change without detectable trait structure | many within-entity shifts\n",
        "(asc_transitions) with D_entities no -> replacement among similar species.\n",
        "C is slightly liberal for dispersion and for individuals captured in groups: treat P close to 0.05 with caution.\n\n",
        sep = "")
  }
  invisible(NULL)
}
