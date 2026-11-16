#' ascent: Multi-Layer Characterization of Functional Community Restructuring
#'
#' @description
#' \code{ascent} implements the ASC-CFD framework (Assemblage Shift
#' Characterization - Community Functional Dynamics). It splits the change in
#' the functional structure of a community into three layers measured in a
#' functional space (a PCoA of Gower distances between species traits):
#' position (shift of the community centroid), dispersion (FDis) and volume
#' (FRic). Each layer is tested against two null models: A (sampling) and
#' B (traits, stratified by abundance).
#'
#' @section Workflow:
#' \enumerate{
#'   \item \code{\link{assess_functional_space}}: check the quality of the
#'     functional space built from the traits.
#'   \item \code{\link{asc_paired}} (a reference state against a later state,
#'     per site) or \code{\link{asc_pairwise}} (all pairs of communities):
#'     measure the three layers.
#'   \item \code{\link{asc_null}}: test each layer against null models A and B
#'     (one global test for \code{asc_pairwise()} objects).
#'   \item \code{\link{asc_transitions}}: which species moved the community,
#'     and how much of the shift comes from shared, gained or lost species.
#'   \item \code{\link{asc_entities}}: group species with similar traits, to
#'     tell a reorganisation of functional groups from replacement among
#'     similar species.
#' }
#' \code{\link{asc_baseline}} gives the absolute metrics of each community.
#' \code{summary()} and \code{plot()} work on every result.
#'
#' Start with the tutorial: \code{vignette("ascent_tutorial", package = "ascent")}.
#' The data set \code{\link{birds_sim}} is used in the tutorial and examples.
#'
#' @keywords internal
"_PACKAGE"
