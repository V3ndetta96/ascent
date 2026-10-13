# ==============================================================================
# data-raw/birds_sim.R — Simulated bird data used in the vignette and examples
# ==============================================================================
# Run from the package root:  source("data-raw/birds_sim.R")
# Creates data/birds_sim.rda.
#
# Design
#   * 24 species with four traits: body mass and beak length (continuous,
#     correlated), diet (insects / fruit / seeds) and forest dependence (yes/no).
#   * Paired design: two sites surveyed 5 times before and 5 times after an
#     event. At "Logged", forest-dependent and fruit-eating species decline and
#     small open-habitat species increase (directed change). At "Control",
#     nothing changes (only sampling variation).
#   * Landscape: 5 communities along a gradient from primary forest to
#     farmland, one survey each.
#   Counts are Poisson draws around expected abundances, so they include
#   realistic sampling noise.
# ==============================================================================

set.seed(2069)   # seed chosen so that the functional space has quality >= 0.8
S <- 24
sp <- sprintf("Bird_%02d", seq_len(S))

mass <- round(exp(stats::rnorm(S, log(60), 0.9)), 1)
beak <- round(3 * mass^0.45 * exp(stats::rnorm(S, 0, 0.15)), 1)
diet <- factor(sample(c("insects", "fruit", "seeds"), S, replace = TRUE, prob = c(0.45, 0.30, 0.25)),
               levels = c("insects", "fruit", "seeds"))
forest <- factor(ifelse(stats::runif(S) < 0.55, "yes", "no"), levels = c("no", "yes"))
traits <- data.frame(Body_Mass = mass, Beak_Length = beak, Diet = diet, Forest_Dep = forest,
                     row.names = sp)

set.seed(1)   # counts: seed for the abundances and Poisson draws

# Expected abundances in the reference state (lognormal species abundance distribution)
base <- exp(stats::rnorm(S, log(8), 1.0))

# Response to logging: decline of forest-dependent and fruit-eating species,
# increase of small species of open habitats
z <- as.numeric(scale(log(mass)))
resp <- exp(-1.8 * (forest == "yes") - 0.6 * (diet == "fruit") + 0.5 * (forest == "no") * (z < 0))

draw <- function(lambda, n) {
  m <- matrix(stats::rpois(n * S, rep(lambda, each = n)), n, S)
  colnames(m) <- sp
  m
}
n_rep <- 5
counts <- rbind(
  draw(base, n_rep),                 # Logged, before
  draw(base * resp, n_rep),          # Logged, after
  draw(base, n_rep),                 # Control, before
  draw(base, n_rep)                  # Control, after
)
samples <- data.frame(
  id   = c(paste0("Logged_B", 1:n_rep), paste0("Logged_A", 1:n_rep),
           paste0("Control_B", 1:n_rep), paste0("Control_A", 1:n_rep)),
  site = rep(c("Logged", "Control"), each = 2 * n_rep),
  time = rep(rep(c("Before", "After"), each = n_rep), 2),
  stringsAsFactors = FALSE
)
rownames(counts) <- samples$id

# Landscape gradient: response increases from primary forest to farmland
grad <- c(Primary = 0, Old_secondary = 0.25, Young_secondary = 0.5, Agroforest = 0.75, Farmland = 1)
landscape <- t(vapply(grad, function(g) stats::rpois(S, base * resp^(1.5 * g)), numeric(S)))
colnames(landscape) <- sp
storage.mode(counts) <- "integer"
storage.mode(landscape) <- "integer"

birds_sim <- list(traits = traits, counts = counts, samples = samples, landscape = landscape)

dir.create("data", showWarnings = FALSE)
save(birds_sim, file = file.path("data", "birds_sim.rda"), version = 2, compress = "bzip2")
