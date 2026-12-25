# SPDX-License-Identifier: AGPL-3.0-only
# Data generators for the global GOF simulation study.

generate_null <- function(n) {
  matrix(rnorm(2L * n), ncol = 2L)
}

generate_location <- function(n, delta) {
  X <- generate_null(n)
  X[, 1L] <- X[, 1L] + delta
  X
}

generate_correlation <- function(n, rho) {
  z1 <- rnorm(n)
  z2 <- rnorm(n)
  cbind(z1, rho * z1 + sqrt(1 - rho^2) * z2)
}

generate_heavy_tail <- function(n, nu) {
  Z <- generate_null(n)
  radial_scale <- sqrt(rchisq(n, df = nu) / nu)
  X <- Z / radial_scale
  X * sqrt((nu - 2) / nu)
}

generate_multimodal <- function(n, a) {
  component <- sample(c(-1, 1), n, replace = TRUE)
  cbind(
    component * a + rnorm(n, sd = sqrt(1 - a^2)),
    rnorm(n)
  )
}

generate_dataset <- function(alternative, n, effect) {
  switch(
    alternative,
    null = generate_null(n),
    location = generate_location(n, effect),
    correlation = generate_correlation(n, effect),
    heavy_tail = generate_heavy_tail(n, effect),
    multimodality = generate_multimodal(n, effect),
    stop("Unknown alternative: ", alternative)
  )
}

simulation_grid <- function() {
  rbind(
    data.frame(alternative = "null", effect = 0, effect_label = "Gaussian"),
    data.frame(alternative = "location", effect = c(0.10, 0.20, 0.30, 0.40),
               effect_label = c("0.10", "0.20", "0.30", "0.40")),
    data.frame(alternative = "correlation", effect = c(0.10, 0.20, 0.30, 0.40),
               effect_label = c("0.10", "0.20", "0.30", "0.40")),
    data.frame(alternative = "heavy_tail", effect = c(30, 10, 5, 3),
               effect_label = c("t30", "t10", "t5", "t3")),
    data.frame(alternative = "multimodality", effect = c(0.25, 0.50, 0.70, 0.85),
               effect_label = c("0.25", "0.50", "0.70", "0.85")),
    stringsAsFactors = FALSE
  )
}

deterministic_seed <- function(alternative, effect_index, n_index, replicate) {
  family_id <- match(alternative,
                     c("null", "location", "correlation", "heavy_tail", "multimodality")) - 1L
  as.integer(100000L + family_id * 100000000L +
               effect_index * 1000000L + n_index * 100000L + replicate)
}
