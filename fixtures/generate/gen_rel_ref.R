# ---------------------------------------------------------------------------
# dwlsmv fixture generation -- tier 1 (base R only, no lavaan): reference values
# for the reliability of a sum score (estat reliability, 0.11.0; spec Module 12,
# "Reliability of a sum score"; spec/derivations/reliability.qmd).
#
# WHAT IT CERTIFIES (docs/prereg-template.md 3a)
#   The coefficient at given population parameters (RL1, and RL7's thresholds).
#   FIXTURE VALUE, route 1: integration over the factors, from the univariate
#      normal distribution only. No bivariate normal probability and no C.
#      Grid of the derivation (rl_quad, rl_quadg) for cross and group2; for the
#      one-factor edge cases, where the conditional probabilities become steps,
#      piecewise adaptive integration split around every step.
#   COMPARATOR, route 2: the derivation's RL1 code (rl_rel, rl_relg).
#   Deciding criterion (fixed before running): the routes agree within 1e-9 in
#   every case. Nothing is written if one fails. The routes share pnorm.
#   Not certified: estimation, standard errors, the reading of e(b).
#
# Outputs: fixtures/expected/rel_ref.csv, fixtures/MANIFEST_rel_ref.json
# The parameters are repeated in tests/unit/test_reliability.do; a difference
# between the two files fails the test.
#
# SPDX-License-Identifier: GPL-3.0-or-later
# SPDX-FileCopyrightText: 2026 Erik Ruzek
# ---------------------------------------------------------------------------
source(file.path("fixtures", "generate", "00_common.R"))
QMD <- file.path("spec", "derivations", "reliability.qmd")
CSV <- file.path("fixtures", "expected", "rel_ref.csv")
q <- readLines(QMD, encoding = "UTF-8", warn = FALSE)
chunk <- function(nm) { a <- which(q == paste0("```{r ", nm, "}")); stopifnot(length(a) == 1); q[(a + 1):(a + which(q[-seq_len(a)] == "```")[1] - 1)] }
# definitions only: every top-level "name <- function" of the two chunks
defs <- function(nm) for (e in parse(text = chunk(nm))) if (is.call(e) && identical(e[[1]], as.name("<-")) && is.call(e[[3]]) && identical(e[[3]][[1]], as.name("function"))) eval(e, globalenv())
rl_n <- 0L
defs("rel-core"); defs("rel-quad"); defs("rel-groups")

# ---- cross: a path, a cross-loading, a residual covariance, unequal steps, a reversed item
cross <- rl_mod(rbind(c(.7, 0), c(.6, .3), c(0, .8), c(.2, .5), c(.5, 0)), matrix(c(1, .1, .1, .8), 2),
  list(c(-1, 0, 1), .2, c(-.5, .8), c(-1.2, -.3, .4, 1.3), c(0, .7)), B = matrix(c(0, .3, 0, 0), 2))
cross$Th[1, 4] <- cross$Th[4, 1] <- .15
cross$d[[2]] <- -1; cross$d[[3]] <- c(1, 3)
nu <- cbind(sqrt(.15) * c(1, 0, 0, 1, 0))
# ---- group2: scale factors, intercepts, factor means (RL7)
g2 <- rl_mod(rbind(c(.7, 0), c(.6, 0), c(.5, 0), c(0, .5), c(0, .6)), matrix(c(1.4, .1, .1, .7), 2),
  list(c(-1.5, -.5, .5, 1.5), 0, c(0, .6, 1.1, 1.6), c(-1, 1), c(-1.5, -.5, .5, 1.5)))
g2$om <- c(.9, 1.1, .8, 1, .95); g2$nu <- c(0, .3, 0, 0, -.2); g2$al <- c(.8, -.3)
# ---- edge: one factor, the first item's communality close to 1, and 1
edge <- function(u) rl_mod(cbind(sqrt(c(1 - u, .5, .4))), tau = list(c(0, .6), c(-.4, .5), .1))
quad1 <- function(m) {                                       # one factor, adaptive, split around each step
  l <- m$Lam[, 1]; s <- sqrt(pmax(1 - l^2, 0)); s[1] <- sqrt(attr(m, "u"))
  cut <- sort(unique(c(-9, 9, unlist(lapply(seq_along(l), \(j) outer(m$tau[[j]] / l[j], c(-40, -8, -3, -1, 0, 1, 3, 8, 40) * s[j] / l[j], `+`))))))
  cut <- cut[cut >= -9 & cut <= 9]
  mom <- function(z) { M <- V <- 0
    for (j in seq_along(l)) { p <- matrix(sapply(m$tau[[j]], \(t) if (s[j] == 0) as.numeric(l[j] * z > t) else pnorm((l[j] * z - t) / s[j])), length(z))
      mu <- rowSums(p); m2 <- drop(p %*% (2 * seq_len(ncol(p)) - 1)); M <- M + mu; V <- V + m2 - mu^2 }
    list(M = M, V = V) }
  int <- function(f) sum(vapply(seq_len(length(cut) - 1), \(i) integrate(f, cut[i], cut[i + 1], rel.tol = 1e-12, abs.tol = 1e-15, subdivisions = 500L)$value, 0))
  e1 <- int(\(z) mom(z)$M * dnorm(z)); vt <- int(\(z) (mom(z)$M - e1)^2 * dnorm(z)); vt / (vt + int(\(z) mom(z)$V * dnorm(z)))
}

out <- list(); add <- function(case, set, r1, r2) {
  cat(sprintf("%-10s %-4s route 1 %.15f | routes differ by %.2e\n", case, set, r1, abs(r1 - r2)))
  stopifnot(is.finite(r1), abs(r1 - r2) < 1e-9)
  out[[length(out) + 1]] <<- data.frame(case = case, set = set, value = sprintf("%.17g", r1)) }
add("cross", "all", rl_quad(cross, 1:5, nu, h = .25), rl_rel(cross, 1:5))
sub <- c(1, 3, 4); add("cross", "sub", rl_quad(cross, sub, nu, h = .25), rl_rel(cross, sub))
add("group2", "all", rl_quadg(g2, 1:5), rl_relg(g2, 1:5)); add("group2", "f1", rl_quadg(g2, 1:3), rl_relg(g2, 1:3))
for (k in c(1, 2, 4, 6, 9, 0)) { u <- if (k) 10^-k else 0; m <- edge(u); attr(m, "u") <- u; x <- rl_mats(m); if (k == 0) x$C[1, 1] <- 1
  z <- rl_ND(m$tau, m$d, x$C, x$P, 1:3); add("edge", if (k) paste0("u", k) else "one", quad1(m), z[["N"]] / z[["D"]]) }
# not vacuous: the pieces each case is there for change its value
v <- function(f) { m <- cross; m <- f(m); abs(rl_rel(m, 1:5) - rl_rel(cross, 1:5)) }
stopifnot(v(\(m) { m$Th[] <- 0; m }) > .001, v(\(m) { m$d[[2]] <- 1; m }) > .001, v(\(m) { m$d[[3]] <- c(1, 1); m }) > .001, v(\(m) { m$B[] <- 0; m }) > .001)
write_csv_lf(do.call(rbind, out), CSV)
write_manifest(file.path("fixtures", "MANIFEST_rel_ref.json"), CSV, seeds = "no random numbers",
  extra = list(packages = c("base R only (no lavaan)", R.version.string,
    paste("qmd md5", QMD, unname(tools::md5sum(QMD)), "chunks rel-core, rel-quad, rel-groups, definitions only"),
    "values: integration over the factors; comparator: RL1; deciding 1e-9 absolute")))
cat("wrote", CSV, "\n")
