# ---------------------------------------------------------------------------
# dwlsmv fixture generation -- tier 1 (base R only, no lavaan): reference values
# for the start of an efa() block (0.10.0, D14e; spec 4.8, "The start of an
# efa() block"; spec/derivations/dwlsmv-derivations.qmd @sec-efa-start).
#
# Written and executed by the main session, 2026-12-24 (R 4.6.0), from the
# repository root.
#
# WHAT IT CERTIFIES (docs/prereg-template.md 3a)
#   L  the k x m start loadings of a block with correlation matrix R: h, one
#      principal-factor pass with the .01 floor, echelon rotation, sign rule.
#      FIXTURE VALUE, route 1: h_j = 1 - det(R) / det(R without j) (or the largest
#      absolute correlation); eigenvectors by cyclic Jacobi rotations, coded here;
#      echelon by Gram-Schmidt on the first m rows u_1..u_m of A, L = A Q. No sign rule
#      is applied: u_j'q_j > 0 by construction IS the rule. (First draft: L = A U^-1 C
#      with U U' = C C'. It squares U's condition number and missed the criterion in
#      floor_m3 at 8.8e-12, so the route was changed, not the criterion.)
#      COMPARATOR, route 2: the derivation's own st_h0, st_pass and st_ech
#      (solve(), LAPACK's eigen(), QR, explicit sign flip), read from the .qmd.
#   Deciding criterion (fixed before running): the routes agree within 1e-12 in
#   every element of every case. Nothing is written if one fails.
#   Conditions asserted, so that no case is vacuous: which branch of h; whether the
#   floor is active; the gap between the kept and the next eigenvalue.
#   Not certified: Stage 1, the parameter table, the rank check, ties between
#   eigenvalues (the start is then not unique).
#
# Outputs: fixtures/expected/efa_start_ref.csv, fixtures/MANIFEST_efa_start_ref.json
#
# SPDX-License-Identifier: GPL-3.0-or-later
# SPDX-FileCopyrightText: 2026 Erik Ruzek
# ---------------------------------------------------------------------------
COMMON <- file.path("fixtures", "generate", "00_common.R")
source(COMMON)
QMD <- file.path("spec", "derivations", "dwlsmv-derivations.qmd")
CSV <- file.path("fixtures", "expected", "efa_start_ref.csv")

# route 2: the chunk st-core, definitions only
q <- readLines(QMD, encoding = "UTF-8", warn = FALSE)
a <- which(q == "```{r st-core}"); stopifnot(length(a) == 1)
b <- a + which(q[-seq_len(a)] == "```")[1]
eval(parse(text = q[(a + 1):(b - 1)]), globalenv())

# route 1
jacobi <- function(S) {
  n <- nrow(S); V <- diag(n)
  for (sweep in 1:100) {
    if (max(abs(S[upper.tri(S)])) < 1e-17) break
    for (p in 1:(n - 1)) for (r in (p + 1):n) if (S[p, r] != 0) {
      th <- (S[r, r] - S[p, p]) / (2 * S[p, r])
      t <- (if (th >= 0) 1 else -1) / (abs(th) + sqrt(th^2 + 1)); c <- 1 / sqrt(t^2 + 1)
      J <- diag(n); J[p, p] <- J[r, r] <- c; J[p, r] <- t * c; J[r, p] <- -t * c
      S <- t(J) %*% S %*% J; S[p, r] <- S[r, p] <- 0; V <- V %*% J
    }
  }
  o <- order(diag(S), decreasing = TRUE); list(values = diag(S)[o], vectors = V[, o, drop = FALSE])
}
ref <- function(R, m) {
  k <- nrow(R); pd <- min(jacobi(R)$values) > 1e-8
  h <- if (pd) vapply(1:k, function(j) 1 - det(R) / det(R[-j, -j, drop = FALSE]), 0) else apply(abs(R - diag(k)), 1, max)
  X <- R; diag(X) <- h; e <- jacobi(X)
  A <- e$vectors[, 1:m, drop = FALSE] %*% diag(sqrt(pmax(e$values[1:m], .01)), m)
  Q <- matrix(0, m, m)
  for (j in 1:m) { v <- A[j, ]; for (pass in 1:2) for (i in seq_len(j - 1)) v <- v - sum(v * Q[, i]) * Q[, i]; Q[, j] <- v / sqrt(sum(v^2)) }
  L <- A %*% Q; L[1:m, ][upper.tri(diag(m))] <- 0
  list(L = L, ev = e$values, pd = pd)
}

# the cases: Pearson correlations of simulated normals, or a matrix written out
sm <- function(pop, seed) st_draw(st_S[[pop]], 600, seed)
Rneg <- diag(6)                                            # not positive definite
Rneg[lower.tri(Rneg)] <- c(.9, -.8, .5, .4, .3, .7, .4, .5, .2, .3, .2, .4, .6, .5, .55)
Rneg <- Rneg + t(Rneg) - diag(6)
# one factor: the floor acts at m = 3. Distinct loadings: with tied ones (.7 .7 .6 .6, the first draft) the
# trailing eigenvectors are contrasts of tied items and the anchor loadings are 0 up to rounding
one <- st_pop(matrix(c(.8, .75, .68, .61, .55, .47), 6), matrix(1))
cases <- list(
  smc_m1   = list(R = sm("T55", 96201), m = 1, pd = TRUE,  floor = 0),
  smc_m2   = list(R = sm("T55", 96202), m = 2, pd = TRUE,  floor = 0),
  smc_m3   = list(R = sm("T444", 96203), m = 3, pd = TRUE, floor = 0),
  floor_m3 = list(R = one, m = 3, pd = TRUE,  floor = 2),
  max_m2   = list(R = Rneg, m = 2, pd = FALSE, floor = 0))
out <- list()
for (nm in names(cases)) {
  z <- cases[[nm]]; R <- (z$R + t(z$R)) / 2; diag(R) <- 1; r <- ref(R, z$m); L2 <- st_start(R, z$m)
  d <- max(abs(r$L - L2)); gap <- r$ev[z$m] - r$ev[z$m + 1]
  cat(sprintf("%-9s m %d pd %d floored %d gap %.2e | routes differ by %.2e\n", nm, z$m, r$pd, sum(r$ev[1:z$m] < .01), gap, d))
  stopifnot(d <= 1e-12, r$pd == z$pd, sum(r$ev[1:z$m] < .01) == z$floor, gap > 1e-4, diag(r$L[1:z$m, , drop = FALSE]) > 0)
  lt <- which(lower.tri(R), arr.ind = TRUE)
  out[[nm]] <- rbind(
    data.frame(case = nm, quantity = "dim", row = nrow(R), col = z$m, value = "0"),
    data.frame(case = nm, quantity = "r", row = lt[, 1], col = lt[, 2], value = sprintf("%.17g", R[lt])),
    data.frame(case = nm, quantity = "lambda", row = as.vector(row(r$L)), col = as.vector(col(r$L)), value = sprintf("%.17g", as.vector(r$L))))
}
write_csv_lf(do.call(rbind, out), CSV)
write_manifest(file.path("fixtures", "MANIFEST_efa_start_ref.json"), CSV,
  seeds = "96201 to 96203 (st_draw; cases smc_*); floor_m3 and max_m2 use no random numbers",
  extra = list(packages = c("base R only (no lavaan)", R.version.string,
    paste("qmd md5", QMD, unname(tools::md5sum(QMD)), "chunk st-core, definitions only"),
    "values: Jacobi eigenvectors, determinant SMCs, Gram-Schmidt echelon; comparator: st-core; deciding 1e-12 absolute")))
cat("wrote", CSV, "\n")
