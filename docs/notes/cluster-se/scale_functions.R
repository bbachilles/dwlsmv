# SPDX-License-Identifier: GPL-3.0-or-later
# SPDX-FileCopyrightText: 2026 Erik Ruzek
# Small-sample corrections of the clustered matrix (Result CL17). Source cl_functions.R and wide_functions.R first.

# Delete-one-cluster Stage 1: s = (tau, rho) without cluster c, for every c, from the pair tables alone. All J x P polychorics are solved at once.
cl_deleteone <- function(Y, id, st, tol = 1e-9) {
  K <- st$K; p <- st$p; m <- K - 1; j <- st$pairs[, 1]; k <- st$pairs[, 2]; P <- length(j); id <- match(id, unique(id)); J <- max(id); n <- tabulate(id, J); N <- length(id)
  cum <- vapply(seq_len(p * m), function(a) { v <- (a - 1) %/% m + 1; c0 <- (a - 1) %% m + 1; z <- Y[, v] <= c0; (sum(z) - tabulate(id[z], J)) / (N - n) }, numeric(J)); tau <- qnorm(cum)     # J x (p m)
  tab <- vapply(seq_len(P), function(z) { cell <- Y[, j[z]] + K * (Y[, k[z]] - 1); a <- matrix(tabulate(cell + K * K * (id - 1), K * K * J), K * K, J); rowSums(a) - a }, matrix(0, K * K, J))
  tab <- matrix(aperm(tab, c(1, 3, 2)), K * K, P * J); ph <- sweep(tab, 2, rep(N - n, each = P), "/")            # columns: pair fastest, then deleted cluster
  bnd <- function(v) { a <- matrix(0, K + 1, P * J); a[1, ] <- -Inf; a[K + 1, ] <- Inf; for (h in 1:m) a[h + 1, ] <- c(t(tau[, (v - 1) * m + h])); a }
  A <- bnd(j); B <- bnd(k); g <- expand.grid(r = seq_len(K + 1), s = seq_len(K + 1)); Ha <- A[g$r, ]; Hb <- B[g$s, ]; ix <- function(r, s) r + (K + 1) * (s - 1); c0 <- expand.grid(r = 1:K, s = 1:K)
  i11 <- ix(c0$r + 1, c0$s + 1); i01 <- ix(c0$r, c0$s + 1); i10 <- ix(c0$r + 1, c0$s); i00 <- ix(c0$r, c0$s); rect <- function(M) M[i11, ] - M[i01, ] - M[i10, ] + M[i00, ]
  rho <- rep(st$rho, J); ok <- FALSE
  for (it in 1:50) { R <- rep(rho, each = nrow(Ha)); pi <- rect(matrix(cl_Phi2(c(Ha), c(Hb), R), nrow(Ha))); d <- rect(matrix(cl_phi2(c(Ha), c(Hb), R), nrow(Ha)))
    stp <- colSums(ph * d / pi) / colSums(d^2 / pi); if (anyNA(stp)) return(NULL); rho <- pmax(-.995, pmin(.995, rho + stp)); if (max(abs(stp)) < tol) { ok <- TRUE; break } }
  if (!ok) return(NULL); cbind(tau, t(matrix(rho, P, J)))
}
# Row multipliers for the raw cluster sums Psi_c (so that crossprod(rows) / N is the matrix), by version. n: cluster sizes; h: information weights (CL15).
cl_mult <- function(version, n, h = n) { J <- length(n); N <- sum(n); p <- n / N; switch(version, K1 = rep(sqrt(cl_factor(J, N)), J), C2 = 1 / sqrt(1 - p), C3 = sqrt((J - 1) / J) / (1 - p),
  H = sqrt(h / (h * (1 - 2 * p) + p^2 * sum(h)))) }
