# SPDX-License-Identifier: GPL-3.0-or-later
# SPDX-FileCopyrightText: 2026 Erik Ruzek
# Second-trace corrections for unequal clusters (Result CL15) and the F reference (CL16). Source cl_functions.R first.
# V: one row per cluster, the sum of centred psi scaled so that crossprod(V) = the clustered matrix. Everything comes from the J x J matrix V U V'.

# Cluster information weights h_c, up to scale: n (1 + (n - 1) r), r from the overall design effect of the traces. Clamped to [0, 1].
cl_h <- function(n, deff) { r <- (deff - 1) * sum(n) / sum(n * (n - 1)); n * (1 + (n - 1) * max(0, min(1, r))) }
# Constants of the moments when cluster c has covariance h_c * S0 and the vectors are centred with shares n_c / N.
cl_const <- function(n, h) {
  C <- (diag(length(n)) - outer(n / sum(n), rep(1, length(n)))) %*% diag(sqrt(h)); B <- crossprod(C); v <- rowSums(C^2)
  list(b1 = sum(diag(B)), b2 = sum(B^2), k = sum(diag(B)^2), v2 = sum(v^2), k4 = sum(C^4))
}
cl_nu <- function(n, h) { z <- cl_const(n, h); z$b1^2 / z$b2 }              # effective degrees of freedom; J - 1 for equal clusters
# Distribution-free estimate: solve the three moment equations in (mu1^2, mu2, kurtosis), for h scaled to b1 = 1.
cl_t2three <- function(t1, t2, Q, n, h) {
  z <- cl_const(n, h); s <- z$b1; b2 <- z$b2 / s^2; k <- z$k / s^2; v2 <- z$v2 / s^2; k4 <- z$k4 / s^2
  solve(rbind(c(1, 2 * b2, k), c(b2, 1 + b2, k), c(v2, 2 * v2, k4)), c(t1^2, t2, Q))[2]
}
# All corrected traces. G = V U V'; grp: group of each cluster (nested groups); n: cluster sizes; p1: person-level Tr(U_gg Omega_gg) by group;
# kap: the factor already inside V, by group; D: df of the test.
cl_wide <- function(G, grp, n, p1, kap, D) {
  t1 <- sum(diag(G)); t2 <- sum(G^2); A <- B <- C <- t2; vA <- vB <- 0; nus <- NULL
  for (g in sort(unique(grp))) {
    k <- which(grp == g); Gg <- G[k, k, drop = FALSE]; r <- sum(diag(Gg)); q <- sum(Gg^2); J <- length(k)
    h <- cl_h(n[k], r / kap[g] / p1[g]); nu <- cl_nu(n[k], h); qa <- cl_t2unb(r, q, J - 1); qb <- cl_t2unb(r, q, nu); qc <- cl_t2three(r, q, sum(diag(Gg)^2), n[k], h)
    A <- A - q + qa; B <- B - q + qb; C <- C - q + qc; fl <- function(x) max(x, r^2 / D, 0); vA <- vA + fl(qa) / (J - 1); vB <- vB + fl(qb) / nu; nus <- c(nus, nu)
  }
  f <- t1^2 / D; c(t1 = t1, t2 = t2, A = max(A, f), B = max(B, f), C = max(C, f), fA = t1^2 / vA, fB = t1^2 / vB, nu = min(nus))
}
# Rejection p-values: T3 with each trace, and F(e, f) with e = t1^2 / t2 (Rao-Scott second order), which is F(1, nu) at one df.
cl_pwide <- function(T, D, w) {
  p3 <- function(t2) pchisq(cl_T3(T, D, w[["t1"]], t2)[["T3"]], D, lower.tail = FALSE); pf2 <- function(t2, f) pf(T / w[["t1"]], w[["t1"]]^2 / t2, f, lower.tail = FALSE)
  c(p.plain = p3(w[["t2"]]), p.A = p3(w[["A"]]), p.B = p3(w[["B"]]), p.C = p3(w[["C"]]), p.FA = pf2(w[["A"]], w[["fA"]]), p.FB = pf2(w[["B"]], w[["fB"]]), p.FC = pf2(w[["C"]], w[["fB"]]))
}
