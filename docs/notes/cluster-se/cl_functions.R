# SPDX-License-Identifier: GPL-3.0-or-later
# SPDX-FileCopyrightText: 2026 Erik Ruzek
# Base-R reference for cluster-robust DWLS inference. Sourced by
# spec/derivations/cluster-robust.qmd and by the simulation in this folder.
# Every name starts with cl_. Items share one number of categories K, coded 1..K.

# --- bivariate normal CDF, vectorized (Plackett's identity with r = sin(t)) -------------------
cl_gl <- local({                                    # 24-point Gauss-Legendre on [0, 1]
  n <- 24; i <- seq_len(n - 1); b <- i / sqrt(4 * i^2 - 1)
  J <- matrix(0, n, n); J[cbind(i, i + 1)] <- b; J[cbind(i + 1, i)] <- b
  e <- eigen(J, symmetric = TRUE)
  list(x = (e$values + 1) / 2, w = e$vectors[1, ]^2)
})
cl_Phi2 <- function(h, k, r) {                      # vectors of equal length; +-Inf allowed
  out <- pnorm(h) * pnorm(k); ok <- is.finite(h) & is.finite(k)
  if (any(ok)) {
    h <- h[ok]; k <- k[ok]; a <- asin(r[ok]); t <- outer(a, cl_gl$x); s <- sin(t)
    out[ok] <- out[ok] + a / (2 * pi) *
      drop(exp(-(h^2 + k^2 - 2 * h * k * s) / (2 * (1 - s^2))) %*% cl_gl$w)
  }
  out
}
cl_phi2 <- function(h, k, r) {                      # density, 0 at an infinite corner
  out <- numeric(length(h)); ok <- is.finite(h) & is.finite(k)
  h <- h[ok]; k <- k[ok]; r <- r[ok]
  out[ok] <- exp(-(h^2 + k^2 - 2 * h * k * r) / (2 * (1 - r^2))) / (2 * pi * sqrt(1 - r^2)); out
}

# --- Stage 1: thresholds, polychorics (all pairs at once) and the per-person psi --------------
# psi follows spec 4.5.1 and 4.5.2, with the empirical (observed-table) information.
cl_stage1 <- function(Y, K = max(Y), tol = 1e-11) {
  N <- nrow(Y); p <- ncol(Y); m <- K - 1; pr <- which(lower.tri(diag(p)), arr.ind = TRUE)
  j <- pr[, 2]; k <- pr[, 1]; P <- nrow(pr)          # column-major lower triangle: (2,1), (3,1), ...
  q <- vapply(seq_len(p), function(v) cumsum(tabulate(Y[, v], K))[seq_len(m)] / N, numeric(m))
  q <- matrix(q, m, p); tau <- qnorm(q); A <- rbind(-Inf, tau, Inf)
  nt <- vapply(seq_len(P), function(z) tabulate(Y[, j[z]] + K * (Y[, k[z]] - 1), K * K), numeric(K * K))
  ph <- nt / N                                       # K^2 x P, row category (item j) fastest
  g  <- expand.grid(r = seq_len(K + 1), s = seq_len(K + 1))
  Ha <- A[g$r, j]; Hb <- A[g$s, k]; id <- function(r, s) r + (K + 1) * (s - 1)
  c0 <- expand.grid(r = seq_len(K), s = seq_len(K))
  i11 <- id(c0$r + 1, c0$s + 1); i01 <- id(c0$r, c0$s + 1); i10 <- id(c0$r + 1, c0$s); i00 <- id(c0$r, c0$s)
  rect <- function(M) M[i11, , drop = FALSE] - M[i01, , drop = FALSE] - M[i10, , drop = FALSE] + M[i00, , drop = FALSE]
  at <- function(rho) {
    R <- rep(rho, each = nrow(Ha))
    list(pi = rect(matrix(cl_Phi2(c(Ha), c(Hb), R), nrow(Ha))), d = rect(matrix(cl_phi2(c(Ha), c(Hb), R), nrow(Ha))))
  }
  rho <- pmax(-.9, pmin(.9, cor(Y)[pr])); conv <- FALSE
  for (it in 1:100) {
    z <- at(rho); S <- colSums(ph * z$d / z$pi); I <- colSums(z$d^2 / z$pi)
    if (max(abs(S / I)) < tol) { conv <- TRUE; break }
    st <- S / I; new <- rho + st
    while (any(bad <- abs(new) >= .995)) { st[bad] <- st[bad] / 2; new <- rho + st }
    rho <- new
  }
  z <- at(rho); u <- z$d / z$pi
  Z <- do.call(cbind, lapply(seq_len(p), function(v) outer(Y[, v], seq_len(m), "<=") + 0))
  psi_t <- sweep(sweep(Z, 2, c(q)), 2, dnorm(c(tau)), "/")
  Ir <- colSums(ph * u^2); sq <- sqrt(1 - rho^2); psi_r <- matrix(0, N, P)
  for (z1 in seq_len(P)) {                           # d pi / d threshold, then the propagation term
    a <- tau[, j[z1]]; b <- tau[, k[z1]]; r <- rho[z1]; s <- sq[z1]
    wa <- dnorm(a) * (pnorm(outer(-r * a, c(b, Inf), "+") / s) - pnorm(outer(-r * a, c(-Inf, b), "+") / s))
    wb <- dnorm(b) * (pnorm(outer(-r * b, c(a, Inf), "+") / s) - pnorm(outer(-r * b, c(-Inf, a), "+") / s))
    V <- matrix(ph[, z1] * u[, z1] / z$pi[, z1], K, K)
    Ia <- vapply(seq_len(m), function(c) sum((V[c, ] - V[c + 1, ]) * wa[c, ]), 0)
    Ib <- vapply(seq_len(m), function(d) sum((V[, d] - V[, d + 1]) * wb[d, ]), 0)
    cj <- (j[z1] - 1) * m + seq_len(m); ck <- (k[z1] - 1) * m + seq_len(m)
    psi_r[, z1] <- (u[Y[, j[z1]] + K * (Y[, k[z1]] - 1), z1] - psi_t[, cj, drop = FALSE] %*% Ia -
                      psi_t[, ck, drop = FALSE] %*% Ib) / Ir[z1]
  }
  list(s = c(tau, rho), tau = tau, rho = rho, psi = cbind(psi_t, psi_r), N = N, p = p, K = K,
       nt = p * m, pairs = cbind(j = j, k = k), Irr = Ir, u = u, ph = ph, converged = conv, empty = any(nt == 0))
}

# --- Gamma, person level and cluster level ----------------------------------------------------
cl_gamma  <- function(psi) crossprod(psi) / nrow(psi)
cl_factor <- function(J, N, type = "nest")           # "nest": exactly 1 when every person is a cluster
  switch(type, none = 1, nest = J / (J - 1) * (N - 1) / N, lavaan = J / (J - 1))
cl_gammacl <- function(psi, id, type = "nest") {     # Result CL2 (CL4 when psi-bar is not 0)
  N <- nrow(psi); b <- colMeans(psi); n <- drop(rowsum(rep(1, N), id)); S <- rowsum(psi, id) - outer(n, b)
  cl_factor(length(n), N, type) * crossprod(S) / N + tcrossprod(b)
}

# --- inference: weights w and Gamma are separate arguments ------------------------------------
cl_traces <- function(Delta, w, Gam) {               # Result CL6; q x q work only
  X <- w * Delta; Ei <- solve(crossprod(Delta, X)); G <- Gam %*% X
  EB <- Ei %*% crossprod(X, G); EC <- Ei %*% crossprod(G, w * G)
  list(t1 = sum(w * diag(Gam)) - sum(diag(EB)),
       t2 = drop(w %*% (Gam * Gam) %*% w) - 2 * sum(diag(EC)) + sum(EB * t(EB)), acov = EB %*% Ei)
}
cl_t2adj <- function(t1, t2, nu, D)                  # Result CL8: unbiased, then the Cauchy-Schwarz floor
  if (nu < 2) t1^2 / D else max(cl_t2unb(t1, t2, nu), t1^2 / D)
cl_t2unb <- function(t1, t2, nu) nu^2 / ((nu - 1) * (nu + 2)) * (t2 - t1^2 / nu)
cl_T3 <- function(T, D, t1, t2) { a <- sqrt(D / t2); c(a = a, b = D - a * t1, T3 = a * T + D - a * t1) }

# Stacked groups (Result CL10): psi and s are lists by group; centred as in CL4
cl_omega <- function(psi, grp, id, type = "nest") {
  N <- length(grp); gs <- sort(unique(grp)); m <- ncol(psi[[1]]); q <- m * length(gs); V <- matrix(0, N, q); B <- matrix(0, q, q)
  for (a in seq_along(gs)) {
    v <- which(grp == gs[a]); k <- (a - 1) * m + seq_len(m); b <- colMeans(psi[[a]]); pg <- length(v) / N
    V[v, k] <- sweep(psi[[a]], 2, b) * sqrt(cl_factor(length(unique(id[v])), length(v), type)) / pg
    B[k, k] <- tcrossprod(b) / pg
  }
  crossprod(rowsum(V, id)) / N + B
}
cl_t2unb_nested <- function(U, Om, blocks, nu) {     # CL8 for clusters nested in groups: one nu per group
  M <- U %*% Om; t2 <- sum(M * t(M))
  for (g in seq_along(blocks)) { k <- blocks[[g]]; Q <- U[k, k] %*% Om[k, k]; q <- sum(Q * t(Q)); t2 <- t2 - q + cl_t2unb(sum(diag(Q)), q, nu[g]) }
  t2
}

# --- one-factor delta-metric fit on the correlations (single group: tau-hat = s_tau) ----------
cl_fit1f <- function(rho, w, pairs, p, H = diag(p), maxit = 200) {   # loadings = H theta
  j <- pairs[, 1]; k <- pairs[, 2]; P <- length(rho); th <- rep(sqrt(max(mean(rho), .05)), ncol(H))
  J <- function(l) { D <- matrix(0, P, p); D[cbind(1:P, j)] <- l[k]; D[cbind(1:P, k)] <- l[j]; D %*% H }
  F <- function(th) { l <- drop(H %*% th); sum(w * (rho - l[j] * l[k])^2) }
  f <- F(th); ok <- FALSE
  for (it in seq_len(maxit)) {
    l <- drop(H %*% th); D <- J(l); g <- crossprod(D, w * (rho - l[j] * l[k]))
    st <- drop(solve(crossprod(D, w * D), g))
    if (sum(g * st) < 1e-14) { ok <- TRUE; break }
    h <- 1; repeat { t2 <- th + h * st; f2 <- F(t2); if (f2 <= f || h < 1e-6) break; h <- h / 2 }
    th <- t2; f <- f2
  }
  l <- drop(H %*% th); list(lam = l, theta = th, Delta = J(l), F = f, converged = ok)
}

# --- DIFFTEST with separate weights (Result CL9); Td = c (F0 - F1) ----------------------------
cl_diff <- function(D1, D0, w, Gam, Td, nu = NULL) {
  P1 <- crossprod(D1, w * D1); V1 <- cl_traces(D1, w, Gam)$acov
  h <- solve(crossprod(D1), crossprod(D1, D0)); d <- ncol(D1) - ncol(D0)   # h-hat, the unweighted pseudoinverse
  M <- (P1 - P1 %*% h %*% solve(t(h) %*% P1 %*% h) %*% t(h) %*% P1) %*% V1
  t1 <- sum(diag(M)); t2 <- sum(M * t(M))
  c(cl_T3(Td, d, t1, t2), adj = if (is.null(nu)) NA else cl_T3(Td, d, t1, cl_t2adj(t1, t2, nu, d))[["T3"]], t1 = t1, t2 = t2, d = d)
}

# --- data: y* = loading x factor + residual, each split into cluster and person parts ---------
# Total variances are 1, so the person-level (marginal) model is one factor with loadings lam.
cl_data <- function(n, lam, tau, icc_f, icc_e) {     # n: vector of cluster sizes
  J <- length(n); id <- rep(seq_len(J), n); N <- length(id); p <- length(lam)
  f <- sqrt(icc_f) * rnorm(J)[id] + sqrt(1 - icc_f) * rnorm(N)
  ie <- rep(icc_e, length.out = p)                   # one value, or one per item
  e <- sweep(matrix(rnorm(J * p), J)[id, , drop = FALSE], 2, sqrt(ie), "*") + sweep(matrix(rnorm(N * p), N), 2, sqrt(1 - ie), "*")
  ys <- outer(f, lam) + sweep(e, 2, sqrt(1 - lam^2), "*")
  list(Y = matrix(findInterval(ys, tau) + 1L, N), id = id)
}
