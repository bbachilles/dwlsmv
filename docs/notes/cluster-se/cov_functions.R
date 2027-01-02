# SPDX-License-Identifier: GPL-3.0-or-later
# SPDX-FileCopyrightText: 2026 Erik Ruzek
# Conditional-covariate Stage 1 (@sec-condx, Hessian normaliser) for any number of covariates, person by person. A check, not a proposal:
# the shipped mode takes one 0/1 covariate. Source cl_functions.R first. Items coded 1..K; X is N x q.
cl_cx <- function(Y, X, K = 3) {
  N <- nrow(Y); p <- ncol(Y); q <- ncol(X); m <- K - 1; h <- 1e-5
  bd <- function(j, th) { e <- drop(X %*% th[-(1:m)]); t <- c(-Inf, th[1:m], Inf); list(l = t[Y[, j]] - e, u = t[Y[, j] + 1] - e) }
  g <- function(j, th) { b <- bd(j, th); P <- pnorm(b$u) - pnorm(b$l); du <- dnorm(b$u) / P; dl <- dnorm(b$l) / P
    cbind(vapply(1:m, function(c) du * (Y[, j] == c) - dl * (Y[, j] == c + 1), numeric(N)), -X * (du - dl)) }
  jac <- function(f, th) vapply(seq_along(th), function(k) { e <- replace(0 * th, k, h); (f(th + e) - f(th - e)) / (2 * h) }, f(th))
  it <- lapply(1:p, function(j) { th <- c(qnorm(cumsum(tabulate(Y[, j], K))[1:m] / N), rep(0, q)); f <- function(t) colMeans(g(j, t))
    for (i in 1:30) { H <- matrix(jac(f, th), m + q); s <- solve(H, f(th)); th <- th - s; if (max(abs(s)) < 1e-10) break }
    list(th = th, psi = -g(j, th) %*% t(solve(H)), s = max(abs(s))) })
  pr <- which(lower.tri(diag(p)), arr.ind = TRUE); ij <- cbind(rep(1:4, each = N))
  u <- function(j, k, tj, tk, r) { a <- bd(j, tj); b <- bd(k, tk); A <- c(a$u, a$l, a$u, a$l); B <- c(b$u, b$u, b$l, b$l); R <- rep(r, 4 * N); s <- c(1, -1, -1, 1)
    drop(matrix(cl_phi2(A, B, R), N) %*% s) / drop(matrix(cl_Phi2(A, B, R), N) %*% s) }
  rs <- lapply(seq_len(nrow(pr)), function(z) { j <- pr[z, 2]; k <- pr[z, 1]; tj <- it[[j]]$th; tk <- it[[k]]$th; r <- cor(Y[, j], Y[, k])
    for (i in 1:30) { d <- (mean(u(j, k, tj, tk, r + h)) - mean(u(j, k, tj, tk, r - h))) / (2 * h); s <- mean(u(j, k, tj, tk, r)) / d; r <- max(-.95, min(.95, r - s)); if (abs(s) < 1e-9) break }
    n <- m + q; U <- jac(function(t) mean(u(j, k, t[1:n], t[-(1:n)], r)), c(tj, tk)); list(r = r, psi = -(u(j, k, tj, tk, r) + drop(cbind(it[[j]]$psi, it[[k]]$psi) %*% U)) / d, s = abs(s)) })
  P <- function(i) do.call(cbind, lapply(it, function(z) z$psi[, i, drop = FALSE])); v <- function(i) unlist(lapply(it, function(z) z$th[i]))
  list(s = c(v(1:m), v(m + 1:q)[order(rep(1:q, p), rep(1:p, each = q))], vapply(rs, `[[`, 0, "r")),   # thresholds, slopes covariate by covariate, correlations
       psi = cbind(P(1:m), do.call(cbind, lapply(1:q, function(k) P(m + k))), vapply(rs, `[[`, numeric(N), "psi")), step = max(vapply(c(it, rs), `[[`, 0, "s")))
}
