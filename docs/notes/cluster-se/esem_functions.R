# SPDX-License-Identifier: GPL-3.0-or-later
# SPDX-FileCopyrightText: 2026 Erik Ruzek
# ESEM with clustered data: base-R reference on the correlation part (single group, delta; tau-hat = s_tau). Source cl_functions.R first.
# A model: L, B = logical patterns of free loadings and paths; P = logical lower-triangle pattern of free factor covariances;
# blk = list of factor indices of each efa block. Every (disturbance) variance is 1. Rotation: oblique geomin per block, input
# = raw block loadings and the disturbance correlations Psi_kk (P-R).
cl_es <- function(L, B, P, blk, eps = 1e-3) {
  LE <- L; for (b in blk) { it <- which(L[, b[1]]); for (i in seq_len(length(b) - 1)) LE[it[i], b[(i + 1):length(b)]] <- FALSE }   # echelon anchors
  PE <- P; PF <- P; for (b in blk) { PE[b, b] <- FALSE; PF[b, b] <- lower.tri(diag(length(b))) }
  ix <- function(a) which(a, arr.ind = TRUE); lab <- function(k, t) if (nrow(k)) paste0(t, k[, 1], "_", k[, 2])
  sp <- function(l, s) list(L = ix(l), B = ix(B), P = ix(s), n = c(sum(l), sum(B), sum(s)), names = c(lab(ix(l), "l"), lab(ix(B), "b"), lab(ix(s), "p")))
  list(p = nrow(L), q = ncol(L), blk = blk, items = lapply(blk, function(b) which(L[, b[1]])), eps = eps, E = sp(LE, PE), F = sp(L, PF), pr = which(lower.tri(diag(nrow(L))), arr.ind = TRUE))
}
cl_es_mat <- function(m, sp, th) {
  L <- matrix(0, m$p, m$q); B <- matrix(0, m$q, m$q); P <- diag(m$q); if (is.complex(th)) { L <- L + 0i; B <- B + 0i; P <- P + 0i }
  n <- cumsum(sp$n); L[sp$L] <- th[seq_len(n[1])]; if (sp$n[2]) B[sp$B] <- th[n[1] + seq_len(sp$n[2])]
  if (sp$n[3]) { z <- th[n[2] + seq_len(sp$n[3])]; P[sp$P] <- z; P[sp$P[, 2:1, drop = FALSE]] <- z }
  list(L = L, B = B, P = P)
}
cl_es_vec <- function(sp, M) c(M$L[sp$L], M$B[sp$B], M$P[sp$P])
cl_es_sig <- function(m, sp, th) { M <- cl_es_mat(m, sp, th); A <- solve(diag(m$q) - M$B); X <- M$L %*% A; (X %*% M$P %*% t(X))[m$pr] }
cl_es_delta <- function(m, sp, th) {                 # analytic d rho / d theta'
  M <- cl_es_mat(m, sp, th); A <- solve(diag(m$q) - M$B); Ph <- A %*% M$P %*% t(A); LP <- M$L %*% Ph; LA <- M$L %*% A; i <- m$pr[, 1]; j <- m$pr[, 2]
  dL <- vapply(seq_len(sp$n[1]), function(z) { r <- sp$L[z, 1]; f <- sp$L[z, 2]; (i == r) * LP[j, f] + (j == r) * LP[i, f] }, i + 0)
  dB <- vapply(seq_len(sp$n[2]), function(z) { r <- sp$B[z, 1]; f <- sp$B[z, 2]; LA[i, r] * LP[j, f] + LA[j, r] * LP[i, f] }, i + 0)
  dP <- vapply(seq_len(sp$n[3]), function(z) { r <- sp$P[z, 1]; f <- sp$P[z, 2]; LA[i, r] * LA[j, f] + LA[i, f] * LA[j, r] }, i + 0)
  cbind(if (sp$n[1]) dL, if (sp$n[2]) dB, if (sp$n[3]) dP)
}
cl_es_fit <- function(m, s, w, th, maxit = 300, tol = 1e-13) {    # Gauss-Newton with a small ridge that vanishes, from th (E coordinates)
  F <- function(t) { r <- tryCatch(s - cl_es_sig(m, m$E, t), error = function(e) NA); v <- sum(w * r^2); if (is.finite(v)) v else Inf }
  f <- F(th); mu <- 1e-3; ok <- FALSE
  for (it in seq_len(maxit)) {
    D <- cl_es_delta(m, m$E, th); g <- drop(crossprod(D, w * (s - cl_es_sig(m, m$E, th)))); H <- crossprod(D, w * D)
    st <- tryCatch(solve(H + mu * diag(diag(H)), g), error = function(e) NULL); if (is.null(st)) return(list(converged = FALSE))
    if (sum(g * st) < tol * max(1, f) && mu < 1e-6) { ok <- TRUE; break }
    f2 <- F(th + st); if (f2 <= f * (1 + 1e-14)) { th <- th + st; f <- f2; mu <- mu / 10; if (mu < 1e-12) mu <- 1e-12 } else mu <- max(mu, 1e-12) * 10
    if (mu > 1e8) break
  }
  D <- cl_es_delta(m, m$E, th); list(th = th, F = f, Delta = D, converged = ok && kappa(D, exact = FALSE) < 1e6)
}
# --- rotation ---------------------------------------------------------------------------------
cl_gm_dQ <- function(L, eps) { z <- L^2 + eps; k <- ncol(L); (2 / k) * L / z * exp(rowSums(log(z)) / k) }
cl_gm_Q <- function(L, eps) sum(exp(rowMeans(log(L^2 + eps))))
cl_gm_rot <- function(A, eps, starts = 10) {         # GPA (Jennrich 2002), best of several starts; returns T with L = A (T')^-1, Phi = T'T
  k <- ncol(A); one <- function(T) { al <- 1; L <- A %*% t(solve(T)); f <- cl_gm_Q(L, eps)
    for (it in 1:2000) { G <- -t(t(L) %*% cl_gm_dQ(L, eps) %*% solve(T)); Gp <- G - T %*% diag(colSums(T * G), k); s <- sqrt(sum(Gp^2)); if (s < 1e-9) break
      al <- 2 * al; for (h in 0:30) { X <- T - al * Gp; T2 <- X %*% diag(1 / sqrt(colSums(X^2)), k); L2 <- A %*% t(solve(T2)); f2 <- cl_gm_Q(L2, eps); if (f - f2 > .5 * s^2 * al) break; al <- al / 2 }
      if (h == 30) break; T <- T2; L <- L2; f <- f2 }
    list(T = T, f = f, s = s) }
  r <- lapply(seq_len(starts), function(i) one(if (i == 1) diag(k) else qr.Q(qr(matrix(rnorm(k * k), k))))); r[[which.min(vapply(r, `[[`, 0, "f"))]]
}
cl_es_map <- function(m, th, Ts, y = NULL) {         # E coordinates and rotations -> F matrices; y = tangent coordinates at Ts
  M <- cl_es_mat(m, m$E, if (is.null(y)) th else th + 0i * th); S <- diag(m$q) + 0 * if (is.null(y)) 0 else 0i; o <- 0
  for (k in seq_along(m$blk)) { b <- m$blk[[k]]; T <- Ts[[k]]
    if (!is.null(y)) { n <- length(b); Y <- matrix(0i, n, n); Y[row(Y) != col(Y)] <- y[o + seq_len(n * (n - 1))]; o <- o + n * (n - 1); T <- T + solve(t(Ts[[k]])) %*% Y }
    S[b, b] <- t(T) }
  Si <- solve(S); list(L = M$L %*% Si, B = S %*% M$B %*% Si, P = S %*% M$P %*% t(S))
}
cl_es_r <- function(m, M) unlist(lapply(seq_along(m$blk), function(k) { b <- m$blk[[k]]; L <- M$L[m$items[[k]], b]
  X <- t(L) %*% cl_gm_dQ(L, m$eps); R <- X - diag(diag(X), length(b)) %*% M$P[b, b]; R[row(R) != col(R)] }))
cl_es_J <- function(m, th, Ts, h = 1e-30) {          # J of ES5 / ES-MB3 / ES-MB6 by complex step of the map and of r; Gamma appears nowhere
  ny <- sum(vapply(m$blk, function(b) length(b) * (length(b) - 1), 0)); y0 <- rep(0i, ny)
  at <- function(t, y) { M <- cl_es_map(m, t, Ts, y); c(cl_es_vec(m$F, M), cl_es_r(m, M)) }
  d <- function(f, n) vapply(seq_len(n), function(i) { e <- rep(0i, n); e[i] <- 1i * h; Im(f(e)) / h }, numeric(length(m$F$names) + ny))
  Gu <- d(function(e) at(th + e, y0), length(th)); Gy <- d(function(e) at(th + 0i, e), ny); a <- seq_along(m$F$names)
  Gu[a, , drop = FALSE] - Gy[a, , drop = FALSE] %*% solve(Gy[-a, , drop = FALSE], Gu[-a, , drop = FALSE])
}
cl_es_align <- function(L, L0) {                     # signed permutation of the columns of L closest to L0
  k <- ncol(L); C <- crossprod(L, L0); pm <- if (k == 2) rbind(1:2, 2:1) else { g <- as.matrix(expand.grid(rep(list(1:k), k))); g[apply(g, 1, function(z) !anyDuplicated(z)), ] }
  b <- pm[which.max(apply(pm, 1, function(z) sum(abs(C[cbind(z, 1:k)])))), ]; S <- matrix(0, k, k); S[cbind(b, 1:k)] <- sign(C[cbind(b, 1:k)]); unname(S)
}
cl_es_rotate <- function(m, th, L0 = NULL, starts = 10) lapply(seq_along(m$blk), function(k) {   # T per block, aligned to L0 if given
  A <- cl_es_mat(m, m$E, th)$L[m$items[[k]], m$blk[[k]]]; T <- cl_gm_rot(A, m$eps, starts)$T
  if (is.null(L0)) T else T %*% cl_es_align(A %*% t(solve(T)), L0[m$items[[k]], m$blk[[k]]]) })
cl_es_std <- function(m, th) {                       # standardized F coordinates: total variances for loadings and paths; disturbance correlations
  M <- cl_es_mat(m, m$F, th); A <- solve(diag(m$q) - M$B); s <- sqrt(diag(A %*% M$P %*% t(A)))
  c((M$L * rep(s, each = m$p))[m$F$L], (M$B * rep(s, each = m$q) / s)[m$F$B], M$P[m$F$P])
}
cl_es_dstd <- function(m, th, h = 1e-30) vapply(seq_along(th), function(i) { e <- rep(0i, length(th)); e[i] <- 1i * h; Im(cl_es_std(m, th + e)) / h }, numeric(length(th)))
# data: total correlation structure of the model at th (F coordinates); a share icc_f of every factor (disturbance) and icc_e of every residual is between clusters
cl_es_data <- function(m, th, n, tau, icc_f, icc_e, rc = 0) {   # rc: residual correlation of items 1 and 7, the same at both levels
  M <- cl_es_mat(m, m$F, th); J <- length(n); id <- rep(seq_len(J), n); N <- length(id); C <- chol(M$P); X <- M$L %*% solve(diag(m$q) - M$B); R <- X %*% M$P %*% t(X)
  z <- (sqrt(icc_f) * matrix(rnorm(J * m$q), J)[id, ] + sqrt(1 - icc_f) * matrix(rnorm(N * m$q), N)) %*% C; ie <- rep(icc_e, length.out = m$p)
  U <- matrix(rnorm(J * m$p), J); V <- matrix(rnorm(N * m$p), N)
  if (rc != 0) { U[, 7] <- rc * U[, 1] + sqrt(1 - rc^2) * U[, 7]; V[, 7] <- rc * V[, 1] + sqrt(1 - rc^2) * V[, 7] }
  e <- sweep(U[id, ], 2, sqrt(ie), "*") + sweep(V, 2, sqrt(1 - ie), "*")
  list(Y = matrix(findInterval(z %*% t(X) + sweep(e, 2, sqrt(1 - diag(R)), "*"), tau) + 1L, N), id = id)
}
# three templates (F coordinates in the order of m$F$names)
cl_es_models <- function(eps = 1e-3) {
  f <- FALSE; pt <- function(r, c, ...) { M <- matrix(FALSE, r, c); for (z in list(...)) M[z[[1]], z[[2]]] <- TRUE; M }
  bl <- function(a) rbind(matrix(rep(c(a, .1), 3), 3, byrow = TRUE), matrix(rep(c(.1, a), 3), 3, byrow = TRUE)) + c(0, .1, -.1, .05, -.05, 0, .05, -.05, 0, 0, .1, -.1)
  o <- list(m = cl_es(pt(9, 3, list(1:6, 1:2), list(7:9, 3)), pt(3, 3, list(3, 1:2)), pt(3, 3), list(1:2), eps)); o$th <- c(bl(.65), .55, .6, .5, .5, .35, .3)
  Z <- matrix(0, 6, 2)
  x <- list(m = cl_es(pt(12, 4, list(1:6, 1:2), list(7:12, 3:4)), pt(4, 4), pt(4, 4, list(3:4, 1:2)), list(1:2, 3:4), eps)); x$th <- c(bl(.65), bl(.6), .3, .4, .2, .2, .4, .3)
  p <- list(m = cl_es(pt(12, 4, list(1:6, 1:2), list(7:12, 3:4)), pt(4, 4, list(3:4, 1:2)), pt(4, 4), list(1:2, 3:4), eps)); p$th <- c(bl(.65), bl(.55), .4, .2, .2, .4, .3, .3)
  list(outside = o, two = x, predicted = p)
}
