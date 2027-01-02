# ---------------------------------------------------------------------------
# dwlsmv fixture generation -- clustered data, vce(cluster id) (spec Module 12, Clustered data).
#
# Writes two simulated datasets, base-R references for every layer (Gamma_C, the deleted estimates, the
# standard errors, nu, T3, F) and lavaan's values where lavaan has them (cluster = , one group; Gamma_C and Stage 1
# without each cluster also with two groups), and three binary items with one pair repaired for an empty cell. The R references come from formulas other than the Mata code's:
# U is formed in full, and nu from the J x J matrix B itself (derivation CL6, CL8, CL9, CL15 to CL18). Stage 1 and
# the deletions are docs/notes/cluster-se/cl_functions.R and scale_functions.R, written for the simulation.
#
# Outputs: fixtures/data/cluster_one.csv (y1-y6, id: 16 unequal clusters, idb: 40), cluster_two.csv (g, id, y1-y5),
#          fixtures/expected/cluster_ref.csv (block, name, row, col, value), fixtures/MANIFEST_cluster_ref.json
#   Rscript fixtures/generate/gen_cluster_ref.R      (from the repository root; about a minute)
#
# SPDX-License-Identifier: GPL-3.0-or-later
# SPDX-FileCopyrightText: 2026 Erik Ruzek
# ---------------------------------------------------------------------------
source(file.path("fixtures", "generate", "00_common.R"))
suppressPackageStartupMessages(library(lavaan))
DIR <- file.path("docs", "notes", "cluster-se")
source(file.path(DIR, "cl_functions.R")); source(file.path(DIR, "scale_functions.R"))
SEED <- 20261230L

# ---- data -----------------------------------------------------------------------------------------------------
set.seed(SEED)
nb  <- rep(c(5, 8, 12, 15), 10)                              # 40 small clusters inside 16 larger ones
big <- rep(1:16, c(10, 5, 4, 3, 2, 2, 2, 2, 2, 2, 1, 1, 1, 1, 1, 1))
one <- local({
  idb <- rep(1:40, nb); id <- big[idb]; N <- length(id); R <- chol(matrix(c(1, .4, .4, 1), 2))
  f <- (sqrt(.15) * matrix(rnorm(32), 16)[id, ] + sqrt(.15) * matrix(rnorm(80), 40)[idb, ] + sqrt(.7) * matrix(rnorm(2 * N), N)) %*% R
  lam <- c(.8, .7, .6, .7, .7, .6); k <- rep(1:2, each = 3)
  e <- sqrt(.1) * matrix(rnorm(40 * 6), 40)[idb, ] + sqrt(.9) * matrix(rnorm(6 * N), N)
  y <- sweep(f[, k], 2, lam, "*") + sweep(e, 2, sqrt(1 - lam^2), "*")
  # labels out of order and with gaps, so that codes and labels differ
  data.frame(id = c(907, 12, 55, 301, 7, 88, 120, 64, 33, 410, 21, 99, 18, 76, 205, 3)[id], idb = 1000 - 7 * idb,
             `colnames<-`(matrix(findInterval(y, c(-.5, .6)), N), paste0("y", 1:6)))[sample(N), ]
})
two <- local({
  n1 <- c(60, 30, 30, 20, 20, 20, 15, 15, 10, 10, 10, 10); n2 <- c(50, 50, 25, 25, 25, 20, 15, 15, 15, 10)
  n <- c(n1, n2); g <- rep(1:2, c(sum(n1), sum(n2))); id <- rep(1:22, n); N <- length(id); lam <- c(.8, .75, .7, .65, .6)
  f <- sqrt(.25) * rnorm(22)[id] + sqrt(.75) * rnorm(N); f <- ifelse(g == 2, .3 + sqrt(1.3) * f, f)
  e <- sqrt(.1) * matrix(rnorm(22 * 5), 22)[id, ] + sqrt(.9) * matrix(rnorm(5 * N), N)
  y <- outer(f, lam) + sweep(e, 2, sqrt(1 - lam^2), "*")
  data.frame(g = g, id = c(31:42, 21:30)[id], `colnames<-`(matrix(findInterval(y, c(-.8, .1, .9)), N), paste0("y", 1:5)))[sample(N), ]
})
rownames(one) <- rownames(two) <- NULL
f1 <- file.path("fixtures", "data", "cluster_one.csv"); f2 <- file.path("fixtures", "data", "cluster_two.csv")
write_csv_lf(one, f1); write_csv_lf(two, f2)

# ---- output --------------------------------------------------------------------------------------------------
out <- list()
put <- function(block, name, x) {
  x <- as.matrix(x); stopifnot(all(is.finite(x)))
  out[[length(out) + 1]] <<- data.frame(block = block, name = name, row = c(row(x)), col = c(col(x)), value = sprintf("%.17g", c(x)))
}
lab <- function(block, name, x) out[[length(out) + 1]] <<- data.frame(block = block, name = name, row = seq_along(x), col = 1, value = x)
rel <- function(a, b) max(abs(a - b)) / max(abs(b))

# ---- formulas, in full matrices --------------------------------------------------------------------------------
nu_r <- function(n, r) { h <- n * (1 + (n - 1) * r); C <- (diag(length(n)) - outer(n / sum(n), rep(1, length(n)))) %*% diag(sqrt(h)); B <- crossprod(C); sum(diag(B))^2 / sum(B^2) }
nu_d <- function(n, d) nu_r(n, if (all(n == 1)) 0 else min(1, max(0, (d - 1) * sum(n) / sum(n * (n - 1)))))
kap  <- function(n) length(n) / (length(n) - 1) * (sum(n) - 1) / sum(n)
stage <- function(Y, id) {                           # one group: everything Stage 1 gives, clusters in sorted order of id
  st <- cl_stage1(Y, max(Y)); u <- sort(unique(id)); cl <- match(id, u); n <- tabulate(cl); stopifnot(st$converged)
  o <- order(cl); S <- cl_deleteone(Y[o, ], cl[o], st, tol = 1e-12)    # ordered, so that its first-seen order is the sorted order
  Z <- sweep(S, 2, colMeans(S)); J <- length(n); N <- sum(n); b <- tcrossprod(colMeans(st$psi))
  list(s = st$s, G = cl_gamma(st$psi), GC = cl_gammacl(st$psi, cl), GJ = N * (J - 1) / J * crossprod(Z) + b, S = S, n = n, N = N, K = max(Y), p = ncol(Y))
}
bdiag <- function(L) { m <- vapply(L, nrow, 1L); A <- matrix(0, sum(m), sum(m)); o <- 0; for (x in L) { i <- o + seq_len(nrow(x)); A[i, i] <- x; o <- o + nrow(x) }; A }
omega <- function(st, what) { N <- sum(vapply(st, `[[`, 0, "N")); bdiag(lapply(st, function(x) x[[what]] / (x$N / N))) }
corr <- function(U, Om, blocks, nu, d) {             # t1, t2, corrected t2, e, f from U and Omega themselves
  M <- U %*% Om; t1 <- sum(diag(M)); t2 <- sum(M * t(M)); a <- t2; v <- 0; bind <- FALSE
  for (g in seq_along(blocks)) { k <- blocks[[g]]; Q <- U[k, k] %*% Om[k, k]; r <- sum(diag(Q)); q <- sum(Q * t(Q)); if (r < 1e-12 * t1) next
    if (nu[g] <= 1 + 1e-8) { bind <- TRUE; v <- v + r^2 / d / nu[g]; next }
    qt <- nu[g]^2 / ((nu[g] - 1) * (nu[g] + 2)) * (q - r^2 / nu[g]); a <- a - q + qt; v <- v + max(qt, r^2 / d) / nu[g] }
  a2 <- if (bind) t1^2 / d else max(a, t1^2 / d); c(t1 = t1, t2 = t2, t2a = a2, e = t1^2 / a2, f = t1^2 / v, floor = a2 == t1^2 / d)
}
blocks_of <- function(st) split(seq_len(sum(lengths(lapply(st, `[[`, "s")))), rep(seq_along(st), lengths(lapply(st, `[[`, "s"))))
inf <- function(D, st) {                             # ACOV / (N - G) and nu per parameter, both methods; T3's traces
  w <- 1 / diag(omega(st, "G")); E <- solve(crossprod(D, w * D)); A <- (w * D) %*% E; b <- blocks_of(st); N <- sum(vapply(st, `[[`, 0, "N"))
  part <- function(what) { O <- omega(st, what); t(vapply(b, function(k) colSums(A[k, , drop = FALSE] * (O[k, k] %*% A[k, , drop = FALSE])), numeric(ncol(D)))) }
  one <- function(what) { v <- part(what); u <- part("G"); nu <- vapply(seq_len(ncol(D)), function(j) { s <- sum(v[, j]); d <- 0
      for (g in seq_along(st)) if (v[g, j] > 1e-12 * s) d <- d + v[g, j]^2 / nu_d(st[[g]]$n, v[g, j] / u[g, j] / if (what == "GC") kap(st[[g]]$n) else 1); s^2 / d }, 0)
    list(se = sqrt(colSums(v) / (N - length(st))), nu = nu) }
  U <- diag(w) - (w * D) %*% E %*% t(w * D); D0 <- nrow(D) - ncol(D)
  list(C = one("GC"), J = one("GJ"), T3 = corr(U, omega(st, "GC"), b, vapply(st, function(x) length(x$n) - 1, 0), D0), df = D0)
}
dtest <- function(D1, D0, st, Td, what) {
  w <- 1 / diag(omega(st, "G")); P <- crossprod(D1, w * D1); h <- solve(crossprod(D1), crossprod(D1, D0)); X <- w * D1
  U <- X %*% (solve(P) - h %*% solve(t(h) %*% P %*% h) %*% t(h)) %*% t(X); b <- blocks_of(st); d <- ncol(D1) - ncol(D0); O <- omega(st, what); O1 <- omega(st, "G")
  tr <- function(M, k) sum(U[k, k] * M[k, k])
  t1 <- sum(U * O); nu <- vapply(seq_along(st), function(g) if (tr(O, b[[g]]) < 1e-12 * t1) NA else if (what == "GC") length(st[[g]]$n) - 1 else nu_d(st[[g]]$n, tr(O, b[[g]]) / tr(O1, b[[g]])), 0)
  z <- corr(U, O, b, nu, d); F <- Td / z[["t1"]]; c(F = F, z["e"], z["f"], p = pf(F, z[["e"]], z[["f"]], lower.tail = FALSE), nu = min(nu, na.rm = TRUE), z[c("t1", "t2", "t2a", "floor")])
}

# ---- one group -----------------------------------------------------------------------------------------------
Y1 <- as.matrix(one[paste0("y", 1:6)]) + 1L; s1 <- list(stage(Y1, one$id)); s1b <- list(stage(Y1, one$idb))
ord1 <- one; ord1[paste0("y", 1:6)] <- lapply(ord1[paste0("y", 1:6)], ordered)
gn <- list(optim.method = "GN", gn.args = list(max_iter = 500L, tol_x = 1e-13, tol_g = 1e-13))
fit1 <- function(m, cl, ...) do.call(sem, c(list(m, ord1, ordered = paste0("y", 1:6), estimator = "WLSMV", std.lv = TRUE, auto.cov.lv.x = TRUE, cluster = cl), gn, list(...)))
eff <- function(st) min(vapply(st, function(x) nu_r(x$n, 1) + 1, 0))
m1 <- "F1 =~ y1 + y2 + y3\nF2 =~ y4 + y5 + y6"
# d1 and d2 are the larger models of the two difference tests: one and two cross-loadings beside the simple structure
MODS <- list(full = m1, d1 = paste0(m1, " + y3"), d2 = paste0(sub("y3", "y3 + y4", m1), " + y3"))
key1 <- function(f) { p <- parTable(f); p <- p[p$free > 0, ]; p <- p[order(p$free), ]
  ifelse(p$op == "=~", paste0(p$rhs, ":", p$lhs), ifelse(p$op == "|", paste0("/", p$lhs, ":cut", sub("t", "", p$rhs)), paste0("/cov(", p$lhs, ";", p$rhs, ")"))) }
Dof <- function(f) lavTech(f, "delta")[[1]]
for (cv in c("id", "idb")) {
  st <- if (cv == "id") s1 else s1b; b <- paste0("one_", cv); fits <- lapply(MODS, fit1, cl = cv); f <- fits$full
  # lavaan's order: thresholds by item, then the correlations in our order (checked by value)
  stopifnot(rel(unlist(lavTech(f, "wls.obs")), st[[1]]$s) < 1e-7, abs(coef(f)[["F1~~F2"]]) < 1)
  N <- st[[1]]$N; LG <- lavTech(f, "gamma")[[1]] * (N - 1) / N; stopifnot(rel(LG, st[[1]]$GC) < 1e-6)
  put(b, "s", st[[1]]$s); put(b, "G", st[[1]]$G); put(b, "GC", st[[1]]$GC); put(b, "GC_lav", LG); put(b, "s_lav", unlist(lavTech(f, "wls.obs"))); put(b, "sdel", st[[1]]$S); put(b, "n", st[[1]]$n); put(b, "eff", eff(st))
  D <- Dof(f); i <- inf(D, st); lab(b, "key", key1(f)); put(b, "Delta", D); put(b, "est", coef(f))
  put(b, "se_C", i$C$se); put(b, "nu_C", i$C$nu); put(b, "se_J", i$J$se); put(b, "nu_J", i$J$nu)
  put(b, "se_lav", sqrt(diag(vcov(f))) * sqrt((N - 1) / N)); put(b, "T3", t(i$T3)); put(b, "df", i$df)
  stopifnot(rel(sqrt(diag(vcov(f))) * sqrt((N - 1) / N), i$C$se) < 1e-5)
  Traw <- (N - 1) * sum((st[[1]]$s - unlist(lavaan:::lav_model_wls_est(f@Model)))^2 / diag(st[[1]]$G)); t3 <- function(t2) cl_T3(Traw, i$df, i$T3[["t1"]], t2)[["T3"]]
  put(b, "Traw", Traw); put(b, "T3_val", c(t3(i$T3[["t2a"]]), t3(i$T3[["t2"]])))
  # lavaan's scaled-shifted statistic, whose traces carry N/(N - 1): rebuilt here from its own Gamma
  k <- N / (N - 1); put(b, "T3_lav", { a <- f@test$scaled.shifted; stopifnot(abs(cl_T3(Traw, i$df, k * i$T3[["t1"]], k^2 * i$T3[["t2"]])[["T3"]] / a$stat - 1) < 1e-5); a$stat }); put(b, "lavfac", k)
  # the baseline: tau free, correlations 0
  r <- st[[1]]$s[-(1:12)]; ix <- 13:27; U <- diag(1 / diag(st[[1]]$G)[ix]); z <- corr(U, st[[1]]$GC[ix, ix], list(1:15), length(st[[1]]$n) - 1, 15); TB <- (N - 1) * sum(r^2 / diag(st[[1]]$G)[ix])
  put(b, "base", t(c(cl_T3(TB, 15, z[["t1"]], z[["t2a"]])[["T3"]], TB)))
  for (m in c("d1", "d2")) { T0 <- (N - 1) * sum((st[[1]]$s - unlist(lavaan:::lav_model_wls_est(fits[[m]]@Model)))^2 / diag(st[[1]]$G)); put(b, paste0("Delta_", m), Dof(fits[[m]])); put(b, paste0("Td_", m), Traw - T0)
    for (w in c("GC", "GJ")) put(b, paste0("F_", m, "_", substr(w, 2, 2)), t(dtest(Dof(fits[[m]]), D, st, Traw - T0, w))) }
}
# lavaan's Stage 1 without each cluster of id
lavs <- function(d, y) { d <- d[y]; d[y] <- lapply(d[y], ordered); f <- lavInspect(lavCor(d, ordered = y, output = "fit", se = "none"), "sampstat"); R <- unclass(f$cov); c(unclass(f$th), R[lower.tri(R)]) }
S <- t(vapply(sort(unique(one$id)), function(c) lavs(one[one$id != c, ], paste0("y", 1:6)), numeric(27))); cat("one: lavaan's deleted estimates against R:", rel(S, s1[[1]]$S), "\n"); put("one_id", "sdel_lav", S)

# EFA: rotated estimates and clustered standard errors, against lavaan with std.ov off (derivation CL12)
fe <- do.call(sem, c(list(paste0("efa('b')*F1 + efa('b')*F2 =~ ", paste0("y", 1:6, collapse = " + ")), ord1, ordered = paste0("y", 1:6), estimator = "WLSMV", std.lv = TRUE,
  auto.cov.lv.x = TRUE, cluster = "idb", rotation = "geomin", rotation.args = list(geomin.epsilon = 1e-4, rstarts = 100L, std.ov = FALSE, order.lv.by = "none")), gn))
pe <- parTable(fe); se <- pe$se * sqrt((nrow(one) - 1) / nrow(one)); w <- which(pe$op == "=~"); put("efa", "lam", cbind(match(pe$rhs[w], paste0("y", 1:6)), match(pe$lhs[w], c("F1", "F2")), pe$est[w], se[w]))
w <- which(pe$op == "~~" & pe$lhs == "F1" & pe$rhs == "F2"); put("efa", "phi", t(c(pe$est[w], se[w])))

# ---- two groups ------------------------------------------------------------------------------------------------
yy <- paste0("y", 1:5); s2 <- lapply(1:2, function(g) stage(as.matrix(two[two$g == g, yy]) + 1L, two$id[two$g == g]))
lev <- function(l) { tt <- l > 0; tl <- l > 1; sc <- l > 2                   # 0 configural, 1 thresholds, 2 metric, 3 scalar; the level syntax of 99e_
  c(paste("f =~", paste(if (tl) sprintf("c(l%1$d,l%1$d)*%2$s", 1:5, yy) else sprintf("c(NA,NA)*%s", yy), collapse = " + ")),
    if (tt) sprintf("%s | %s", yy, vapply(1:5, function(j) paste(sprintf("c(t%1$d_%2$d,t%1$d_%2$d)*t%2$d", j, 1:3), collapse = " + "), "")),
    sprintf("%s ~*~ c(1,%s)*%s", yy, if (tt) "NA" else "1", yy), sprintf("%s ~ c(0,%s)*1", yy, if (tt && !sc) "NA" else "0"),
    sprintf("f ~~ c(1,%s)*f", if (tl) "NA" else "1"), sprintf("f ~ c(0,%s)*1", if (sc) "NA" else "0")) }
ord2 <- two; ord2[yy] <- lapply(ord2[yy], ordered)
fit2 <- lapply(0:3, function(l) do.call(cfa, c(list(paste(lev(l), collapse = "\n"), ord2, group = "g", group.label = 1:2, ordered = yy, estimator = "WLSMV", parameterization = "delta", std.lv = TRUE, cluster = "id", bad.marker.crit = 0), gn)))
names(fit2) <- NAM <- c("configural", "thresholds", "metric", "scalar"); print(vapply(fit2, lavInspect, NA, what = "converged")); stopifnot(vapply(fit2, lavInspect, NA, what = "converged"))
D2 <- lapply(fit2, function(f) { K <- lavaan:::lav_con_eq_basis(f@Model); D <- do.call(rbind, lavTech(f, "delta")); if (is.null(K)) D else D %*% K }); N <- nrow(two); ss <- unlist(lapply(s2, `[[`, "s")); w2 <- 1 / diag(omega(s2, "G"))
stopifnot(rel(unlist(lavTech(fit2[[1]], "wls.obs")), ss) < 1e-7)
T2 <- vapply(fit2, function(f) (N - 2) * sum(w2 * (ss - unlist(lavaan:::lav_model_wls_est(f@Model)))^2), 0)
for (g in 1:2) { b <- paste0("two_", g); x <- s2[[g]]; LG <- lavTech(fit2[[1]], "gamma")[[g]] * (x$N - 1) / x$N; stopifnot(rel(LG, x$GC) < 1e-6)
  put(b, "s", x$s); put(b, "G", x$G); put(b, "GC", x$GC); put(b, "GC_lav", LG); put(b, "s_lav", unlist(lavTech(fit2[[1]], "wls.obs")[g])); put(b, "sdel", x$S); put(b, "n", x$n)
  dg <- two[two$g == g, ]; S <- t(vapply(sort(unique(dg$id)), function(c) lavs(dg[dg$id != c, ], yy), numeric(25))); cat("two,", g, ": lavaan's deleted estimates against R:", rel(S, x$S), "\n"); put(b, "sdel_lav", S) }
put("two", "eff", eff(s2)); put("two", "Traw", T2)
for (m in NAM) { i <- inf(D2[[m]], s2); put("two", paste0("Delta_", m), D2[[m]]); put("two", paste0("T3_", m), t(i$T3)); put("two", paste0("T3val_", m), c(cl_T3(T2[[m]], i$df, i$T3[["t1"]], i$T3[["t2a"]])[["T3"]], cl_T3(T2[[m]], i$df, i$T3[["t1"]], i$T3[["t2"]])[["T3"]])) 
  for (v in c("C", "J")) { put("two", paste0("se_", m, "_", v), i[[v]]$se); put("two", paste0("nu_", m, "_", v), i[[v]]$nu) } }
for (l in 1:3) for (w in c("GC", "GJ")) put("two", paste0("F_", NAM[l + 1], "_", substr(w, 2, 2)), t(dtest(D2[[l]], D2[[l + 1]], s2, T2[[l + 1]] - T2[[l]], w)))
# d = 1, both groups; and a restriction in group 2 only, where group 1 contributes nothing
q <- ncol(D2$metric); D1 <- D2$metric[, -q]; g2 <- which(colSums(abs(D2$configural[1:25, ])) == 0); D3 <- D2$configural[, -g2[1:2]]
put("two", "Delta_x1", D1); put("two", "Delta_x2", D3)
for (w in c("GC", "GJ")) { v <- substr(w, 2, 2); put("two", paste0("F_x1_", v), t(dtest(D2$metric, D1, s2, 5, w))); put("two", paste0("F_x2_", v), t(dtest(D2$configural, D3, s2, 6, w))) }
# nu on its own: sizes, design effects, r at its two limits
ns <- list(c(500, 5, 5), rep(20, 12), c(60, rep(10, 9)), c(3, 1, 1, 1, 9)); k <- 0
for (n in ns) for (d in c(.5, 1.3, 3, 1e4)) { k <- k + 1; put("nu", paste0("n", k), n); put("nu", paste0("d", k), d); put("nu", paste0("v", k), nu_d(n, d)) }

# ---- a repaired pair (CL4, CL17, CS-8) -------------------------------------------------------------------------
# Three binary items, nobody with z1 = 0 and z2 = 1. Every pair is a saturated 2 x 2 table, so rho solves Phi2(a, b; rho) =
# p11, for the repaired pair with .5 added to the empty cell and its diagonal partner and taken from the other two;
# psi weighs with the observed table (dwlsmv-derivations.qmd, sec-o6, reading (a)). cl_stage1() has no repair.
bin1 <- function(Z) {
  N <- nrow(Z); q <- colMeans(Z == 1); a <- qnorm(q); pt <- sweep(sweep((Z == 1) + 0, 2, q), 2, dnorm(a), "/"); pr <- which(lower.tri(diag(ncol(Z))), arr.ind = TRUE)
  sg <- matrix(c(1, -1, -1, 1), 2); rho <- numeric(nrow(pr)); psr <- matrix(0, N, nrow(pr)); rep <- 0
  for (z in seq_len(nrow(pr))) { j <- pr[z, 2]; k <- pr[z, 1]; n <- unclass(table(factor(Z[, j], 1:2), factor(Z[, k], 1:2))); np <- n
    if (any(n == 0)) { stopifnot(sum(n == 0) == 1); np <- n + .5 * sg[n == 0] * sg; rep <- rep + 1 }
    r <- uniroot(function(r) cl_Phi2(a[j], a[k], r) - np[1, 1] / N, c(-.99, .99), tol = 1e-10)$root
    for (i in 1:3) r <- r - (cl_Phi2(a[j], a[k], r) - np[1, 1] / N) / cl_phi2(a[j], a[k], r)
    s <- sqrt(1 - r^2); p11 <- cl_Phi2(a[j], a[k], r); P <- matrix(c(p11, q[k] - p11, q[j] - p11, 1 - q[j] - q[k] + p11), 2)
    u <- sg * cl_phi2(a[j], a[k], r) / P; W <- n / N; ca <- pnorm((a[k] - r * a[j]) / s); cb <- pnorm((a[j] - r * a[k]) / s)
    Ia <- sum(W * u / P * dnorm(a[j]) * rbind(c(ca, 1 - ca), -c(ca, 1 - ca))); Ib <- sum(W * u / P * dnorm(a[k]) * cbind(c(cb, 1 - cb), -c(cb, 1 - cb)))
    rho[z] <- r; psr[, z] <- (u[cbind(Z[, j], Z[, k])] - pt[, j] * Ia - pt[, k] * Ib) / sum(W * u^2) }
  list(s = c(a, rho), psi = cbind(pt, psr), rep = rep)
}
Zb <- cbind(z1 = one$y1 > 0, z2 = one$y1 > 0 & one$y4 > 0, z3 = one$y5 > 0) + 1L; Zc <- cbind(one$y1 > 0, one$y4 > 0, one$y5 > 0) + 1L
a <- bin1(Zc); a2 <- cl_stage1(Zc, 2); stopifnot(a$rep == 0, rel(a$s, a2$s) < 1e-9, rel(a$psi, a2$psi) < 1e-8)       # without a repair: cl_stage1()
a <- bin1(Zb); stopifnot(a$rep == 1); u <- sort(unique(one$id)); cl <- match(one$id, u); n <- tabulate(cl); J <- length(n); N <- sum(n)
dz <- as.data.frame(Zb); dz[] <- lapply(dz, ordered); fz <- suppressWarnings(cfa("f =~ z1 + z2 + z3", dz, ordered = names(dz), estimator = "WLSMV", std.lv = TRUE))
cat("repaired pair: Gamma against lavaan", rel(lavTech(fz, "gamma")[[1]], cl_gamma(a$psi)), "\n"); stopifnot(rel(lavTech(fz, "gamma")[[1]], cl_gamma(a$psi)) < 1e-5)
S <- t(vapply(u, function(c) { b <- bin1(Zb[one$id != c, ]); stopifnot(b$rep == 1); b$s }, numeric(6))); m <- colMeans(a$psi); stopifnot(abs(m[4]) > .01, max(abs(m[-4])) < 1e-9)
put("rep", "s", a$s); put("rep", "G", cl_gamma(a$psi)); put("rep", "GC", cl_gammacl(a$psi, cl)); put("rep", "sdel", S); put("rep", "bar", m)
put("rep", "GJ", N * (J - 1) / J * crossprod(sweep(S, 2, colMeans(S))) + tcrossprod(m))

o <- do.call(rbind, out); a <- grepl("^F_|^T3$|^T3_[cmst]", o$name) & o$col == ifelse(grepl("^F_", o$name), 9, 6)
cat("floor binds in", sum(as.numeric(o$value[a])), "of", sum(a), "tests\n"); stopifnot(any(o$value[a] == "1"), any(o$value[a] == "0"))
f3 <- file.path("fixtures", "expected", "cluster_ref.csv"); write_csv_lf(o, f3)
write_manifest(file.path("fixtures", "MANIFEST_cluster_ref.json"), c(f1, f2, f3), seeds = as.character(SEED),
  extra = list(packages = c(paste("lavaan", packageVersion("lavaan")), R.version.string), sources = c("docs/notes/cluster-se/cl_functions.R", "docs/notes/cluster-se/scale_functions.R")))
cat("effective clusters: id", eff(s1), " idb", eff(s1b), " two groups", eff(s2), "; rows", nrow(o), "\n")
