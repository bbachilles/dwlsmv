# ---------------------------------------------------------------------------
# dwlsmv fixture generation -- tier 1: data and reference values for itemscreen
# (0.11.0; spec Module 12, "Item screening and the network graph";
# spec/derivations/dwlsmv-derivations.qmd @sec-screen).
#
# Run from the repository root, about a minute:  Rscript fixtures/generate/gen_itemscreen.R
#
# WHAT IT CERTIFIES (docs/prereg-template.md 3a), each layer with its own reference
#   smoothing  Matrix::nearPD(corr = TRUE, keepDiag = TRUE), version in the manifest: the values and the number of steps
#   network    the routine of @sec-screen (sc_net, base R), with its certificate delta (SC3). The certificate and
#              not the routine is what makes it a reference: every link is within 2 delta/(1 - delta) of the exact one
#   choice     level and gamma by @sec-screen's rule. The gap to the second smallest EBIC is asserted, so that the
#              reference's own error cannot decide the level
#   scores     @sec-screen's sc_wto from those links
#   Not certified: the correlations. The matrix each case starts from is recorded, and the tests start from it.
#   Those of the data cases are two-step polychorics computed here, only so that the matrices are realistic.
#
# Conditions asserted, so that no case is vacuous: see `want` below.
#
# Outputs: fixtures/data/itemscreen_<case>.csv, fixtures/expected/itemscreen_ref.csv,
#          fixtures/MANIFEST_itemscreen.json
#
# SPDX-License-Identifier: GPL-3.0-or-later
# SPDX-FileCopyrightText: 2026 Erik Ruzek
# ---------------------------------------------------------------------------
source(file.path("fixtures", "generate", "00_common.R"))
QMD <- file.path("spec", "derivations", "dwlsmv-derivations.qmd")
CSV <- file.path("fixtures", "expected", "itemscreen_ref.csv")

# the functions of the chunks sc-core, sc-5 and sc-smooth, not their checks
q <- readLines(QMD, encoding = "UTF-8", warn = FALSE)
for (ch in c("sc-core", "sc-5", "sc-smooth")) {
  a <- which(q == paste0("```{r ", ch, "}")); stopifnot(length(a) == 1)
  b <- a + which(q[-seq_len(a)] == "```")[1]
  for (x in as.list(parse(text = q[(a + 1):(b - 1)])))
    if (is.call(x) && identical(x[[1]], as.name("<-")) && is.call(x[[3]]) && identical(x[[3]][[1]], as.name("function"))) eval(x, globalenv())
}
rng <- function(seed) set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")

# two-step polychoric: thresholds from the margins, then the root of the score in rho
poly <- function(x, y) {
  n <- table(x, y); N <- sum(n); a <- qnorm(cumsum(rowSums(n))[-nrow(n)] / N); b <- qnorm(cumsum(colSums(n))[-ncol(n)] / N)
  A <- c(-Inf, a, Inf); B <- c(-Inf, b, Inf)
  cell <- function(f) { G <- outer(seq_along(A), seq_along(B), Vectorize(function(i, j) f(A[i], B[j]))); G[-1, -1] - G[-nrow(G), -1] - G[-1, -ncol(G)] + G[-nrow(G), -ncol(G)] }
  score <- function(r) sum(ifelse(n > 0, n * cell(function(s, t) if (is.finite(s) && is.finite(t)) phi2(s, t, r) else 0) / cell(function(s, t) Phi2(s, t, r)), 0))
  uniroot(score, c(-.98, .98), tol = 1e-13)$root
}
polymat <- function(X) { p <- ncol(X); R <- diag(p); for (i in 2:p) for (j in 1:(i - 1)) R[i, j] <- R[j, i] <- poly(X[, i], X[, j]); R }
cut5 <- function(Z) (Z > -1) + (Z > -.3) + (Z > .4) + (Z > 1.1)
draw <- function(S, N, seed) { rng(seed); matrix(rnorm(N * ncol(S)), N) %*% chol(S) }
clus <- function(S, i, r) { for (a in i) for (b in i) if (a != b) S[a, b] <- r; S }
pad <- function(S) { p <- nrow(S) + 1; R <- diag(p); R[-p, -p] <- S; R }

dat <- list(
  clean    = cut5(draw(sc_pop(3, 4, c(.7, .6, .75, .65), .4), 600, 97001)),
  pair     = cut5(draw(sc_pop(2, 5, c(.7, .7, .6, .65, .55), .5, .6), 600, 97002)),
  cluster  = cut5(draw(clus(sc_pop(2, 6, .6, .4), 1:3, .65), 800, 97003)),
  smooth   = (draw(sc_pop(2, 5, .85, .5, .6), 60, 97014) > .3) * 1,
  unlinked = cut5(draw(pad(sc_pop(2, 4, .8, .3)), 3000, 97005)),
  none     = cut5(draw(sc_pop(1, 8, .5), 2000, 97006)),
  three    = cut5(draw(sc_pop(1, 3, c(.8, .7, .6)), 500, 97007)))
R5 <- diag(5); R5[upper.tri(R5)] <- c(.9, .8, .2, -.3, .4, .5, .2, .1, .7, -.4); R5 <- R5 + t(R5) - diag(5)
R9 <- diag(9); R9[1:5, 1:5] <- R5; R9[6, 7] <- R9[7, 6] <- 1 - 2e-6; R9[8, 9] <- R9[9, 8] <- 1 - 1e-5   # @sec-sc-smooth: 100 steps
mats <- list(                                                     # N, matrix
  gamma25  = list(140, sc_pop(1, 6, c(.8, .7, .75, .6, .7, .22))),
  gamma0   = list(110, sc_pop(1, 6, c(.8, .7, .75, .6, .7, .22))),
  negative = list(500, matrix(c(1, .8, .8, .8, 1, .35, .8, .35, 1), 3)),
  near5    = list(400, R5),
  near9    = list(400, R9))
cases <- c(lapply(dat, function(X) list(nrow(X), polymat(X))), mats)

one <- function(nm) {
  N <- cases[[nm]][[1]]; R <- cases[[nm]][[2]]; p <- nrow(R); low <- min(eigen(R, TRUE, TRUE)$values); S <- R; steps <- 0
  if (low <= .Machine$double.eps) {
    z <- Matrix::nearPD(R, corr = TRUE, ensureSymmetry = TRUE, keepDiag = TRUE); S <- as.matrix(z$mat); S <- (S + t(S)) / 2; steps <- z$iterations
  }
  P <- sc_path(S, tol = 1e-9); stopifnot(P$conv)
  ch <- sc_choose(P, N); lev <- ch[["level"]]
  e <- sc_ebic(P, N, ch[["gamma"]], p); gap <- sort(e)[2] - min(e)
  s <- sc_net(S, P$lam[lev], K = P$K[[lev]], tol = 1e-11, cap = 2000)
  if (!s$conv) s <- sc_net(S, P$lam[lev], K = P$K[[lev]], tol = 1e-9, cap = 2000)   # a nearly singular matrix
  stopifnot(s$conv, identical(s$K != 0, P$K[[lev]] != 0))
  A <- sc_link(s$K); O <- sc_wto(A); O <- (O + t(O)) / 2
  list(N = N, p = p, R = R, S = S, low = low, steps = steps, level = lev, gamma = ch[["gamma"]], lambda = P$lam[lev], ebic = e[lev], delta = s$delta, gap = gap, A = A, O = O)
}
options(warn = 1)
res <- parallel::mclapply(names(cases), one, mc.cores = if (.Platform$OS.type == "windows") 1 else 4)
names(res) <- names(cases)
bad <- vapply(res, inherits, TRUE, "try-error"); if (any(bad)) stop(paste(names(res)[bad], unlist(res[bad]), collapse = "\n"))

out <- list()
for (nm in names(res)) {
  z <- res[[nm]]; u <- z$O[upper.tri(z$O)]
  cat(sprintf("%-9s N %4d p %2d eig %8.4f steps %3d level %3d gamma %.2f gap %.1e delta %.1e | high %d mod %d some %d top %.3f | no links: %s | negative links %d\n", nm, z$N, z$p, z$low, z$steps,
    z$level, z$gamma, z$gap, z$delta, sum(u >= .3), sum(u >= .25 & u < .3), sum(u >= .2 & u < .25), max(u), paste(which(colSums(z$A != 0) == 0), collapse = " "), sum(z$A[upper.tri(z$A)] < 0)))
  stopifnot(z$gap > 1e-3, min(abs(outer(u, c(.2, .25, .3), "-"))) > 1e-5)
  lt <- which(lower.tri(z$R), arr.ind = TRUE); f <- function(M, what) data.frame(case = nm, quantity = what, row = lt[, 1], col = lt[, 2], value = sprintf("%.17g", M[lt]))
  sc <- c(N = z$N, p = z$p, eigmin = z$low, steps = z$steps, level = z$level, gamma = z$gamma, lambda = z$lambda, ebic = z$ebic, delta = z$delta)
  out[[nm]] <- rbind(data.frame(case = nm, quantity = names(sc), row = 0, col = 0, value = sprintf("%.17g", sc)), f(z$R, "r"), if (z$steps > 0) f(z$S, "smooth"), f(z$A, "link"), f(z$O, "overlap"))
}
lk <- function(nm) which(colSums(res[[nm]]$A != 0) == 0); up <- function(M) M[upper.tri(M)]
want <- c(
  "clean: positive definite, all linked" = res$clean$low > 0 && !length(lk("clean")),
  "pair: the built-in pair leads and is high" = which.max(up(res$pair$O)) == 1 && res$pair$O[1, 2] >= .3,
  "cluster: its three pairs are listed" = all(up(res$cluster$O[1:3, 1:3]) >= .2),
  "smooth: not positive definite, binary" = res$smooth$low < -.01 && res$smooth$steps > 0,
  "smooth: no empty cell in any pair, so nothing is repaired" = all(combn(10, 2, function(i) min(table(dat$smooth[, i[1]], dat$smooth[, i[2]]))) > 0),
  "unlinked: item 9 only, at gamma 0" = identical(as.numeric(lk("unlinked")), 9) && res$unlinked$gamma == 0,
  "none: no pair at .20" = max(res$none$O) < .2,
  "gamma25 and gamma0: lowered, and every item linked" = res$gamma25$gamma == .25 && res$gamma0$gamma == 0 && !length(c(lk("gamma25"), lk("gamma0"))),
  "negative: a negative link" = min(res$negative$A) < -.1,
  "near9 uses all 100 steps" = res$near9$steps == 100)
print(want); stopifnot(want)

files <- character()
for (nm in names(dat)) {
  X <- as.data.frame(dat[[nm]] * 1); names(X) <- paste0("q", seq_along(X)); fl <- file.path("fixtures", "data", paste0("itemscreen_", nm, ".csv"))
  write_csv_lf(X, fl); files <- c(files, fl)
}
write_csv_lf(do.call(rbind, out), CSV)
write_manifest(file.path("fixtures", "MANIFEST_itemscreen.json"), c(files, CSV), seeds = "97001 to 97007 and 97014 (data cases); the matrix cases use no random numbers",
  extra = list(packages = c(R.version.string, paste("Matrix", packageVersion("Matrix"), "(nearPD)"), paste("qmd md5", unname(tools::md5sum(QMD)), "chunks sc-core, sc-5, sc-smooth, functions only"))))
cat("wrote", CSV, "\n")
