# ---------------------------------------------------------------------------
# dwlsmv fixture generation -- tier 1: reference for itemscreen's column "More strongly tied to the rest"
# (0.11.0; spec Module 12, step 6; spec/derivations/dwlsmv-derivations.qmd @sec-sc-rest, SC12).
#
# Run from the repository root, after gen_itemscreen.R, a few seconds:  Rscript fixtures/generate/gen_itemscreen_tied.R
#
# The reference is the study's own routine: two_items() of docs/notes/item-screening/part-b/rules_b.R, row "observed",
# and what it calls. The definitions are read from the study's files, which are hash-recorded and are not changed.
# Each case records its inputs (Pearson correlations, overlap scores, statuses, N) and, for every pair a < b, atanh R_a
# (za), atanh R_b (zb), the number of the item named (0: about equal) and a bound on |z - reference|.
#
# THE BOUND, set before any comparison with Stata. To first order an error e in every correlation changes R^2 by at most
# e (1 + sum|beta|)^2, beta the weights of the item on its rest; e = 1e-14 (1e-10, the bound of the smoothing check, where
# the matrix was smoothed). Rounding in the inverse adds at most 4 p eps kappa (1 - R^2), kappa the condition number.
# An error d in R^2 is d / (2 R (1 - R^2)) in atanh R; the two items' errors are added and multiplied by sqrt(N).
#
# Cases: the seven data sets of gen_itemscreen.R; clean's matrix at N just below and just above the limit 1.5 for one pair
# (limit_lo, limit_hi), with every second item reversed (reversed), and with a copy of its last item, so that the rest of
# many pairs is not positive definite (twins); five items with a score of exactly .25, just below it, and a pair at the
# bound (aside, notaside, bound); three items whose rest is empty (empty).
#
# Outputs: fixtures/expected/itemscreen_tied.csv, fixtures/MANIFEST_itemscreen_tied.json
#
# SPDX-License-Identifier: GPL-3.0-or-later
# SPDX-FileCopyrightText: 2026 Erik Ruzek
# ---------------------------------------------------------------------------
source(file.path("fixtures", "generate", "00_common.R"))
suppressMessages(library(Matrix))
CSV <- file.path("fixtures", "expected", "itemscreen_tied.csv"); eps <- .Machine$double.eps
PART <- "docs/notes/item-screening"; SRC <- file.path(PART, c("part-a/methods_a.R", "part-b/rules_b.R"))
want <- list(c("recode", "smooth_pd"), c("RULES", "ASIDE", "pd", "multiple", "tie_alone", "two_items"))
for (h in 1:2) { got <- character()
  for (x in as.list(parse(SRC[h]))) if (is.call(x) && identical(x[[1]], as.name("<-")) && as.character(x[[2]])[1] %in% want[[h]]) { eval(x, globalenv()); got <- c(got, as.character(x[[2]])) }
  stopifnot(setequal(got, want[[h]])) }
# two_items() also computes rules that are not used here. The one that fits a network needs part A's compiled routine; without it that rule gives NA
network <- function(...) stop("not used here")

D <- read.csv(file.path("fixtures", "expected", "itemscreen_ref.csv"))
mat <- function(cs, what) { d <- D[D$case == cs & D$quantity == what, ]; p <- D$value[D$case == cs & D$quantity == "p"]; M <- matrix(0, p, p); M[cbind(d$row, d$col)] <- d$value; M + t(M) }
cases <- list()
for (nm in c("clean", "pair", "cluster", "smooth", "unlinked", "none", "three")) { X <- recode(as.matrix(read.csv(file.path("fixtures", "data", paste0("itemscreen_", nm, ".csv")))))
  P <- unname(cor(X)); cases[[nm]] <- list(N = nrow(X), P = P, O = mat(nm, "overlap"), S = 0 * P) }
C0 <- cases$clean; p <- 12
obs <- function(z, a, b) unname(two_items(a, b, diag(nrow(z$P)), z$P, list(A = 0 * z$O, O = z$O), z$N, z$S)["observed", ])
d12 <- diff(rev(obs(C0, 1, 2)))
cases$limit_lo <- modifyList(C0, list(N = (1.5 / d12)^2 * (1 - 1e-8))); cases$limit_hi <- modifyList(C0, list(N = (1.5 / d12)^2 * (1 + 1e-8)))
s <- rep_len(c(1, -1), p); cases$reversed <- modifyList(C0, list(P = C0$P * outer(s, s)))
i <- c(1:p, p); P <- C0$P[i, i]; O <- C0$O[i, i]; O[p, p + 1] <- O[p + 1, p] <- .9; diag(O) <- 0; S <- 0 * P; S[p, p + 1] <- S[p + 1, p] <- 2; cases$twins <- list(N = C0$N, P = P, O = O, S = S)
l <- c(.7, .6, .5, .6, .7); P <- outer(l, l); P[1, 3] <- P[3, 1] <- .6; diag(P) <- 1; O <- matrix(.1, 5, 5); diag(O) <- 0
o <- function(v) { O[1, 3] <- O[3, 1] <- v; O }; b5 <- 0 * P; b5[1, 3] <- b5[3, 1] <- 2
cases$aside <- list(N = 1000, P = P, O = o(.25), S = 0 * P); cases$notaside <- list(N = 1000, P = P, O = o(.25 * (1 - eps)), S = 0 * P); cases$bound <- list(N = 1000, P = P, O = o(.1), S = b5)
cases$empty <- list(N = 1000, P = P[1:3, 1:3], O = matrix(.3, 3, 3) - diag(.3, 3), S = matrix(0, 3, 3))

err <- function(P, j, k) { M <- P[c(j, k), c(j, k)]; v <- eigen(M, TRUE, TRUE)$values; e <- 1e-14
  if (min(v) <= 1e-12) { M <- smooth_pd(M); v <- eigen(M, TRUE, TRUE)$values; e <- 1e-10 }              # near the limit either side may smooth: the larger bound
  b <- solve(M[-1, -1, drop = FALSE], M[-1, 1], tol = 0); r2 <- sum(b * M[-1, 1]); (e * (1 + sum(abs(b)))^2 + 4 * nrow(M) * eps * max(v) / min(v) * (1 - r2)) / (2 * sqrt(r2) * (1 - r2)) }
out <- list(); sm <- ALL <- NULL
for (nm in names(cases)) { z <- cases[[nm]]; p <- nrow(z$P); ij <- t(combn(p, 2)); res <- NULL
  for (r in seq_len(nrow(ij))) { a <- ij[r, 1]; b <- ij[r, 2]; v <- obs(z, a, b); k <- setdiff(seq_len(p), c(a, b)); k <- k[pmax(z$O[a, k], z$O[b, k]) < ASIDE & z$S[a, k] != 2 & z$S[b, k] != 2]
    if (!length(k)) { stopifnot(is.na(v)); res <- rbind(res, c(NA, NA, 0, NA)); next }
    y <- sqrt(z$N) * (v[1] - v[2]); bd <- sqrt(z$N) * (err(z$P, a, k) + err(z$P, b, k)); stopifnot(is.finite(y), is.finite(bd), abs(abs(y) - 1.5) > 2 * bd)      # rounding cannot decide who is named
    res <- rbind(res, c(v, if (y > 1.5) a else if (y < -1.5) b else 0, bd)) }
  num <- function(x) ifelse(is.na(x), "", sprintf("%.17g", x)); f <- function(what, x) data.frame(case = nm, quantity = what, row = ij[, 1], col = ij[, 2], value = num(x))
  out[[nm]] <- rbind(data.frame(case = nm, quantity = c("N", "p"), row = 0, col = 0, value = num(c(z$N, p))), f("pearson", z$P[ij]), f("overlap", z$O[ij]), f("status", z$S[ij]), f("za", res[, 1]), f("zb", res[, 2]), f("named", res[, 3]), f("bound", res[, 4]))
  cat(sprintf("%-9s pairs %2d: first %2d second %2d equal %2d | largest bound on z %.1e\n", nm, nrow(ij), sum(res[, 3] == ij[, 1]), sum(res[, 3] == ij[, 2]), sum(res[, 3] == 0), max(0, res[, 4], na.rm = TRUE)))
  cases[[nm]]$named <- setNames(res[, 3], paste(ij[, 1], ij[, 2])) }
g <- function(nm, q) cases[[nm]]$named[[q]]
stopifnot("the limit decides" = g("limit_lo", "1 2") == 0 && g("limit_hi", "1 2") > 0, "a score of exactly .25 sets an item aside" = !identical(unname(cases$aside$named), unname(cases$notaside$named)),
  "so does the bound, in the same way" = identical(cases$bound$named, cases$aside$named), "empty rest" = cases$empty$named == 0, "reversing items changes nothing" = identical(cases$reversed$named, cases$clean$named))
write_csv_lf(do.call(rbind, out), CSV)
write_manifest(file.path("fixtures", "MANIFEST_itemscreen_tied.json"), CSV, seeds = "none: no random numbers",
  extra = list(packages = c(R.version.string, paste("Matrix", packageVersion("Matrix"), "(nearPD)"), paste(basename(SRC), "md5", unname(tools::md5sum(SRC))))))
cat("wrote", CSV, "\n")
