# ---------------------------------------------------------------------------
# dwlsmv fixture generation -- EGAnet reference for itemscreen (0.11.0; spec Module 12, "Item screening and the
# network graph", Checks, last row): network, level and overlap scores of UVA() from the same correlations.
#
# Run from the repository root, on a machine with EGAnet 2.5.0 (GitHub, bce5f9a2):
#   1  in Stata:  do tools/export_itemscreen_r.do <file outside the repository>
#   2  Rscript fixtures/generate/gen_itemscreen_eganet.R <that file> [library folder with EGAnet]
#
# The input is itemscreen's own r(R), or r(R_smooth), so what is compared is the network, the choice of the penalty
# and the scores, not the correlations. The input is written into the output beside EGAnet's values; the test
# asserts that r(R) is still the matrix EGAnet was given before it compares anything else.
# EGAnet's solver has a loose stopping rule and gives no bound, so this is agreement with the program people use,
# not a certificate. The certified values are in itemscreen_ref.csv (gen_itemscreen.R).
#
# Output: fixtures/expected/itemscreen_eganet.csv, fixtures/MANIFEST_itemscreen_eganet.json
#
# SPDX-License-Identifier: GPL-3.0-or-later
# SPDX-FileCopyrightText: 2026 Erik Ruzek
# ---------------------------------------------------------------------------
source(file.path("fixtures", "generate", "00_common.R"))
arg <- commandArgs(TRUE); stopifnot(length(arg) >= 1, file.exists(arg[1]))
if (length(arg) > 1) .libPaths(c(arg[2], .libPaths()))
suppressMessages(library(EGAnet)); stopifnot(packageVersion("EGAnet") == "2.5.0")
sha <- packageDescription("EGAnet")[["RemoteSha"]]; if (is.null(sha)) sha <- "not recorded"
CSV <- file.path("fixtures", "expected", "itemscreen_eganet.csv")
hush <- function(x) suppressWarnings(suppressMessages(x))

D <- read.csv(arg[1], strip.white = TRUE); stopifnot(setequal(unique(D$case), c("clean", "pair", "cluster", "smooth", "unlinked", "none", "three")))
out <- list()
for (nm in unique(D$case)) {
  d <- D[D$case == nm, ]; p <- d$p[1]; n <- d$N[1]; stopifnot(nrow(d) == p * (p - 1) / 2, !anyNA(d))
  S <- diag(p); S[cbind(d$row, d$col)] <- d$value; S[cbind(d$col, d$row)] <- d$value
  dimnames(S) <- rep(list(paste0("q", seq_len(p))), 2)
  A <- hush(network.estimation(S, n = n, model = "glasso", verbose = FALSE))
  # from UVA()'s own network: it lowers gamma while an item has no link, network.estimation() alone does not
  U <- hush(UVA(S, n = n, seed = 1, verbose = FALSE)); m <- attr(U$network, "methods"); lam <- m[["lambda"]]; gam <- m[["gamma"]]
  if (length(lam) != 1 || !is.numeric(lam) || length(gam) != 1 || !is.numeric(gam)) { str(m); stop("lambda or gamma not where this script looks for it") }
  mx <- max(abs(S[upper.tri(S)])); lev <- 1 - 99 * log10(lam / mx)                 # lambda_i = mx * .1^((i - 1)/99)
  if (abs(lev - round(lev)) > 1e-6) stop(nm, ": lambda is not on the path, level ", lev)
  W <- as.matrix(U$wto$matrix); B <- as.matrix(U$network); A <- unclass(as.matrix(A))
  stopifnot(identical(dim(W), dim(S)), identical(dim(B), dim(S)), max(abs(A - B)) < 1e-12)     # UVA() used this network
  lt <- which(lower.tri(S), arr.ind = TRUE); f <- function(M, what) data.frame(case = nm, quantity = what, row = lt[, 1], col = lt[, 2], value = sprintf("%.17g", M[lt]))
  sc <- c(N = n, p = p, smoothed = d$smoothed[1], level = round(lev), gamma = gam)
  out[[nm]] <- rbind(data.frame(case = nm, quantity = names(sc), row = 0, col = 0, value = sprintf("%.17g", sc)), f(S, "input"), f(A, "link"), f(W, "overlap"))
  cat(sprintf("%-9s N %4d p %2d level %3d gamma %.2f largest score %.3f\n", nm, n, p, round(lev), gam, max(W[lower.tri(W)])))
}
write_csv_lf(do.call(rbind, out), CSV)
write_manifest(file.path("fixtures", "MANIFEST_itemscreen_eganet.json"), CSV, seeds = "none used by the comparison (UVA() is called with seed = 1)",
  extra = list(packages = c(R.version.string, paste("EGAnet", packageVersion("EGAnet"), "commit", sha), paste("input md5", unname(tools::md5sum(arg[1]))))))
cat("wrote", CSV, "\n")
