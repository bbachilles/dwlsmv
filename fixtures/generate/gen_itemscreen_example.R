# ---------------------------------------------------------------------------
# dwlsmv fixture generation -- tier 1: the made-up anxiety items of the itemscreen
# help example (0.11.0; owner 2026-12-31). Data only, no reference values.
#
# Run from the repository root:  Rscript fixtures/generate/gen_itemscreen_example.R
#
# 16 items, 8 for worry and 8 for physical tension, four categories, N = 1,000. Two factors
# correlated .5; each item loads on one. Two pairs share more than their factor: worry2 and
# worry5 (near-identical wording, correlation .92) and tense3 and tense6 (both about sleep, .68).
# How the values and the seed were chosen, with trials: E-132.
#
# Outputs: fixtures/data/itemscreen_example.csv, fixtures/MANIFEST_itemscreen_example.json
#
# SPDX-License-Identifier: GPL-3.0-or-later
# SPDX-FileCopyrightText: 2026 Erik Ruzek
# ---------------------------------------------------------------------------
source(file.path("fixtures", "generate", "00_common.R"))
CSV <- file.path("fixtures", "data", "itemscreen_example.csv")
SEED <- 12L; N <- 1000L
item <- c(paste0("worry", 1:8), paste0("tense", 1:8)); p <- length(item)
load <- c(.66, .61, .64, .62, .60, .60, .65, .63,   .64, .62, .60, .66, .58, .46, .63, .61)
shift <- c(-.1, 0, .1, .2, 0, .15, .05, .1,   -.2, .2, -.05, .3, .1, 0, .15, .05)   # of the thresholds -.6, .5, 1.4
L <- matrix(0, p, 2, dimnames = list(item, NULL)); L[1:8, 1] <- load[1:8]; L[9:16, 2] <- load[9:16]
S <- L %*% matrix(c(1, .5, .5, 1), 2) %*% t(L); diag(S) <- 1
S["worry2", "worry5"] <- S["worry5", "worry2"] <- .92
S["tense3", "tense6"] <- S["tense6", "tense3"] <- .68
stopifnot(min(eigen(S, TRUE, TRUE)$values) > .05)

set.seed(SEED, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
Z <- matrix(rnorm(N * p), N) %*% chol(S)
X <- as.data.frame(sapply(seq_len(p), function(j) findInterval(Z[, j], c(-.6, .5, 1.4) + shift[j]))); names(X) <- item
stopifnot(vapply(X, function(x) identical(sort(unique(x)), 0:3), TRUE), vapply(X, function(x) min(table(x)) >= 30, TRUE))
write_csv_lf(X, CSV)
write_manifest(file.path("fixtures", "MANIFEST_itemscreen_example.json"), CSV, seeds = as.character(SEED))
cat("wrote", CSV, "\n")
