# ---------------------------------------------------------------------------
# Drafted by a read-only agent (Release D, session D9, 2026-12-17). Reviewed against
# E-127 (committed before any run) and executed by the main
# session from the repository root 2026-12-17 (R 4.6.0, Mplus 8.10), after
# gen_esem_mb_lavaan.R: all eight cases "reference written", stop-6 largest ratio 0.003 (mbz),
# the per-block alignment cross-check against the committed lavaan fixture held in every
# block, label sets equal to lavaan's; no change by the main session.
#
# dwlsmv fixture generation -- tier 3: Mplus 8.10 references for multi-block ordinal
# ESEM (Release D, session D9). Specification, fixed before the first run:
# E-127 (commit feeaa9c0),
# carrying C4 over unchanged: C4's Mplus tolerances (E-122, with their
# G2 amendment) and C4's alignment rule (E-122). Template:
# fixtures/generate/gen_esem_mplus.R (C4); its text is restated where marked.
#
# The eight D8 cases (gen_esem_mb_data.R; MANIFEST_esem_mb_data.json): mbf mbz mbi mbr
# mbp mbc mbo mbg, N 5000, 4 categories. Each case is run twice: the original item order
# and the permuted order (items reversed within each block and within each outside
# factor; block order and factor names fixed; an item of two groups once, at the place the
# first group in declaration order gives it). This file RECORDS what Mplus produced. Whether
# it agrees with lavaan is not decided here (spec.md, "Not in D9").
#
# Mplus input (explicit item lists everywhere; E-122):
#   ESTIMATOR = WLSMV; PARAMETERIZATION = DELTA; ROTATION = GEOMIN (OBLIQUE eps), ONE eps
#   per case, never per block (spec.md [D9 choice]: 1e-4, and 1e-3 for mbc; neither Mplus
#   nor lavaan takes a per-block eps); ROWSTANDARDIZATION = CORRELATION; RSTARTS = 30;
#   CONVERGENCE = 1e-7 (owner G2; asserted from the output);
#   block k "Fa-Fb BY <block items> (*k);"; each outside factor "G BY first* others; G@1;"
#   (lavaan's std.lv = TRUE: every loading free; variance, or disturbance variance of an
#   endogenous factor, fixed at 1); paths "F3 ON F1 F2;" (one line per predicted factor);
#   free covariances between two different groups "F3 WITH F1 F2;" (within-block covariances
#   are Mplus's own default and are not written); fixed-0 covariances between blocks
#   "F1-F2 WITH F3-F4@0;"; residual covariances "y2 WITH y8;".
#   OUTPUT: TECH1 TECH3; SAVEDATA: RESULTS ARE x.res; TECH3 IS x.t3.
#
# STOPS (tolerances.md, "Generator stops" and "Outcomes per case"), unchanged. A stop is
# PER CASE: the case gets the outcome "no reference" (status row with the reason, the
# measured check rows, nothing for est/se/vcov, the verbatim reason in the manifest) and the
# run goes on. Global: the self-tests, a missing Mplus executable, a wrong Mplus version, a
# data file whose md5 differs from MANIFEST_esem_mb_data.json, a restated declaration that
# differs from gen_esem_mb_data.R.
#   1  output lacks THE MODEL ESTIMATION TERMINATED NORMALLY, contains the
#      standard-errors-could-not-be-computed text or any *** ERROR / *** FATAL ERROR, or
#      the .res / .t3 file is missing;
#   2  any WARNING in the output;
#   3  TECH1 (rotated solution): every item has its tau entries and the expected number
#      of thresholds (categorical, no free NU); the input lines are <= 90 characters;
#   4  mapping: parameter labels from the ROTATED TECH1 numbering, each saved RESULTS
#      value rounds to the printed three-decimal estimate (and S.E.), the square roots of
#      the rotated TECH3 diagonal equal the saved SEs to 1e-6 relative. The .res file is
#      in TECH1 matrix order (TAU, LAMBDA, THETA, BETA, PSI): item WITH (mbr) comes before
#      BETA and PSI. Values are read by TECH1 number, never by position in MODEL RESULTS;
#   5  closed_class_mb() on the declared pattern (esem_mb_common.R); the Mplus label set
#      equals the declared set exactly (nothing extra, nothing missing); parameters fixed
#      at 0 in MODEL RESULTS (mbz) equal the declared fixed set exactly;
#   6  permuted order: after both fits are canonicalised and expressed in the original
#      labels, every estimate, SE and T3 meets |a - b| <= 1e-4 + 1e-3 |b|, original
#      order as b; df exact.
# Alignment (spec.md, "Alignment"): dwlsmv_canon() (copied verbatim from gen_esem_lavaan.R)
# is applied to EACH BLOCK separately, on that block's own raw rows (shared items
# included). The signed permutation is block-diagonal and acts on exactly the labels that
# involve a block factor, with the product of the signs of every block factor in the label
# (loadings, within-block Psi, cross-block covariances, block-to-block paths, block<->outside
# paths and covariances); the same rows and columns of the TECH3 covariance get the same
# treatment. Every other label maps to itself with sign +1; the partition is asserted.
# The exhaustive signed-permutation search runs per block as a cross-check only (against
# lavaan's block loadings in the committed fixture, and original vs permuted Mplus fit);
# a different pick stops the case.
#
# Environment:
#   DWLSMV_MPLUS_DIAG=1   run every case, print each outcome, and NEVER write a fixture
#                         (the run ends with an error).
#   DWLSMV_MPLUS_KEEP=dir copy each run's .inp/.out/.res/.t3 to dir (also on a stop).
#   MPLUS_EXE             optional path to the Mplus executable.
#   DWLSMV_D9_OUTDIR=dir  write the three outputs to dir instead of fixtures/ (scratch runs).
#   DWLSMV_D9_CASES=a,b   run only these cases (needs DWLSMV_D9_OUTDIR).
#   DWLSMV_D9_LAVDIR=dir  read the lavaan fixtures from dir (scratch tests; needs DWLSMV_D9_OUTDIR)
#   DWLSMV_D9_NOLAV=1     the lavaan fixture is absent on purpose: skip its cross-check
#                         (needs DWLSMV_D9_OUTDIR). Without it a missing
#                         fixtures/expected/lavaan_esem_mb.csv stops the run, as in C4.
#
# Output
#   fixtures/expected/mplus_esem_mb.csv       long: case, quantity, label, value
#     est, se    every free parameter, lavaan's label spelling (F1=~y1, F3~F1, F4~~F3,
#                y8~~y2, y1|t1), canonical column order within each block
#     test       T3 (Mplus's WLSMV chi-square), df
#     fit        rmsea, cfi, tli (diagnostics)
#     rot        eps, N, Q_b<k> (geomin criterion at Mplus's canonical rows of block k, raw)
#     order      index_b<k>_F<j>, minabs_over_sqrteps_b<k> (canonical columns)
#     status     reference = 1, or "no reference: <reason>" = 0 (then no est/se/test rows)
#     check      canon_*_b<k>*, lav_*_b<k>, orderpair_*_b<k> (signed permutation, key-1
#                values, margins, best and second-best max|dLambda| of the per-block
#                searches), order_* (permuted-vs-original ratios), perm_T3, perm_df,
#                tech3_se_maxrel, scope_*, n_free*
#   fixtures/expected/mplus_esem_mb_vcov.csv  long: case, row, col, value; lower triangle
#                (incl. diagonal) of the rotated TECH3 covariance in the canonical frame,
#                in lavaan_esem_mb_vcov.csv's parameter order when that file is present
#   fixtures/MANIFEST_mplus_esem_mb.json      versions, settings, md5 of every .inp/.out
#
# Run from the repository root:  Rscript fixtures/generate/gen_esem_mb_mplus.R
# ---------------------------------------------------------------------------
#
# SPDX-License-Identifier: GPL-3.0-or-later
# SPDX-FileCopyrightText: 2026 Erik Ruzek

source(file.path("fixtures", "generate", "00_common.R"))
source(file.path("fixtures", "generate", "esem_mb_common.R"))
esem_selftest_closed_class_mb()

GEN_DIR  <- file.path("fixtures", "generate")
DATA_DIR <- file.path("fixtures", "data")
DEF_OUT  <- file.path("fixtures", "expected")
OUT_ENV  <- Sys.getenv("DWLSMV_D9_OUTDIR")
REDIRECT <- nzchar(OUT_ENV)
OUT <- if (REDIRECT) OUT_ENV else DEF_OUT
if (REDIRECT) dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
MAN <- if (REDIRECT) file.path(OUT, "MANIFEST_mplus_esem_mb.json") else
  file.path("fixtures", "MANIFEST_mplus_esem_mb.json")
CASES_ENV <- Sys.getenv("DWLSMV_D9_CASES")
NOLAV <- nzchar(Sys.getenv("DWLSMV_D9_NOLAV"))
if ((nzchar(CASES_ENV) || NOLAV || nzchar(Sys.getenv("DWLSMV_D9_LAVDIR"))) && !REDIRECT)
  stop("DWLSMV_D9_CASES / DWLSMV_D9_NOLAV need DWLSMV_D9_OUTDIR: a partial run never writes fixtures/")

MPLUS_BANNER <- "Mplus VERSION 8.10"
RSTARTS  <- 30L
# Quasi-Newton derivative convergence criterion. Owner decision G2 (2026-12-04), CHOSEN AFTER
# MEASURING: at Mplus's default 5e-5 case ii stopped at a different point per item order; from 1e-6
# on every order reached one function value (E-122, G3 result). 1e-7 = one decade of margin.
CONV     <- 1e-7
ROWSTD   <- "CORRELATION"
TOL_ABS  <- 1e-4          # tolerances.md, deciding criterion: |a - b| <= 1e-4 + 1e-3 |b|
TOL_REL  <- 1e-3
TOL_T3SE <- 1e-6          # tolerances.md stop 4: sqrt(diag rotated TECH3) vs saved SE, relative
DIAG <- nzchar(Sys.getenv("DWLSMV_MPLUS_DIAG"))
KEEP <- Sys.getenv("DWLSMV_MPLUS_KEEP")
# A failed condition is a per-case STOP (outcome "no reference", tolerances.md "Outcomes per
# case"); only the self-tests, the Mplus executable, a wrong Mplus version and the restated-
# text checks stop the run.
chk <- function(ok, what) {
  if (!isTRUE(ok)) stop(what, call. = FALSE)
  invisible(ok)
}
global_stop <- function(msg) stop(structure(class = c("global_stop", "error", "condition"),
                                            list(message = msg, call = NULL)))
sanitize <- function(s) substr(gsub("[,\"\r\n]+", ";", paste(s, collapse = " / ")), 1, 400)
mkrow <- function(nm, q, lab, v)
  data.frame(case = nm, quantity = q, label = lab, value = as.numeric(v), stringsAsFactors = FALSE)
ratio <- function(a, b) abs(a - b) / (TOL_ABS + TOL_REL * abs(b))

# ---------------------------------------------------------------------------------------
# Restated from fixtures/generate/gen_esem_lavaan.R (via gen_esem_mplus.R lines 150-172).
# The chunks below are COPIED VERBATIM and compared at run time with the text of
# gen_esem_lavaan.R (same_as_lavaan_source below): drift in either file stops the run.
# make_pos is NOT restated: the multi-block case has its own (below).
# ---------------------------------------------------------------------------------------

lab_of <- function(op, lhs, rhs, pos) {
  if (op == "|")  return(paste0(lhs, "|", rhs))
  if (op == "=~") return(paste0(lhs, "=~", rhs))
  if (op == "~")  return(paste0(lhs, "~", rhs))
  if (op == "~~") {
    k <- c(lhs, rhs); k <- k[order(-pos[k])]
    return(paste0(k[1], "~~", k[2]))
  }
  stop("unexpected free parameter operator: ", op)
}

# --- gen_esem_lavaan.R line 319 (geomin criterion)
geomin_Q <- function(L, eps) sum(exp(rowSums(log(L^2 + eps)) / ncol(L)))

# --- gen_esem_lavaan.R lines 350-356
perms <- function(n) {
  if (n == 1) return(matrix(1L, 1, 1))
  do.call(rbind, lapply(seq_len(n), function(i) {
    sub <- perms(n - 1); rest <- setdiff(seq_len(n), i)
    cbind(i, matrix(rest[sub], nrow(sub)))
  }))
}
fmt17 <- function(x) sprintf("%.17g", x)

# --- dwlsmv's canonical sign and column order (spec Module 12, "Sign and column order") ---
# gen_esem_lavaan.R lines 359-429, verbatim: dwlsmv_canon() and its self-test
# Lb: the block's loadings, rows in the block's own item-list order (shared items included),
# one column per block factor. Phi_bb is reflected and permuted with it.
#  (1) reflect a column whose loading sum is negative (a sum of exactly 0 is NOT reflected);
#  (2) order the columns by exact keys, a later key consulted only when every earlier one is
#      equal: key 1 the index statistic ascending (mean row index of the loadings with
#      |l| >= 0.8 max|l| in the column); key 2 the sum of squared loadings, descending;
#      key 3 the columns item by item from item 1, the larger loading first;
#      key 4 (identical columns) and Gate C's key 5 are never reached here: stop if a pair
#      is identical.
# Returns perm (canonical column k is old column perm[k]), signs (applied to old column
# perm[k]), decided (the key that decided each adjacent pair of the canonical order), key1
# (in canonical order), sums (column sums BEFORE reflection, in the input order), and the
# canonical Lb and Phi. `.mut` switches a deliberate mutation, for the self-test only.
dwlsmv_canon <- function(Lb, Phi_bb = NULL, .mut = "none") {
  m <- ncol(Lb)
  sums <- colSums(Lb)
  refl <- if (.mut == "sign_ge") sums <= 0 else sums < 0     # mutation: zero sum reflected
  sg   <- ifelse(refl, -1, 1)
  L2   <- sweep(Lb, 2, sg, "*")
  key1 <- vapply(seq_len(m), function(j) mean(which(abs(L2[, j]) >= 0.8 * max(abs(L2[, j])))), numeric(1))
  key2 <- colSums(L2^2)
  # returns c(-1 or +1, deciding key): -1 when column a comes first
  cmp <- function(a, b) {
    k1 <- if (.mut == "key1desc") -1 else 1                   # mutation: key 1 descending
    if (key1[a] != key1[b]) return(c(if (k1 * key1[a] < k1 * key1[b]) -1 else 1, 1))
    if (key2[a] != key2[b]) return(c(if (key2[a] > key2[b]) -1 else 1, 2))
    d <- which(L2[, a] != L2[, b])
    if (length(d)) return(c(if (L2[d[1], a] > L2[d[1], b]) -1 else 1, 3))
    stop("dwlsmv_canon: two block columns are identical (key 4); not reachable here")
  }
  ord <- seq_len(m)                                           # insertion sort with the exact comparator
  if (m > 1) for (i in 2:m) {
    j <- i
    while (j > 1 && cmp(ord[j], ord[j - 1])[1] < 0) { t <- ord[j]; ord[j] <- ord[j - 1]; ord[j - 1] <- t; j <- j - 1 }
  }
  decided <- if (m > 1) vapply(seq_len(m - 1), function(k) cmp(ord[k], ord[k + 1])[2], numeric(1)) else numeric(0)
  signs <- sg[ord]
  list(perm = ord, signs = signs, decided = decided, key1 = key1[ord], sums = sums,
       L = L2[, ord, drop = FALSE],
       Phi = if (is.null(Phi_bb)) NULL else Phi_bb[ord, ord, drop = FALSE] * outer(signs, signs))
}
# self-test: exact expected mappings, and each mutated rule must give a different answer
# on at least one test (so a rule that ignored key 1's direction or the zero-sum case fails)
dwlsmv_canon_selftest <- function() {
  tests <- list(
    # negative-sum column is reflected; key 1 (2 vs 5) keeps the order
    list(L = cbind(c(-.7, -.6, -.1, 0, 0, 0), c(0, 0, 0, .7, .7, .6)), perm = c(1, 2), signs = c(1, 1) * c(-1, 1), by = 1),
    # key 1 ties (1.5 and 1.5), key 2 decides (1.36 < 1.64): the second column first
    list(L = cbind(c(.8, .8, .2, .2), c(.9, .9, .1, .1)), perm = c(2, 1), signs = c(1, 1), by = 2),
    # key 1 and key 2 tie (exactly, binary fractions), key 3 decides at item 3 (.25 > .125)
    list(L = cbind(c(.5, .5, .125, .25), c(.5, .5, .25, .125)), perm = c(2, 1), signs = c(1, 1), by = 3),
    # a column summing to exactly 0 is not reflected
    list(L = cbind(c(.5, -.5, 0, 0), c(0, 0, .5, .5)), perm = c(1, 2), signs = c(1, 1), by = 1),
    # key 1 puts the later-item column second even though it is listed first
    list(L = cbind(c(0, 0, .7, .7), c(.7, .7, 0, 0)), perm = c(2, 1), signs = c(1, 1), by = 1))
  differs <- c(key1desc = FALSE, sign_ge = FALSE)
  for (t in tests) {
    r <- dwlsmv_canon(t$L)
    stopifnot(identical(as.integer(r$perm), as.integer(t$perm)), identical(unname(r$signs), unname(t$signs)),
              all(r$decided == t$by))
    for (mu in names(differs)) {
      rm <- dwlsmv_canon(t$L, .mut = mu)
      if (!identical(as.integer(rm$perm), as.integer(r$perm)) || !identical(unname(rm$signs), unname(r$signs)))
        differs[[mu]] <- TRUE
    }
  }
  stopifnot(all(differs))
  invisible(TRUE)
}
dwlsmv_canon_selftest()

# --- run-time proof that the restated chunks equal gen_esem_lavaan.R's text -----------------
# src_chunk, src_between: restated from gen_esem_mplus.R (C4)
src_chunk <- function(lines, name, nlines = NA) {
  s <- grep(paste0("^", name, " <- function"), lines)
  if (length(s) != 1L) stop("src_chunk: '", name, "' found ", length(s), " times")
  e <- if (!is.na(nlines)) s + nlines - 1L else s - 1L + which(lines[s:length(lines)] == "}")[1]
  lines[s:e]
}
src_between <- function(lines, from_rx, to_rx) {
  s <- grep(from_rx, lines); e <- grep(to_rx, lines)
  if (length(s) != 1L || length(e) != 1L) stop("src_between: anchors not unique")
  z <- lines[s:(e - 1L)]
  z[nzchar(trimws(z))]
}

# statement text of a top-level assignment: its first line (col 0, `name <-`) and the
# continuation lines that follow it, up to the next line that starts at column 0
src_stmt <- function(lines, name) {
  s <- grep(paste0("^", name, " +<- "), lines)
  if (length(s) != 1L) stop("src_stmt: '", name, "' found ", length(s), " times")
  e <- s
  while (e < length(lines) && grepl("^\\s+\\S", lines[e + 1L])) e <- e + 1L
  lines[s:e]
}
THIS_FILE <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
same_as_lavaan_source <- function() {
  me <- THIS_FILE
  if (is.na(me) || !file.exists(me)) {
    cat("NOTE: not run by Rscript --file; restated chunks NOT compared with gen_esem_lavaan.R\n")
    return(invisible(FALSE))
  }
  L1 <- readLines(file.path(GEN_DIR, "gen_esem_lavaan.R"), warn = FALSE)
  L2 <- readLines(me, warn = FALSE)
  nl <- c(geomin_Q = 1L, perms = NA, lab_of = NA, dwlsmv_canon = NA, dwlsmv_canon_selftest = NA)
  for (nm in names(nl)) {
    if (!identical(src_chunk(L1, nm, nl[[nm]]), src_chunk(L2, nm, nl[[nm]])))
      stop("restated chunk '", nm, "' differs from gen_esem_lavaan.R; re-copy it verbatim")
  }
  if (!identical(src_stmt(L1, "fmt17"), src_stmt(L2, "fmt17"))) stop("restated fmt17 differs from gen_esem_lavaan.R")
  invisible(TRUE)
}
same_as_lavaan_source()

# the declarations are restated from gen_esem_mb_data.R, which this file must not source
# (it would rewrite the data). Every restated statement is compared with that file's text.
same_as_data_source <- function() {
  me <- THIS_FILE
  if (is.na(me) || !file.exists(me)) {
    cat("NOTE: not run by Rscript --file; restated declarations NOT compared with gen_esem_mb_data.R\n")
    return(invisible(FALSE))
  }
  L1 <- readLines(file.path(GEN_DIR, "gen_esem_mb_data.R"), warn = FALSE)
  L2 <- readLines(me, warn = FALSE)
  if (!identical(src_chunk(L1, "mk_pat"), src_chunk(L2, "mk_pat")))
    stop("restated mk_pat differs from gen_esem_mb_data.R; re-copy it verbatim")
  for (nm in c("B1", "B2", "B3", "B2two", "B2g", "X4", "P4", "P6", sprintf("pat_%s", MB_NAMES)))
    if (!identical(src_stmt(L1, nm), src_stmt(L2, nm)))
      stop("restated declaration '", nm, "' differs from gen_esem_mb_data.R; re-copy it verbatim")
  invisible(TRUE)
}

# ---------------------------------------------------------------------------------------
# Declarations, restated VERBATIM from gen_esem_mb_data.R (source lines 114-116, 121, 123,
# 126, 129-134, 238, 241, 244-245, 248, 251, 254-255, 259-260, 265-267) and compared with
# that file's text at run time (same_as_data_source below): drift in either file stops the
# run. The declared patterns are written by hand from the case table there, NOT derived
# from any population or fit.
# ---------------------------------------------------------------------------------------
B1  <- list(factors = c("F1", "F2"), items = 1:6)
B2  <- list(factors = c("F3", "F4"), items = 7:12)
B3  <- list(factors = c("F5", "F6", "F7"), items = 13:21)
X4 <- c("F1~~F3", "F1~~F4", "F2~~F3", "F2~~F4")
P4 <- c("F3<-F1", "F3<-F2", "F4<-F1", "F4<-F2")
P6 <- c("F5<-F3", "F5<-F4", "F6<-F3", "F6<-F4", "F7<-F3", "F7<-F4")
mk_pat <- function(blocks, outside = character(0), out_loads = character(0), paths = character(0),
                   covs = character(0), zero_covs = character(0), rescovs = character(0)) {
  list(blocks = blocks, outside = outside, loads = c(decl_loads_mb(blocks), out_loads),
       paths = paths, covs = covs, zero_covs = zero_covs, rescovs = rescovs,
       fixed_nonzero = character(0), equalities = character(0))
}
pat_mbf <- mk_pat(list(B1, B2), covs = X4)
pat_mbz <- mk_pat(list(B1, B2), zero_covs = X4)
B2two <- list(factors = B2$factors, items = c(4L, B2$items))
pat_mbi <- mk_pat(list(B1, B2two), covs = X4)
pat_mbr <- mk_pat(list(B1, B2), covs = X4, rescovs = "y2~~y8")
pat_mbp <- mk_pat(list(B1, B2), paths = P4, covs = "F3~~F4")
pat_mbc <- mk_pat(list(B1, B2, B3), paths = c(P4, P6),
                  covs = c("F3~~F4", "F5~~F6", "F5~~F7", "F6~~F7"))
pat_mbo <- mk_pat(list(B1, B2), outside = "G", out_loads = sprintf("y%d<-G", 13:15),
                  paths = c("F1<-G", "F2<-G", P4), covs = c("F1~~F2", "F3~~F4"))
B2g <- list(factors = c("F3", "F4"), items = 10:15)
pat_mbg <- mk_pat(list(B1, B2g), outside = "G", out_loads = sprintf("y%d<-G", 7:9),
                  paths = c("G<-F1", "G<-F2", "F3<-G", "F4<-G"), covs = "F3~~F4")

MB_NAMES <- c("mbf", "mbz", "mbi", "mbr", "mbp", "mbc", "mbo", "mbg")
same_as_data_source()

# ---------------------------------------------------------------------------------------
# Case table: pattern, p, eps. [D9 choice] ONE eps per case: 1e-4, and 1e-3 for mbc
# (m = 2, 2, 3; the m = 3 value for all three blocks). spec.md, "Settings".
# ---------------------------------------------------------------------------------------
PATS <- list(mbf = pat_mbf, mbz = pat_mbz, mbi = pat_mbi, mbr = pat_mbr, mbp = pat_mbp,
             mbc = pat_mbc, mbo = pat_mbo, mbg = pat_mbg)
PS   <- c(mbf = 12L, mbz = 12L, mbi = 12L, mbr = 12L, mbp = 12L, mbc = 21L, mbo = 15L, mbg = 15L)
EPSS <- c(mbf = 1e-4, mbz = 1e-4, mbi = 1e-4, mbr = 1e-4, mbp = 1e-4, mbc = 1e-3, mbo = 1e-4, mbg = 1e-4)
stopifnot(identical(names(PATS), MB_NAMES), identical(names(PS), MB_NAMES), identical(names(EPSS), MB_NAMES))

# order of labels for `~~`: lavaan's spelling (later-declared factor / item first). Block
# factors in block order, then outside factors, then items.
make_pos <- function(cs) {
  nm <- c(cs$allfac, sprintf("y%d", seq_len(cs$p)))
  setNames(seq_along(nm), nm)
}

# the case: everything below is read off the declared pattern, nothing off any fit
mkcase_mb <- function(nm) {
  pat <- PATS[[nm]]; p <- PS[[nm]]
  blocks <- pat$blocks; K <- length(blocks)
  bfac <- unlist(lapply(blocks, function(b) b$factors)); of <- as.character(pat$outside)
  allfac <- c(bfac, of)
  # factors of a block are consecutive F<a>..F<b> (the BY range is written Fa-Fb)
  for (b in blocks) {
    ix <- as.integer(sub("^F", "", b$factors))
    stopifnot(!anyNA(ix), identical(ix, seq.int(ix[1], length.out = length(ix))))
  }
  ld <- strsplit(pat$loads, "<-", fixed = TRUE)
  ld_item <- vapply(ld, `[`, "", 1); ld_fac <- vapply(ld, `[`, "", 2)
  outs <- setNames(lapply(of, function(g) as.integer(sub("^y", "", ld_item[ld_fac == g]))), of)
  stopifnot(all(vapply(outs, length, 1L) > 0L))
  cs <- list(name = nm, p = p, eps = EPSS[[nm]], pat = pat, blocks = blocks, K = K,
             bfac = bfac, of = of, allfac = allfac, outs = outs,
             pred = unname(block_roles_mb(pat)))
  pos <- make_pos(cs)
  # declared labels (lavaan's spelling) with the kind and the two names behind each
  mkd <- function(label, lhs, rhs, kind) data.frame(label = label, lhs = lhs, rhs = rhs, kind = kind,
                                                    stringsAsFactors = FALSE)
  dec <- list()
  bl <- strsplit(decl_loads_mb(blocks), "<-", fixed = TRUE)
  dec$bload <- mkd(vapply(bl, function(z) paste0(z[2], "=~", z[1]), ""), vapply(bl, `[`, "", 2),
                   vapply(bl, `[`, "", 1), rep("bload", length(bl)))
  ol <- ld[ld_fac %in% of]
  dec$oload <- mkd(vapply(ol, function(z) paste0(z[2], "=~", z[1]), ""), vapply(ol, `[`, "", 2),
                   vapply(ol, `[`, "", 1), rep("oload", length(ol)))
  stopifnot(nrow(dec$bload) + nrow(dec$oload) == length(pat$loads), setequal(c(dec$bload$label, dec$oload$label),
            vapply(ld, function(z) paste0(z[2], "=~", z[1]), "")))
  pa <- strsplit(pat$paths, "<-", fixed = TRUE)
  dec$path <- mkd(vapply(pa, function(z) paste0(z[1], "~", z[2]), ""), vapply(pa, `[`, "", 1),
                  vapply(pa, `[`, "", 2), rep("path", length(pa)))
  cv <- strsplit(pat$covs, "~~", fixed = TRUE)
  dec$cov <- mkd(vapply(cv, function(z) lab_of("~~", z[1], z[2], pos), ""), vapply(cv, `[`, "", 1),
                 vapply(cv, `[`, "", 2), rep("cov", length(cv)))
  # a block that no declared path enters is exogenous: its within-block Psi is implicit (free)
  wi <- list()
  for (k in seq_len(K)) if (!cs$pred[k] && length(blocks[[k]]$factors) > 1L)
    wi <- c(wi, combn(blocks[[k]]$factors, 2, simplify = FALSE))
  dec$within <- mkd(vapply(wi, function(z) lab_of("~~", z[1], z[2], pos), ""), vapply(wi, `[`, "", 1),
                    vapply(wi, `[`, "", 2), rep("within", length(wi)))
  rc <- strsplit(pat$rescovs, "~~", fixed = TRUE)
  dec$rescov <- mkd(vapply(rc, function(z) lab_of("~~", z[1], z[2], pos), ""), vapply(rc, `[`, "", 1),
                    vapply(rc, `[`, "", 2), rep("rescov", length(rc)))
  zc <- strsplit(pat$zero_covs, "~~", fixed = TRUE)
  cs$fixed_labels <- vapply(zc, function(z) lab_of("~~", z[1], z[2], pos), "")
  cs$decl <- do.call(rbind, unname(dec))
  rownames(cs$decl) <- NULL
  cs
}

# the full declared table of a case: thresholds (counts from the data) + the declared rows
decl_table <- function(cs, nthr) {
  th <- do.call(rbind, lapply(seq_len(cs$p), function(j)
    data.frame(label = sprintf("y%d|t%d", j, seq_len(nthr[j])), lhs = sprintf("y%d", j),
               rhs = sprintf("t%d", seq_len(nthr[j])), kind = "thr", stringsAsFactors = FALSE)))
  d <- rbind(th, cs$decl)
  stopifnot(!anyDuplicated(d$label))
  # a label involves a block factor iff its lhs or rhs names one (a threshold's names are an item and t<c>)
  d$involved <- d$kind != "thr" & (d$lhs %in% cs$bfac | d$rhs %in% cs$bfac)
  # what is NOT involved is exactly thresholds, outside loadings, residual covariances
  stopifnot(all(d$kind[!d$involved] %in% c("thr", "oload", "rescov")))
  d
}

# permuted order (spec.md, "The permutation"): the items of each block reversed within the
# block, the items of each outside factor within the factor; block order and factor names
# fixed; an item of two groups once, at the place the first group in declaration order
# (blocks, then outside factors) gives it
perm_order <- function(cs) {
  blk_p  <- lapply(cs$blocks, function(b) rev(b$items))
  outs_p <- lapply(cs$outs, rev)
  ord_p  <- unlist(c(blk_p, outs_p), use.names = FALSE)
  ord_p  <- ord_p[!duplicated(ord_p)]
  stopifnot(identical(sort(ord_p), seq_len(cs$p)))                       # a bijection onto the original items
  list(blk = blk_p, outs = outs_p, vo = ord_p)
}

# agreement search over all m! x 2^m signed permutations; a CROSS-CHECK only (restated
# from gen_esem_lavaan.R lines 663-673, with m taken from the matrices)
agreement_search <- function(Lr, Lp) {
  m <- ncol(Lr)
  pm <- perms(m); sg <- expand.grid(rep(list(c(1, -1)), m))
  cand <- list(); d <- numeric(0)
  for (ip in seq_len(nrow(pm))) for (is in seq_len(nrow(sg))) {
    prm <- pm[ip, ]; s <- unname(unlist(sg[is, ]))
    d <- c(d, max(abs(Lr - sweep(Lp[, prm, drop = FALSE], 2, s, "*"))))
    cand[[length(d)]] <- list(prm = as.integer(prm), s = s)
  }
  o <- order(d)
  list(best = cand[[o[1]]], d_best = d[o[1]], d_second = d[o[2]])
}

# ---------------------------------------------------------------------------------------
# Mplus input
# ---------------------------------------------------------------------------------------
# wrap_stmt: restated verbatim from gen_esem_mplus.R lines 309-319 (a statement that may
# span lines; Mplus ends it at the semicolon; every line <= 90 characters)
wrap_stmt <- function(head, items, final = ";", width = 84) {
  toks <- if (identical(final, ";")) { z <- items; z[length(z)] <- paste0(z[length(z)], ";"); z }
          else c(items, final)
  out <- character(0); cur <- head
  for (tk in toks) {
    if (nchar(cur) + 1L + nchar(tk) > width) { out <- c(out, cur); cur <- paste0("      ", tk) }
    else cur <- paste(cur, tk)
  }
  c(out, cur)
}

# vo: variables in USEVARIABLES order; blk_order: list, the item order inside each block's BY;
# outs_order: list, the item order inside each outside factor's BY. ONE eps for all blocks.
build_inp <- function(cs, tag, vo, blk_order, outs_order) {
  pat <- cs$pat; ys <- function(ix) sprintf("y%d", ix); np <- cs$p; nm <- cs$name
  base <- sprintf("esem_mb_%s_%s", nm, tag)
  rngf <- function(fn) if (length(fn) > 1L) sprintf("%s-%s", fn[1], fn[length(fn)]) else fn
  L <- c(sprintf("TITLE: dwlsmv D9 tier 3 case %s order %s", nm, tag),
         sprintf("DATA: FILE IS esem_mb_%s.dat;", nm),
         "VARIABLE:",
         wrap_stmt("  NAMES =", ys(seq_len(np))),
         wrap_stmt("  USEVARIABLES =", ys(vo)),
         wrap_stmt("  CATEGORICAL =", ys(vo)),
         "ANALYSIS:",
         "  ESTIMATOR = WLSMV;",
         "  PARAMETERIZATION = DELTA;",
         sprintf("  ROTATION = GEOMIN (OBLIQUE %s);", format(cs$eps, scientific = FALSE)),
         sprintf("  ROWSTANDARDIZATION = %s;", ROWSTD),
         sprintf("  RSTARTS = %d;", RSTARTS),
         sprintf("  CONVERGENCE = %s;", format(CONV, scientific = FALSE)),
         "MODEL:")
  for (k in seq_len(cs$K))
    L <- c(L, wrap_stmt(sprintf("  %s BY", rngf(cs$blocks[[k]]$factors)), ys(blk_order[[k]]),
                        final = sprintf("(*%d);", k)))
  for (g in names(outs_order)) {
    it <- ys(outs_order[[g]]); it[1] <- paste0(it[1], "*")      # first loading freed
    L <- c(L, wrap_stmt(sprintf("  %s BY", g), it), sprintf("  %s@1;", g))
  }
  if (length(pat$paths)) {
    pa <- strsplit(pat$paths, "<-", fixed = TRUE)
    to <- vapply(pa, `[`, "", 1); fr <- vapply(pa, `[`, "", 2)
    for (g in unique(to)) L <- c(L, wrap_stmt(sprintf("  %s ON", g), fr[to == g]))
  }
  # group of each factor: block k, or its own group for an outside factor
  grp_fac <- c(lapply(cs$blocks, function(b) b$factors), as.list(cs$of))
  gid <- setNames(rep(seq_along(grp_fac), vapply(grp_fac, length, 1L)), unlist(grp_fac))
  if (length(pat$covs)) {                       # free covariances between two groups; within-block ones are Mplus's default
    cv <- strsplit(pat$covs, "~~", fixed = TRUE)
    a <- vapply(cv, `[`, "", 1); b <- vapply(cv, `[`, "", 2)
    across <- gid[a] != gid[b]
    a <- a[across]; b <- b[across]
    for (g in unique(b)) L <- c(L, wrap_stmt(sprintf("  %s WITH", g), a[b == g]))
  }
  if (length(pat$zero_covs)) {                  # fixed at 0: whole group pairs (closed class)
    zc <- strsplit(pat$zero_covs, "~~", fixed = TRUE)
    za <- vapply(zc, `[`, "", 1); zb <- vapply(zc, `[`, "", 2)
    pr <- unique(cbind(ga = pmin(gid[za], gid[zb]), gb = pmax(gid[za], gid[zb])))
    stopifnot(all(pr[, "ga"] != pr[, "gb"]))
    for (i in seq_len(nrow(pr))) {
      fa <- grp_fac[[pr[i, "ga"]]]; fb <- grp_fac[[pr[i, "gb"]]]
      stopifnot(sum(gid[za] == pr[i, "ga"] & gid[zb] == pr[i, "gb"] | gid[zb] == pr[i, "ga"] & gid[za] == pr[i, "gb"]) ==
                  length(fa) * length(fb))
      L <- c(L, sprintf("  %s WITH %s@0;", rngf(fa), rngf(fb)))
    }
  }
  for (r in pat$rescovs) {
    z <- strsplit(r, "~~", fixed = TRUE)[[1]]
    L <- c(L, sprintf("  %s WITH %s;", z[1], z[2]))
  }
  L <- c(L, "OUTPUT: TECH1 TECH3;", "SAVEDATA:",
         sprintf("  RESULTS ARE %s.res;", base), sprintf("  TECH3 IS %s.t3;", base))
  if (any(nchar(L) > 90)) stop("Mplus input line longer than 90 characters: ", L[nchar(L) > 90][1])
  list(lines = L, base = base)
}

# ---------------------------------------------------------------------------------------
# Mplus output parsers: kv, num_tok, printed_fit restated verbatim from gen_esem_mplus.R
# lines 366-383
# ---------------------------------------------------------------------------------------
kv <- function(lines, key) {
  ix <- grep(paste0("^\\s*", key, "\\s{2,}"), lines)
  if (length(ix) != 1L) stop("output: '", key, "' found ", length(ix), " times in the summary")
  trimws(sub(paste0("^\\s*", key, "\\s+"), "", lines[ix]))
}
num_tok <- function(line, k) as.numeric(sub("\\*$", "", strsplit(trimws(line), "\\s+")[[1]][k]))
printed_fit <- function(lines) {
  i <- grep("^Chi-Square Test of Model Fit\\s*$", lines)[1]
  if (is.na(i)) stop("output: no 'Chi-Square Test of Model Fit' block")
  at <- function(from, rx) from - 1L + grep(rx, lines[from:length(lines)])[1]
  jv <- at(i, "^\\s+Value\\s"); jd <- at(i, "^\\s+Degrees of Freedom\\s")
  jr <- grep("^RMSEA \\(Root Mean Square", lines)[1]
  je <- at(jr, "^\\s+Estimate\\s")
  jc <- at(1L, "^\\s+CFI\\s+[0-9]"); jt <- at(1L, "^\\s+TLI\\s+[0-9]")
  jn <- grep("^Number of Free Parameters\\s", lines)[1]
  list(chi = num_tok(lines[jv], 2), df = num_tok(lines[jd], 4), rmsea = num_tok(lines[je], 2),
       cfi = num_tok(lines[jc], 2), tli = num_tok(lines[jt], 2), nfree = num_tok(lines[jn], 5))
}

# TECH1, ROTATED solution, PARAMETER SPECIFICATION: parameter numbers by matrix element.
# Layout (c1-mplus a_path_all_o1.out, f_shared_cov_o1.out): matrix name alone on a line,
# a header of column names, a line of underscores, then rows "<label> <numbers>" (vector
# matrices TAU, NU, ALPHA: one line of numbers, no label); long matrices repeat in column
# blocks; PSI and THETA print the lower triangle only; 0 = fixed. Numbering runs TAU,
# (NU), LAMBDA, (THETA), (ALPHA), BETA, PSI in the files seen; here every number is
# taken from the file, so the order is not assumed.
tech1_rotated <- function(lines, cs, pos, allow_diag = FALSE) {
  nm_of <- make_nm_of(cs)
  i0 <- grep("TECHNICAL 1 OUTPUT FOR THE ROTATED SOLUTION", lines, fixed = TRUE)
  if (length(i0) != 1L) stop("TECH1: the rotated-solution heading found ", length(i0), " times")
  rest <- lines[(i0 + 1L):length(lines)]
  s <- grep("^\\s+PARAMETER SPECIFICATION\\s*$", rest)[1]
  e <- grep("^\\s+STARTING VALUES\\s*$", rest)[1]
  if (is.na(s) || is.na(e) || e <= s) stop("TECH1: PARAMETER SPECIFICATION / STARTING VALUES not found")
  rest <- rest[(s + 1L):(e - 1L)]
  known <- c("TAU", "NU", "LAMBDA", "THETA", "ALPHA", "BETA", "PSI")
  vec <- c("TAU", "NU", "ALPHA")
  st <- 0L; mn <- NA_character_; cn <- character(0)
  ent <- list(); rown <- NA_character_
  for (L in rest) {
    blank <- !nzchar(trimws(L))
    if (st == 0L) {
      if (blank) next
      mn <- trimws(L)
      if (!(mn %in% known)) stop("TECH1: unrecognised matrix '", mn, "' in the rotated specification")
      st <- 1L; next
    }
    if (st == 1L) { cn <- strsplit(trimws(L), "\\s+")[[1]]; st <- 2L; next }
    if (st == 2L) { if (!grepl("^\\s*_+", L)) stop("TECH1: expected the underscore line after ", mn); st <- 3L; next }
    if (blank) { st <- 0L; next }
    tk <- strsplit(trimws(L), "\\s+")[[1]]
    if (mn %in% vec) { rown <- NA_character_; val <- tk } else { rown <- tk[1]; val <- tk[-1] }
    if (length(val) > length(cn)) stop("TECH1: row with more numbers than columns in ", mn)
    v <- suppressWarnings(as.numeric(val))
    if (anyNA(v)) stop("TECH1: non-numeric entry in ", mn, ": ", L)
    for (j in seq_along(v)) ent[[length(ent) + 1L]] <- list(mn = mn, row = rown, col = cn[j], num = v[j])
  }
  if (st == 1L || st == 2L) stop("TECH1: truncated matrix ", mn)
  d <- data.frame(mn = vapply(ent, `[[`, "", "mn"), row = vapply(ent, function(z) z$row, ""),
                  col = vapply(ent, `[[`, "", "col"), num = vapply(ent, `[[`, 0, "num"),
                  stringsAsFactors = FALSE)
  d <- d[d$num != 0, , drop = FALSE]
  if (any(d$num != round(d$num)) || anyDuplicated(d$num))
    stop("TECH1: parameter numbers are not distinct integers (an equality or tie?)")
  if (any(d$mn %in% c("NU", "ALPHA"))) stop("TECH1: a free NU or ALPHA (item or factor mean) in the rotated solution")
  op <- lhs <- rhs <- character(nrow(d))
  for (i in seq_len(nrow(d))) {
    z <- d[i, ]
    if (z$mn == "TAU") {
      mt <- regmatches(z$col, regexec("^(Y[0-9]+)\\$([0-9]+)$", z$col))[[1]]
      if (length(mt) != 3L) stop("TECH1: unreadable threshold name ", z$col)
      op[i] <- "|"; lhs[i] <- nm_of(mt[2]); rhs[i] <- paste0("t", mt[3])
    } else if (z$mn == "LAMBDA") {
      op[i] <- "=~"; lhs[i] <- nm_of(z$col); rhs[i] <- nm_of(z$row)          # factor =~ item
    } else if (z$mn == "BETA") {
      op[i] <- "~"; lhs[i] <- nm_of(z$row); rhs[i] <- nm_of(z$col)           # outcome ~ predictor
    } else if (z$mn %in% c("PSI", "THETA")) {
      if (z$row == z$col && !allow_diag) stop("TECH1: a free diagonal element of ", z$mn, " (", z$row,
                               "); the declared pattern has none")
      op[i] <- "~~"; lhs[i] <- nm_of(z$row); rhs[i] <- nm_of(z$col)
    }
  }
  d$op <- op; d$lhs <- lhs; d$rhs <- rhs
  d$label <- unname(mapply(lab_of, d$op, d$lhs, d$rhs, MoreArgs = list(pos = pos)))
  d <- d[order(d$num), , drop = FALSE]; rownames(d) <- NULL
  if (!identical(as.numeric(d$num), as.numeric(seq_len(nrow(d)))))
    stop("TECH1: parameter numbers 1..", nrow(d), " are not contiguous in the rotated solution")
  if (anyDuplicated(d$label)) stop("TECH1: duplicated label ", d$label[anyDuplicated(d$label)])
  d[, c("num", "mn", "op", "lhs", "rhs", "label")]
}

# nm_of: Mplus upper-cases names; return lavaan's spelling (factors: block factors, then outside)
make_nm_of <- function(cs) {
  mp <- setNames(cs$allfac, toupper(cs$allfac))
  function(x) {
    if (grepl("^Y[0-9]+$", x)) return(tolower(x))
    if (x %in% names(mp)) return(unname(mp[x]))
    stop("unrecognised variable name in Mplus output: ", x)
  }
}


# MODEL RESULTS as printed (three decimals): label, estimate, S.E. of every free parameter.
# Changed from gen_esem_mplus.R lines 468-503 for D9 (mbz has parameters fixed at 0):
#  - a free variance line is always an error (C4: an error unless skip_fixed);
#  - with skip_fixed, a fixed (999.000, S.E. 0) line outside the variance sections is NOT an
#    error but is collected: its label is returned in attr(., "fixed"), and the caller asserts
#    that this set equals the declared fixed set exactly.
printed_results <- function(lines, cs, pos, skip_fixed = FALSE) {
  nm_of <- make_nm_of(cs)
  i0 <- grep("^MODEL RESULTS\\s*$", lines)
  if (length(i0) != 1L) stop("output: MODEL RESULTS found ", length(i0), " times")
  k <- grep("^(QUALITY OF NUMERICAL RESULTS|R-SQUARE|TECHNICAL|STANDARDIZED)", lines[(i0 + 1L):length(lines)])[1]
  seg <- lines[(i0 + 1L):(i0 + k - 1L)]
  num <- "(-?[0-9]+\\.[0-9]+)"
  rx_data <- paste0("^\\s+(\\S+)\\s+", num, "\\s+", num, "\\s+", num, "\\s+", num, "\\s*$")
  sec <- NA_character_; hl <- NA_character_
  labs <- character(0); est <- numeric(0); se <- numeric(0); fixed_labs <- character(0)
  for (L in seg) {
    if (!nzchar(trimws(L)) || grepl("Two-Tailed|Estimate\\s+S\\.E\\.", L)) next
    h <- regmatches(L, regexec("^\\s*(\\S+)\\s+(BY|ON|WITH)\\s*$", L))[[1]]
    if (length(h) == 3L) { sec <- h[3]; hl <- h[2]; next }
    if (grepl("^\\s*Thresholds\\s*$", L)) { sec <- "THR"; next }
    if (grepl("^\\s*(Residual )?Variances\\s*$", L)) { sec <- "VAR"; next }
    d <- regmatches(L, regexec(rx_data, L))[[1]]
    if (length(d) != 6L) stop("MODEL RESULTS: unrecognised line: ", L)
    if (is.na(sec)) stop("MODEL RESULTS: data line before any section: ", L)
    e <- as.numeric(d[3]); s <- as.numeric(d[4]); tt <- as.numeric(d[5])
    fixed <- (tt == 999 && s == 0)
    if (sec == "VAR") { if (!fixed) stop("MODEL RESULTS: a free variance is printed: ", L); next }
    lab <- switch(sec,
      THR  = { mt <- regmatches(d[2], regexec("^(Y[0-9]+)\\$([0-9]+)$", d[2]))[[1]]
               paste0(nm_of(mt[2]), "|t", mt[3]) },
      BY   = paste0(nm_of(hl), "=~", nm_of(d[2])),
      ON   = paste0(nm_of(hl), "~", nm_of(d[2])),
      WITH = lab_of("~~", nm_of(hl), nm_of(d[2]), pos))
    if (fixed) {
      if (!skip_fixed) stop("MODEL RESULTS: a fixed parameter in section ", sec, ": ", L)
      fixed_labs <- c(fixed_labs, lab); next
    }
    labs <- c(labs, lab); est <- c(est, e); se <- c(se, s)
  }
  if (anyDuplicated(labs)) stop("MODEL RESULTS: duplicated label ", labs[anyDuplicated(labs)])
  out <- data.frame(label = labs, est = est, se = se, stringsAsFactors = FALSE)
  attr(out, "fixed") <- fixed_labs
  out
}

# lower triangle stored row-wise: restated verbatim from gen_esem_mplus.R lines 505-511
lt_matrix <- function(v, n) {
  stopifnot(length(v) == n * (n + 1) / 2)
  M <- matrix(0, n, n); M[upper.tri(M, diag = TRUE)] <- v
  M <- t(M); M[upper.tri(M)] <- t(M)[upper.tri(M)]
  M
}

# ---------------------------------------------------------------------------------------
# Running Mplus (restated from gen_esem_mplus.R lines 513-540; the work folder differs)
# ---------------------------------------------------------------------------------------
mplus_exe <- Sys.getenv("MPLUS_EXE")
if (!nzchar(mplus_exe)) mplus_exe <- Sys.which("Mplus")
if (!nzchar(mplus_exe)) {
  cand <- "C:/Program Files/Mplus/Mplus.exe"
  if (file.exists(cand)) mplus_exe <- cand
}
if (!nzchar(mplus_exe) || !file.exists(mplus_exe))
  stop("Mplus executable not found (set MPLUS_EXE). Tier 3 is optional; tiers 1 and 2 do not need it.")
WORK <- file.path(tempdir(), "dwlsmv_mplus_esem_mb")
dir.create(WORK, showWarnings = FALSE, recursive = TRUE)
KEEP_ABS <- ""
if (nzchar(KEEP)) {
  dir.create(KEEP, showWarnings = FALSE, recursive = TRUE)
  KEEP_ABS <- normalizePath(KEEP)
}

run_mplus <- function(base) {
  owd <- setwd(WORK); on.exit(setwd(owd), add = TRUE)
  unlink(paste0(base, c(".out", ".res", ".t3")))                # never read a stale output
  status <- system2(mplus_exe, paste0(base, ".inp"), stdout = TRUE, stderr = TRUE)
  if (nzchar(KEEP_ABS))
    for (x in c(".inp", ".out", ".res", ".t3"))
      if (file.exists(paste0(base, x))) file.copy(paste0(base, x), file.path(KEEP_ABS, paste0(base, x)), overwrite = TRUE)
  invisible(status)
}

# One Mplus run, with stops 1-4 and the label-set half of stop 5. Returns the parsed solution
# in Mplus's own frame. Changed from C4's run_one: the declaration is a table (dtab), the
# input is built per case, and every stopifnot that can fail on the data names what differed.
run_one <- function(cs, tag, dat, vo, blk_order, outs_order, dtab) {
  nm <- cs$name; N <- nrow(dat); np <- ncol(dat); pos <- make_pos(cs); eps <- cs$eps
  decl <- dtab$label
  nthr <- vapply(dat, function(v) length(unique(v)) - 1L, integer(1))
  inp <- build_inp(cs, tag, vo, blk_order, outs_order)
  writeLines(inp$lines, file.path(WORK, paste0(inp$base, ".inp")))
  status <- run_mplus(inp$base)
  fo <- file.path(WORK, paste0(inp$base, ".out")); fr <- file.path(WORK, paste0(inp$base, ".res"))
  f3 <- file.path(WORK, paste0(inp$base, ".t3"))
  if (!file.exists(fo))
    stop("Mplus produced no output for ", inp$base, ". Console tail:\n", paste(utils::tail(status, 10), collapse = "\n"))
  lines <- readLines(fo, warn = FALSE)
  txt <- gsub("\\s+", " ", paste(lines, collapse = " "))
  tag_ <- sprintf("case %s order %s: ", nm, tag)
  # stop 1
  if (!identical(trimws(lines[1]), MPLUS_BANNER)) global_stop(paste0(tag_, "banner is '", lines[1], "', expected '", MPLUS_BANNER, "'"))
  if (!grepl("THE MODEL ESTIMATION TERMINATED NORMALLY", txt, fixed = TRUE)) stop(tag_, "estimation did not terminate normally")
  if (grepl("STANDARD ERRORS OF THE MODEL PARAMETER ESTIMATES COULD NOT BE COMPUTED", txt, fixed = TRUE))
    stop(tag_, "Mplus could not compute standard errors (non-identified?)")
  if (grepl("\\*\\*\\* (FATAL )?ERROR", txt)) stop(tag_, "the output contains an ERROR: ", grep("\\*\\*\\* (FATAL )?ERROR", lines, value = TRUE)[1])
  if (!file.exists(fr) || !file.exists(f3)) stop(tag_, "the saved RESULTS or TECH3 file is missing")
  # stop 2
  if (any(grepl("WARNING", lines, ignore.case = TRUE)))
    stop(tag_, "the output contains a WARNING: ", paste(grep("WARNING", lines, ignore.case = TRUE, value = TRUE), collapse = " | "))
  # settings as printed
  chk(identical(kv(lines, "Estimator"), "WLSMV") && identical(kv(lines, "Rotation"), "GEOMIN") &&
        identical(kv(lines, "Type of rotation"), "OBLIQUE") && identical(kv(lines, "Row standardization"), ROWSTD) &&
        identical(kv(lines, "Parameterization"), "DELTA") && as.integer(kv(lines, "Number of observations")) == N &&
        as.integer(kv(lines, "Number of random starts")) == RSTARTS,
      paste0(tag_, "a printed setting differs from the input"))
  conv_p <- as.numeric(sub("D", "E", kv(lines, "Convergence criterion"), fixed = TRUE))
  chk(abs(conv_p - CONV) <= 1e-9 * CONV, paste0(tag_, "printed convergence criterion ", conv_p, " is not ", CONV))
  eps_p <- as.numeric(sub("D", "E", kv(lines, "Epsilon value"), fixed = TRUE))
  chk(abs(eps_p - eps) <= 1e-9 * eps, paste0(tag_, "printed epsilon ", eps_p, " is not ", eps))
  summ <- paste(trimws(gsub("\\s+", " ", lines[grep("^Estimator\\s", lines):grep("^Link\\s", lines)])), collapse = " | ")
  # stop 3 and stop 4: rotated TECH1 numbering
  par <- tech1_rotated(lines, cs, pos)
  tau <- par[par$op == "|", ]
  per_item <- table(factor(tau$lhs, levels = sprintf("y%d", seq_len(np))))
  chk(identical(as.integer(per_item), as.integer(nthr)),
      paste0(tag_, "TECH1 thresholds per item differ from the data's categories - 1"))
  n <- nrow(par)
  # stop 5, label set = declared set, with what differs named
  chk(setequal(par$label, decl) && n == length(decl),
      sprintf("%sMplus label set differs from the declared set; extra in Mplus: [%s]; missing: [%s]", tag_,
              paste(setdiff(par$label, decl), collapse = " "), paste(setdiff(decl, par$label), collapse = " ")))
  res <- scan(fr, quiet = TRUE)
  chk(length(res) == 2 * n + 13, sprintf("%sRESULTS file has %d values, expected 2 x %d + 13", tag_, length(res), n))
  pf <- printed_fit(lines)
  tail_ <- res[(2 * n + 1):length(res)]
  hit <- which(abs(tail_ - pf$chi) <= 5e-4 + 1e-9)
  if (!identical(hit, 2L)) stop(tag_, "could not locate the chi-square at its expected place in the RESULTS tail (candidates ",
                                paste(hit, collapse = ","), ")")
  chk(tail_[1] == pf$nfree && tail_[3] == pf$df && abs(tail_[5] - pf$cfi) <= 5e-4 + 1e-9 &&
        abs(tail_[6] - pf$tli) <= 5e-4 + 1e-9 && abs(tail_[7] - pf$rmsea) <= 5e-4 + 1e-9,
      paste0(tag_, "the RESULTS tail (nfree, df, cfi, tli, rmsea) does not match the printed fit"))
  est <- res[par$num]; se <- res[n + par$num]; names(est) <- names(se) <- par$label
  pr <- printed_results(lines, cs, pos, skip_fixed = length(cs$fixed_labels) > 0L)
  chk(setequal(attr(pr, "fixed"), cs$fixed_labels) && length(attr(pr, "fixed")) == length(cs$fixed_labels),
      sprintf("%sparameters printed as fixed [%s] differ from the declared fixed set [%s]", tag_,
              paste(attr(pr, "fixed"), collapse = " "), paste(cs$fixed_labels, collapse = " ")))
  chk(setequal(pr$label, par$label) && nrow(pr) == n,
      sprintf("%sthe printed MODEL RESULTS labels differ from the TECH1 labels; extra printed: [%s]; missing: [%s]", tag_,
              paste(setdiff(pr$label, par$label), collapse = " "), paste(setdiff(par$label, pr$label), collapse = " ")))
  k <- match(pr$label, par$label)
  bad <- which(abs(est[k] - pr$est) > 0.5e-3 + 1e-9 | abs(se[k] - pr$se) > 0.5e-3 + 1e-9)
  if (length(bad)) stop(tag_, "RESULTS position does not round to the printed estimate/S.E. for: ",
                        paste(pr$label[bad], collapse = ", "))
  t3 <- scan(f3, quiet = TRUE); nu <- pf$nfree
  if (length(t3) != nu * (nu + 1) / 2 + n * (n + 1) / 2)
    stop(tag_, "TECH3 file length ", length(t3), " is not unrotated (", nu, ") plus rotated (", n, ") lower triangles")
  V <- lt_matrix(t3[(nu * (nu + 1) / 2 + 1):length(t3)], n)
  dimnames(V) <- list(par$label, par$label)
  t3se <- max(abs(sqrt(diag(V)) - se) / se)
  if (!isTRUE(t3se < TOL_T3SE)) stop(tag_, "sqrt(diag(rotated TECH3)) differs from the saved SE by ", t3se, " (relative)")
  list(par = par, est = est, se = se, V = V, T3 = tail_[2], df = tail_[3], rmsea = tail_[7],
       cfi = tail_[5], tli = tail_[6], nfree_unrot = nu, t3se = t3se, summary = summ,
       md5 = c(inp = unname(tools::md5sum(file.path(WORK, paste0(inp$base, ".inp")))),
               out = unname(tools::md5sum(fo))), base = inp$base)
}

# ---------------------------------------------------------------------------------------
# Alignment (spec.md, "Alignment"; c4-alignment.md points 1, 3, 4, 5), per block
# ---------------------------------------------------------------------------------------
# block k's raw loadings: rows in the block's own item-list order (shared items included),
# one column per block factor
blk_L <- function(est, cs, k) {
  fn <- cs$blocks[[k]]$factors; bn <- sprintf("y%d", cs$blocks[[k]]$items)
  L <- matrix(NA_real_, length(bn), length(fn), dimnames = list(bn, fn))
  for (j in seq_along(fn)) for (i in seq_along(bn)) L[i, j] <- unname(est[paste0(fn[j], "=~", bn[i])])
  stopifnot(!anyNA(L)); L
}
blk_Phi <- function(est, cs, k, pos) {
  fn <- cs$blocks[[k]]$factors; m <- length(fn); P <- diag(m)
  if (m > 1) for (a in 2:m) for (b in 1:(a - 1))
    P[a, b] <- P[b, a] <- unname(est[lab_of("~~", fn[a], fn[b], pos)])
  stopifnot(!anyNA(P)); P
}
# relabel the labels of one fit into the canonical frame. cns: the list (one per block) of
# dwlsmv_canon results. The signed permutation is block-diagonal and acts on EXACTLY the
# labels that involve a block factor, with the product of the signs of every block factor in
# the label; every other label maps to itself, sign +1 (asserted), and the partition against
# the declared table is asserted. Canonical factor j of block k is the old factor
# fn[perm[j]], reflected by signs[j] (as in C4's map_params, one block at a time).
map_params <- function(par, cns, cs, dtab, pos) {
  old_of <- setNames(cs$allfac, cs$allfac); sg_of <- setNames(rep(1, length(cs$allfac)), cs$allfac)
  for (k in seq_len(cs$K)) {
    fn <- cs$blocks[[k]]$factors
    old_of[fn] <- fn[cns[[k]]$perm]; sg_of[fn] <- cns[[k]]$signs
  }
  stopifnot(setequal(unname(old_of), cs$allfac))
  map_name <- function(v) if (v %in% names(old_of)) unname(old_of[v]) else v
  sign_of  <- function(nms) { z <- 1; for (v in nms) if (v %in% cs$bfac) z <- z * sg_of[[v]]; z }
  involved <- mapply(function(l, r) l %in% cs$bfac || r %in% cs$bfac, par$lhs, par$rhs)
  idx <- integer(nrow(par)); sgn <- numeric(nrow(par))
  for (i in seq_len(nrow(par))) {
    pl <- lab_of(par$op[i], map_name(par$lhs[i]), map_name(par$rhs[i]), pos)
    idx[i] <- match(pl, par$label)
    sgn[i] <- if (par$op[i] == "|") 1 else sign_of(c(par$lhs[i], par$rhs[i]))
    if (!involved[i]) stopifnot(pl == par$label[i], sgn[i] == 1)
  }
  stopifnot(!anyNA(idx), !anyDuplicated(idx))
  # the partition, against the DECLARED table (not against the fit): the involved labels are
  # exactly the declared ones that name a block factor; the identity labels are exactly the
  # declared thresholds, outside loadings and residual covariances
  stopifnot(setequal(par$label[involved], dtab$label[dtab$involved]), sum(involved) == sum(dtab$involved),
            setequal(par$label[!involved], dtab$label[!dtab$involved]))
  list(idx = idx, sgn = sgn, n_involved = sum(involved), n_identity = sum(!involved))
}
# canonical frame of one run: values and covariance relabelled through dwlsmv_canon, per block
canon_run <- function(r, cs, dtab, pos) {
  cns <- lapply(seq_len(cs$K), function(k) dwlsmv_canon(blk_L(r$est, cs, k), blk_Phi(r$est, cs, k, pos)))
  mp <- map_params(r$par, cns, cs, dtab, pos)
  list(est = setNames(mp$sgn * r$est[mp$idx], r$par$label), se = setNames(r$se[mp$idx], r$par$label),
       V = { Vc <- r$V[mp$idx, mp$idx] * outer(mp$sgn, mp$sgn); dimnames(Vc) <- list(r$par$label, r$par$label); Vc },
       cns = cns, mp = mp, Lraw = lapply(seq_len(cs$K), function(k) blk_L(r$est, cs, k)))
}

# ---------------------------------------------------------------------------------------
# lavaan reference (committed tier-2 fixture): used ONLY for the parameter order of the
# output files and for the alignment cross-check
# ---------------------------------------------------------------------------------------
LAVDIR <- if (nzchar(Sys.getenv("DWLSMV_D9_LAVDIR"))) Sys.getenv("DWLSMV_D9_LAVDIR") else DEF_OUT   # scratch tests only
LAVP  <- file.path(LAVDIR, "lavaan_esem_mb.csv")
LAVVP <- file.path(LAVDIR, "lavaan_esem_mb_vcov.csv")
LAV <- NULL; LAVV <- NULL
if (file.exists(LAVP)) {
  LAV <- read.csv(LAVP, colClasses = "character", quote = "")
} else if (!NOLAV) {
  stop("the tier-2 fixture ", LAVP, " is missing; the alignment cross-check needs it ",
       "(DWLSMV_D9_NOLAV=1 with DWLSMV_D9_OUTDIR skips it for a scratch run)")
}
if (file.exists(LAVVP)) LAVV <- read.csv(LAVVP, colClasses = "character", quote = "")
if (is.null(LAV)) cat("NOTE: lavaan_esem_mb.csv absent (DWLSMV_D9_NOLAV): the lavaan cross-check is skipped\n")

# the committed data files: md5 against MANIFEST_esem_mb_data.json (a global stop)
DMAN <- paste(readLines(file.path("fixtures", "MANIFEST_esem_mb_data.json"), warn = FALSE), collapse = "\n")
data_md5_check <- function(nm) {
  pth <- file.path(DATA_DIR, sprintf("esem_mb_%s.csv", nm))
  rx <- sprintf("\"fixtures/data/esem_mb_%s.csv\": \"([0-9a-f]{32})\"", nm)
  mt <- regmatches(DMAN, regexec(rx, DMAN))[[1]]
  if (length(mt) != 2L) global_stop(paste0("MANIFEST_esem_mb_data.json has no md5 for ", pth))
  got <- unname(tools::md5sum(pth))
  if (!identical(got, mt[2])) global_stop(sprintf("%s md5 %s differs from MANIFEST_esem_mb_data.json (%s)", pth, got, mt[2]))
  got
}

# ===== MAIN =====
CSS <- setNames(lapply(MB_NAMES, mkcase_mb), MB_NAMES)
RUN_NAMES <- if (nzchar(CASES_ENV)) strsplit(CASES_ENV, ",", fixed = TRUE)[[1]] else MB_NAMES
stopifnot(all(RUN_NAMES %in% MB_NAMES))
rows <- list(); vrows <- list(); man_lines <- character(0)
do_case <- function(nm, X) {
  cs <- CSS[[nm]]; K <- cs$K; eps <- cs$eps; pos <- make_pos(cs); p <- cs$p
  dmd5 <- data_md5_check(nm)
  dat <- read.csv(file.path(DATA_DIR, sprintf("esem_mb_%s.csv", nm)))
  stopifnot(!anyNA(dat), identical(names(dat), sprintf("y%d", seq_len(p))))
  N <- nrow(dat)
  write.table(dat, file.path(WORK, sprintf("esem_mb_%s.dat", nm)), row.names = FALSE, col.names = FALSE,
              quote = FALSE, sep = " ")
  chk(isTRUE(closed_class_mb(cs$pat)), sprintf("case %s: closed_class_mb refused the declared pattern", nm))   # stop 5, declared pattern
  nthr <- vapply(dat, function(v) length(unique(v)) - 1L, integer(1))
  dtab <- decl_table(cs, nthr)

  po <- perm_order(cs)
  ro <- run_one(cs, "orig", dat, seq_len(p), lapply(cs$blocks, function(b) b$items), cs$outs, dtab)
  rp <- run_one(cs, "perm", dat, po$vo, po$blk, po$outs, dtab)
  co <- canon_run(ro, cs, dtab, pos); cp <- canon_run(rp, cs, dtab, pos)
  n <- nrow(ro$par)
  setx <- function(k, v) X$xr[[k]] <- v
  bt <- function(k) paste0("b", k)
  fk <- function(k) cs$blocks[[k]]$factors

  # ---- cross-checks of the rule's alignment (never used to choose it) ------------------
  # (a) Mplus original vs lavaan's block loadings, per block (lavaan's posted solution is
  #     canonical per block, asserted by its generator; re-asserted here on the fixture's values)
  setx("lav_crosscheck_done", as.numeric(!is.null(LAV)))
  if (!is.null(LAV)) {
    lv <- LAV[LAV$case == nm & LAV$quantity == "est", ]
    chk(nrow(lv) > 0L, sprintf("case %s: lavaan_esem_mb.csv has no est rows for the case", nm))
    lvest <- setNames(as.numeric(lv$value), lv$label)
    for (k in seq_len(K)) {
      Ll <- blk_L(lvest, cs, k); cl <- dwlsmv_canon(Ll); m <- ncol(Ll)
      chk(identical(as.integer(cl$perm), seq_len(m)) && all(cl$signs == 1),
          sprintf("case %s block %d: lavaan's fixture solution is not canonical", nm, k))
      ag <- agreement_search(Ll, co$Lraw[[k]])
      chk(identical(ag$best$prm, as.integer(co$cns[[k]]$perm)) && identical(ag$best$s, unname(co$cns[[k]]$signs)),
          sprintf("case %s block %d: the exhaustive search (vs lavaan) picks a different signed permutation than the rule", nm, k))
      setx(paste0("lav_search_best_", bt(k)), ag$d_best); setx(paste0("lav_search_second_", bt(k)), ag$d_second)
      setx(paste0("lav_rule_maxabs_lambda_", bt(k)), max(abs(Ll - co$cns[[k]]$L)))
    }
  }
  # (b) Mplus original vs Mplus permuted (both in original item labels), per block: composed alignment
  for (k in seq_len(K)) {
    m <- length(fk(k))
    cr <- dwlsmv_canon(co$Lraw[[k]], blk_Phi(ro$est, cs, k, pos)); cpp <- dwlsmv_canon(cp$Lraw[[k]], blk_Phi(rp$est, cs, k, pos))
    prm <- integer(m); s <- numeric(m)
    prm[cr$perm] <- cpp$perm; s[cr$perm] <- cr$signs * cpp$signs
    stopifnot(identical(sort(prm), seq_len(m)), all(s %in% c(-1, 1)))          # a signed permutation
    ag2 <- agreement_search(co$Lraw[[k]], cp$Lraw[[k]])
    chk(identical(ag2$best$prm, as.integer(prm)) && identical(ag2$best$s, unname(s)),
        sprintf("case %s block %d: the exhaustive search (orig vs perm) picks a different signed permutation than the rule", nm, k))
    setx(paste0("orderpair_search_best_", bt(k)), ag2$d_best); setx(paste0("orderpair_search_second_", bt(k)), ag2$d_second)
    setx(paste0("orderpair_rule_maxabs_lambda_", bt(k)), max(abs(co$cns[[k]]$L - cp$cns[[k]]$L)))
    # margins, for the original-order Mplus solution
    cn <- co$cns[[k]]; Lc <- cn$L
    for (j in seq_len(m)) {
      setx(paste0("canon_perm_", bt(k), "_", fk(k)[j]), cn$perm[j]); setx(paste0("canon_sign_", bt(k), "_", fk(k)[j]), cn$signs[j])
      setx(paste0("canon_key1_", bt(k), "_", fk(k)[j]), cn$key1[j])
    }
    setx(paste0("canon_key1_mingap_", bt(k)), if (m > 1) min(diff(cn$key1)) else NA_real_)
    setx(paste0("canon_decided_maxkey_", bt(k)), if (m > 1) max(cn$decided) else NA_real_)
    setx(paste0("canon_signmargin_minsum_", bt(k)), min(cn$sums))
    setx(paste0("canon_membership_margin_", bt(k)), min(abs(sweep(abs(Lc), 2, apply(abs(Lc), 2, max), "/") - 0.8)))
  }
  setx("scope_n_involved", co$mp$n_involved); setx("scope_n_identity", co$mp$n_identity)
  setx("tech3_se_maxrel", ro$t3se); setx("perm_tech3_se_maxrel", rp$t3se)

  # ---- stop 6: permuted order, both canonical, original order as b -----------------------
  oo <- match(names(co$est), names(cp$est))
  stopifnot(!anyNA(oo), length(oo) == length(cp$est))
  cp$est <- cp$est[oo]; cp$se <- cp$se[oo]; cp$V <- cp$V[oo, oo]
  stopifnot(identical(names(co$est), names(cp$est)), identical(rownames(co$V), rownames(cp$V)))
  r_est <- ratio(cp$est, co$est); r_se <- ratio(cp$se, co$se); r_T3 <- ratio(rp$T3, ro$T3)
  r_V <- ratio(cp$V, co$V)
  setx("order_est_maxratio", max(r_est)); setx("order_se_maxratio", max(r_se))
  setx("order_T3_ratio", r_T3); setx("order_vcov_maxratio_diag", max(r_V))
  setx("order_est_maxabsdiff", max(abs(cp$est - co$est))); setx("order_T3_absdiff", abs(rp$T3 - ro$T3))
  setx("perm_T3", rp$T3); setx("perm_df", rp$df)
  setx("n_free_expected", nrow(dtab)); setx("n_free", n); setx("n_free_unrotated", ro$nfree_unrot)
  # largest ratios are recorded whether the check passes or stops; the stop message names them
  msg <- sprintf("order check: largest ratios est %.3f (%s), se %.3f (%s), T3 %.3f (%.6f vs %.6f), df %g vs %g",
                 max(r_est), names(r_est)[which.max(r_est)], max(r_se), names(r_se)[which.max(r_se)],
                 r_T3, rp$T3, ro$T3, rp$df, ro$df)
  chk(all(r_est <= 1) && all(r_se <= 1) && r_T3 <= 1 && rp$df == ro$df, msg)
  xr <- X$xr

  # ---- records: fixture values from the ORIGINAL-order fit, canonical frame -------------
  lo <- names(co$est); same_lab <- NA_real_
  if (!is.null(LAVV) && any(LAVV$case == nm)) {
    lr <- unique(LAVV$row[LAVV$case == nm])
    same_lab <- as.numeric(setequal(lr, lo))
    if (same_lab == 1) lo <- lr
    else cat("NOTE: case ", nm, ": label sets differ from lavaan_esem_mb_vcov.csv; own order used for the files\n", sep = "")
  } else if (!is.null(LAV)) {
    ll_lab <- LAV$label[LAV$case == nm & LAV$quantity == "est"]
    same_lab <- as.numeric(setequal(ll_lab, lo))
    if (same_lab == 1) lo <- ll_lab
    else cat("NOTE: case ", nm, ": label sets differ from lavaan_esem_mb.csv; own order used for the files\n", sep = "")
  }
  if (!is.na(same_lab)) xr[["lav_labels_equal"]] <- same_lab
  idx_c <- match(lo, names(co$est))
  Vo <- co$V[idx_c, idx_c]; dimnames(Vo) <- list(lo, lo)
  ll <- which(lower.tri(Vo, diag = TRUE), arr.ind = TRUE)
  mk <- function(q, lab, v) mkrow(nm, q, lab, v)
  idx_lab <- character(0); idx_val <- numeric(0); mq_lab <- character(0); mq_val <- numeric(0); q_lab <- character(0); q_val <- numeric(0)
  for (k in seq_len(K)) {
    Lc <- co$cns[[k]]$L
    idx_lab <- c(idx_lab, paste0("index_", bt(k), "_", fk(k)))
    idx_val <- c(idx_val, vapply(seq_len(ncol(Lc)), function(j) mean(which(abs(Lc[, j]) >= 0.8 * max(abs(Lc[, j])))), numeric(1)))
    mq_lab <- c(mq_lab, paste0("minabs_over_sqrteps_", bt(k))); mq_val <- c(mq_val, min(abs(Lc)) / sqrt(eps))
    q_lab <- c(q_lab, paste0("Q_", bt(k))); q_val <- c(q_val, geomin_Q(Lc, eps))
  }
  rws <- rbind(
    mk("status", "reference", 1),
    mk("test", c("T3", "df"), c(ro$T3, ro$df)),
    mk("fit", c("rmsea", "cfi", "tli"), c(ro$rmsea, ro$cfi, ro$tli)),
    mk("rot", c("eps", "N", q_lab), c(eps, N, q_val)),
    mk("est", lo, co$est[lo]), mk("se", lo, co$se[lo]),
    mk("order", c(idx_lab, mq_lab), c(idx_val, mq_val)),
    mk("check", names(xr), unlist(xr)))
  vr <- data.frame(case = nm, row = lo[ll[, 1]], col = lo[ll[, 2]], value = Vo[ll], stringsAsFactors = FALSE)
  cat(sprintf("case %-3s T3 %.4f df %d | order check max ratio est %.3f se %.3f T3 %.3f | canon perm %s sign %s | free %d\n",
              nm, ro$T3, ro$df, max(r_est), max(r_se), r_T3,
              paste(vapply(co$cns, function(z) paste(z$perm, collapse = ""), ""), collapse = "/"),
              paste(vapply(co$cns, function(z) paste(ifelse(z$signs > 0, "+", "-"), collapse = ""), ""), collapse = "/"), n))
  list(rows = rws, vrows = vr,
       man = c(sprintf("case %s data md5 %s", nm, dmd5),
               sprintf("case %s eps %s (one value for every block)", nm, format(eps, scientific = FALSE)),
               sprintf("case %s Mplus summary (orig): %s", nm, ro$summary),
               sprintf("case %s md5 %s.inp %s", nm, ro$base, ro$md5[["inp"]]),
               sprintf("case %s md5 %s.out %s", nm, ro$base, ro$md5[["out"]]),
               sprintf("case %s md5 %s.inp %s", nm, rp$base, rp$md5[["inp"]]),
               sprintf("case %s md5 %s.out %s", nm, rp$base, rp$md5[["out"]])))
}

outcome <- character(0)
for (nm in RUN_NAMES) {
  X <- new.env(); X$xr <- list()
  r <- tryCatch(do_case(nm, X),
                global_stop = function(e) stop(e),
                error = function(e) structure(list(reason = conditionMessage(e)), class = "noref"))
  if (inherits(r, "noref")) {
    cat(sprintf("case %-3s NO REFERENCE: %s\n", nm, r$reason))
    outcome[nm] <- "no reference"
    xx <- X$xr[!vapply(X$xr, function(v) length(v) != 1L || is.na(v), logical(1))]
    rows[[nm]] <- rbind(mkrow(nm, "status", paste0("no reference: ", sanitize(r$reason)), 0),
                        if (length(xx)) mkrow(nm, "check", names(xx), unlist(xx)))
    man_lines <- c(man_lines, paste0("case ", nm, ": NO REFERENCE (stop reason, verbatim): ", r$reason))
    for (b in sprintf("esem_mb_%s_%s", nm, c("orig", "perm"))) for (ex in c(".inp", ".out")) {
      pth <- file.path(WORK, paste0(b, ex))
      if (file.exists(pth)) man_lines <- c(man_lines, sprintf("case %s md5 %s%s %s", nm, b, ex, unname(tools::md5sum(pth))))
    }
  } else {
    outcome[nm] <- "reference written"
    rows[[nm]] <- r$rows; vrows[[nm]] <- r$vrows; man_lines <- c(man_lines, r$man)
  }
}
cat("\nPer-case outcome:\n", paste0("  ", names(outcome), ": ", outcome, collapse = "\n"), "\n", sep = "")

if (DIAG) stop("diagnostic mode (DWLSMV_MPLUS_DIAG): nothing written")
out  <- do.call(rbind, rows);  rownames(out)  <- NULL
vout <- if (length(vrows)) do.call(rbind, vrows) else data.frame(case = character(0), row = character(0), col = character(0), value = numeric(0))
rownames(vout) <- NULL
stopifnot(!anyNA(out$value), !anyNA(vout$value), !anyDuplicated(out[, c("case", "quantity", "label")]))
f1p <- file.path(OUT, "mplus_esem_mb.csv")
f2p <- file.path(OUT, "mplus_esem_mb_vcov.csv")
write_csv_lf(transform(out,  value = fmt17(value)), f1p)
write_csv_lf(transform(vout, value = fmt17(value)), f2p)

write_manifest(MAN, c(f1p, f2p),
  seeds = "no seed option set; Mplus default random-start sequence (RSTARTS = 30), one run per case and order",
  extra = list(packages = c(
    paste("Mplus", sub("^Mplus VERSION ", "", MPLUS_BANNER), "(banner asserted on every output)"),
    "ESTIMATOR = WLSMV; PARAMETERIZATION = DELTA; ROTATION = GEOMIN (OBLIQUE eps), ONE eps per case for every block: .0001 for mbf mbz mbi mbr mbp mbo mbg, .001 for mbc (spec.md, D9 choice)",
    paste0("CONVERGENCE = ", format(CONV, scientific = FALSE), " (owner G2, 2026-12-04, chosen after measuring: gate-d.md G3 result)"),
    paste0("ROWSTANDARDIZATION = ", ROWSTD, " (written out, as the probe p3 and the c1 runs); RSTARTS = ", RSTARTS,
           "; every other rotation and convergence setting at Mplus's default (printed in each .out, summarised below)"),
    "model: block k Fa-Fb BY <block items> (*k); outside factors G BY first* others, G@1 (lavaan std.lv TRUE); paths ON (one line per predicted factor); free covariances between groups WITH; fixed-0 covariances Fa-Fb WITH Fc-Fd@0; residual covariances WITH; OUTPUT TECH1 TECH3; SAVEDATA RESULTS, TECH3",
    "inputs: fixtures/data/esem_mb_{mbf,mbz,mbi,mbr,mbp,mbc,mbo,mbg}.csv (md5 asserted against MANIFEST_esem_mb_data.json) written headerless; each case run in the original and the permuted item order (items reversed within each block and each outside factor; block order and factor names fixed; a shared item once)",
    "specification: docs/notes/esem-release-d/d9/spec.md; C4: docs/notes/esem-release-c/c4-mplus/tolerances.md, docs/notes/esem-release-c/c4-alignment.md",
    paste("helper md5 fixtures/generate/esem_mb_common.R", unname(tools::md5sum(file.path(GEN_DIR, "esem_mb_common.R")))),
    if (!is.null(LAV)) paste("lavaan fixture used for the cross-check and the order: fixtures/expected/lavaan_esem_mb.csv md5", unname(tools::md5sum(LAVP)))
    else "lavaan fixture ABSENT (DWLSMV_D9_NOLAV): cross-check skipped",
    "dwlsmv_canon, geomin_Q, lab_of, perms restated verbatim from gen_esem_lavaan.R and compared with its text at run time; the declarations (B1.., X4, P4, P6, mk_pat, pat_*) restated verbatim from gen_esem_mb_data.R and compared with its text at run time",
    "dwlsmv_canon is applied to each block separately on that block's raw rows; the signed permutation is block-diagonal and acts with the product of the signs of the block factors in a label; the partition against the declared table is asserted",
    "a stop is per case (outcome no reference, reason verbatim below); only self-tests, a missing executable, a wrong Mplus version and a restated-text or data-md5 mismatch stop the run",
    "order check (stop 6): both runs canonicalised in the original labels, |a - b| <= 1e-4 + 1e-3 |b| on est, se, T3, original order as b, df exact; measured ratios are check rows order_*",
    "est/se/T3 are the RESULTS values (8 significant digits), each asserted to round to the printed three-decimal MODEL RESULTS value; the covariance is the rotated block of the saved TECH3 file, asserted against the saved SEs to 1e-6 relative",
    man_lines,
    R.version.string)))

cat("mplus_esem_mb.csv, mplus_esem_mb_vcov.csv and", MAN, "written.\n")
