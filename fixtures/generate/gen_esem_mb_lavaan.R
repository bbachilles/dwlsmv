# ---------------------------------------------------------------------------
# Drafted by a read-only agent (Release D, session D9, 2026-12-17). Reviewed against
# E-127 (committed before any run) and executed by the main
# session from the repository root 2026-12-17 (R 4.6.0, lavaan 0.7-3 from LAVAAN_LIB), after
# gen_esem_mb_data.R: every check held in all eight cases, P3 passed in all eight; the only
# warnings are C4's class-(B) route warnings (mbi, mbc); the fixtures are byte-identical to the
# agent's scratch run; no change by the main session.
#
# Changed 2026-12-21 (session D12c; owner's decision, 2026-12-21): lavaan's estimation uses its
# Gauss-Newton optimizer, max_iter 500, tol_x and tol_g 1e-12 (OPTIM_EXTRA), in every fit of both
# routes. The default (nlminb, relative tolerance 1e-10) stops short of lavaan's own minimum, and
# geomin's small epsilon amplifies that gap in the SEs of near-zero loadings: it caused D12a's four
# SE-row misses (E-127). The setting passed a gate frozen
# before it ran, on all eight cases (same directory, third amendment; gate_gn.R, which
# reads this file at 2fb40f09, before the change). Nothing else changed: no model, seed or tolerance.
#
# dwlsmv fixture generation -- tier 2: lavaan 0.7-3 references for MULTI-BLOCK
# ordinal ESEM (Release D, session D9; spec E-127,
# which is binding; carries gen_esem_lavaan.R (C4) over unchanged; facts:
# E-127 sections 1-3).
#
# lavaan's sem() with SEVERAL efa() blocks (oblique geomin), exogenous or predicted,
# outside CFA factors, on the eight tier-1 cases of gen_esem_mb_data.R
# (esem_mb_mbf, mbz, mbi, mbr, mbp, mbc, mbo, mbg). Pinned options are C4's
# except the optimizer (2026-12-21, above): lavaan 0.7-3 from LAVAAN_LIB; estimator
# WLSMV, parameterization delta,
# test scaled.shifted, zero.add c(.5, 0), zero.keep.margins TRUE, information.bread
# "expected", std.lv TRUE; rotation geomin, rstarts 30 seeded per case, row_weights
# "none", std_ov FALSE (comparator setting and, by decision I1, the convention: each
# block's criterion reads that block's own raw rows, shared items included), gpa_tol
# 1e-12, gpa_algorithm "bb", max_iter 10000, order_lv_by "index", orthogonal FALSE,
# rotation.se bordered. Block k is written efa("bk")*F.. + efa("bk")*F.. =~ items;
# an item of two blocks (mbi, y4) is listed under both labels; mbz writes the four
# cross-block covariances as fixed 0 (F1 ~~ 0*F3 ...).
#
# EPSILON [D9 choice, spec.md]: ONE value per case, never per block (lavaan passes the
# single geomin_epsilon to every efa set). It is eps_rule(max_k m_k): 1e-4 for the seven
# cases whose blocks all have m = 2, 1e-3 for mbc (m = 2, 2, 3) in EVERY block. Both are
# asserted against the table fixed in the spec. The manifest records eps per case.
#
# Declared patterns: the pat_* constructors of gen_esem_mb_data.R are REPRODUCED here
# (that generator is not sourced: it writes files). Drift is excluded by asserting that
# the declared blocks, paths, free and fixed-0 covariances and rescovs, and p and q,
# appear VERBATIM in the data manifest's own description lines, and that every data
# file's md5 equals MANIFEST_esem_mb_data.json. The same declaration drives the lavaan
# syntax, closed_class_mb() on the declared pattern, the declared free-parameter list and
# the free-parameter and degrees-of-freedom counts.
#
# CHECKS (spec.md "Checks"; C4's, per block where a block is meant). Every tolerance is
# C4's, fixed before any run; none is new or changed. If one fails the generator STOPS;
# nothing is loosened here (report instead).
#   1  closed_class_mb() (esem_mb_common.R) on the FITTED, rotated parTable; also the
#      free table must equal the declared list (loads, paths, free covariances incl.
#      each block's interior, rescovs), fixed entries must be exactly the unit variances
#      and the declared fixed-0 covariances, and the free count and the standard df
#      (nw - n_free + sum_k m_k(m_k-1)) are re-derived from the declaration.
#      Every latent Psi diagonal (block and outside factors) is asserted 1 (std.lv fixes
#      a disturbance variance at 1; a predicted block's Psi_kk diagonal is that).
#   2  Permuted item order. The items of EACH BLOCK are reversed within the block and the
#      items of each outside factor within the factor; block order and factor names do not
#      change; an item of two groups appears ONCE, at the place given by the first group in
#      declaration order (blocks b1..bK, then outside factors) that lists it; the data
#      columns are reordered likewise; the map is asserted a bijection. Three properties,
#      never merged:
#      P1 DIAGNOSTIC (rows p1_*), never asserted: raw-data permuted refit vs original.
#      P2 SANITY: original-order model from the original fit's Stage-1 statistics (sample.cov
#         / sample.mean / sample.th with th.idx / sample.nobs / nacov / wls.v, start =
#         "simple") vs the raw-data fit: statistics EXACTLY equal, df exact, fmin 1e-7
#         relative, estimates 1e-5 absolute.
#      P3 DECIDING: permuted-statistics route vs original-order-statistics route (same
#         route, same start): fmin and T3 1e-7 relative, df exact, estimates 1e-5 absolute,
#         SEs 1e-4 relative, scale-free fit indices 1e-7 absolute, chi-square-type fit
#         indices 1e-7 relative (owner 2026-12-04 after measuring).
#      D9's done criterion: EVERY CASE PASSES P3. A failure goes to the owner, never loosened.
#      ALIGNMENT (not a tolerance), PER BLOCK: dwlsmv_canon() (copied VERBATIM from
#      gen_esem_lavaan.R with its self-tests and mutated-rule tests) on each block's raw rows
#      in the block's item order (shared items included); the block-diagonal signed
#      permutation is composed from the per-block ones, each asserted a signed permutation;
#      the exhaustive search over m_k! 2^m_k signed permutations runs per block as a
#      CROSS-CHECK only (a different pick stops the run), best and second-best max|dLambda|
#      recorded per block. The signed permutation acts on exactly the labels that involve a
#      block factor, with the PRODUCT of the signs of every block factor in the label
#      (block loadings, within-block Psi incl. a predicted block's disturbance covariance,
#      cross-block covariances, paths between blocks, paths and covariances between a block
#      factor and an outside factor), and on the same rows and columns of vcov. Every other
#      label (thresholds, outside loadings, outside psi, rescov) maps to itself with sign +;
#      the partition is asserted against the DECLARATION, not only the table. lavaan's posted
#      solution is asserted canonical per block in its own item order, key 1 deciding every
#      adjacent pair in every block; key-1 values, smallest gap, sign margin and membership
#      margin are recorded per block (rows ..._b<k>_...).
#   3  I1 per block: at lavaan's estimate the oblique geomin criterion on the block's raw
#      rows, stationarity (base-R GPA projected gradient) <= 1e-6 asserted per block.
#      DIAGNOSTIC only: the same norm with rows scaled as std_ov = TRUE.
#   4  Constraint residual of the bordered rotation system at lavaan's estimate, recorded.
#   5  Any warning on a raw-data fit stops the run; warnings on the statistics-route fits
#      are recorded verbatim, not fatal (C4's class-(B) route warnings, same handling).
#
#   Diagnostic mode: DWLSMV_ESEM_DIAG=1 continues past a failed check and prints every
#   one; it NEVER writes a fixture.
#   Smoke mode: DWLSMV_D9_OUTDIR=<dir> redirects BOTH outputs and the manifest into <dir>
#   (nothing is written under fixtures/); DWLSMV_D9_CASES=mbf,mbz restricts the cases and
#   is refused unless DWLSMV_D9_OUTDIR is set. A normal run sets neither.
#
# Output (long format as C4; columns unchanged)
#   fixtures/expected/lavaan_esem_mb.csv        case, quantity, label, value
#     test    T, df, trM, trM2, a, b, T3
#     fit     fitMeasures rows and fmin
#     rot     eps, Q (sum over blocks of the raw-row criterion), Q_b<k>, N, gpa_tol, r1, r2, ...
#     est, se every free parameter; labels "y1|t1", "F1=~y1", "F3~F1" (outcome ~ predictor),
#             "G~F1", "F2~~F1" (higher-positioned name first: block factors in order, then
#             outside factors, then items)
#     order   index_b<k>_F<j> (mean position, in the block's item order, of |loading| >= .8
#             max in the column) and minabs_over_sqrteps_b<k>
#     check   every measured value; per-block rows carry b<k> in the label
#   fixtures/expected/lavaan_esem_mb_vcov.csv   case, row, col, value; lower triangle
#   fixtures/MANIFEST_lavaan_esem_mb.json       versions, options, seeds, eps per case,
#                                               warnings verbatim, measured checks
#
# Read with stringcols(_all) and strtoreal(), delimiters(",") (a project rule). Values are
# written with 17 significant digits.
# Run from the repository root:  Rscript fixtures/generate/gen_esem_mb_lavaan.R
# ---------------------------------------------------------------------------
#
# SPDX-License-Identifier: GPL-3.0-or-later
# SPDX-FileCopyrightText: 2026 Erik Ruzek

GEN_DIR <- file.path("fixtures", "generate")
source(file.path(GEN_DIR, "00_common.R"))
source(file.path(GEN_DIR, "esem_common.R"))        # case_sums_distinct
source(file.path(GEN_DIR, "esem_mb_common.R"))     # closed_class_mb, block_roles_mb, decl_loads_mb

LAVAAN_LIB <- Sys.getenv("DWLSMV_LAVAAN_LIB",
                         file.path(Sys.getenv("LOCALAPPDATA"), "R", "lib-lavaan-0.7-3"))
stopifnot(dir.exists(LAVAAN_LIB),
          as.character(packageVersion("lavaan", lib.loc = LAVAAN_LIB)) == "0.7.3")
if (isNamespaceLoaded("lavaan"))
  stop("lavaan is already loaded from another library; start a fresh R session.")
library(lavaan, lib.loc = LAVAAN_LIB)
stopifnot(as.character(packageVersion("lavaan")) == "0.7.3",
          normalizePath(find.package("lavaan")) ==
            normalizePath(file.path(LAVAAN_LIB, "lavaan")))

OUTDIR <- Sys.getenv("DWLSMV_D9_OUTDIR")
ONLY   <- Sys.getenv("DWLSMV_D9_CASES")
if (nzchar(OUTDIR)) {
  dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)
  OUT <- OUTDIR
  MAN <- file.path(OUTDIR, "MANIFEST_lavaan_esem_mb.json")
} else {
  if (nzchar(ONLY)) stop("DWLSMV_D9_CASES is a smoke-run setting and needs DWLSMV_D9_OUTDIR")
  OUT <- file.path("fixtures", "expected")
  MAN <- file.path("fixtures", "MANIFEST_lavaan_esem_mb.json")
}
DATA_DIR <- file.path("fixtures", "data")
DMAN     <- file.path("fixtures", "MANIFEST_esem_mb_data.json")
SEED <- 20261217      # D9 choice: the data generator's seed; per case SEED + sum(utf8ToInt(case)), as case_seed there

GPA_TOL  <- 1e-12
GPA_ALG  <- "bb"
MAX_ITER <- 10000L
STD_OV   <- FALSE
BREAD    <- "expected"
RSTARTS  <- 30L

# tolerances fixed BEFORE any run (C4, unchanged)
TOL_FMIN <- 1e-7; TOL_T3 <- 1e-7; TOL_FIT <- 1e-7; TOL_EST <- 1e-5; TOL_SE <- 1e-4
TOL_I1   <- 1e-6
SAN_FMIN <- 1e-7; SAN_EST <- 1e-5; TOL_CHI <- 1e-7
# lavaan's Gauss-Newton optimizer (owner, 2026-12-21; header). TOL_GRAD is the gate's check 1 bound,
# frozen before the gate ran (E-127, third amendment).
GN_ARGS <- list(max_iter = 500L, tol_x = 1e-12, tol_g = 1e-12)
OPTIM_EXTRA <- list(optim.method = "GN", gn.args = GN_ARGS)
TOL_GRAD <- 1e-9
DIAG  <- nzchar(Sys.getenv("DWLSMV_ESEM_DIAG"))
FAILS <- character(0)
chk <- function(ok, what) {
  if (!isTRUE(ok)) {
    if (!DIAG) stop("check failed: ", what, call. = FALSE)
    FAILS <<- c(FAILS, what)
  }
  invisible(ok)
}

FM <- c("chisq.scaled", "df", "baseline.chisq", "baseline.chisq.scaled", "baseline.df",
        "rmsea.scaled", "cfi.scaled", "tli.scaled", "ntotal")

eps_rule <- function(m) if (m == 2) 1e-4 else if (m == 3) 1e-3 else 1e-2
case_seed <- function(nm) SEED + sum(utf8ToInt(nm))
sm <- function(x) if (length(x)) paste(x, collapse = " ") else "none"     # as gen_esem_mb_data.R

CASE_NAMES <- c("mbf", "mbz", "mbi", "mbr", "mbp", "mbc", "mbo", "mbg")
case_sums_distinct(CASE_NAMES)
esem_selftest_closed_class_mb()
# epsilon per case, fixed in spec.md before any run (one value per case, never per block)
EPS_SPEC <- c(mbf = 1e-4, mbz = 1e-4, mbi = 1e-4, mbr = 1e-4, mbp = 1e-4, mbc = 1e-3, mbo = 1e-4, mbg = 1e-4)

# --- declared patterns: REPRODUCED from gen_esem_mb_data.R (same constructors) ---------
mk_pat <- function(blocks, outside = character(0), out_loads = character(0), paths = character(0),
                   covs = character(0), zero_covs = character(0), rescovs = character(0)) {
  list(blocks = blocks, outside = outside, loads = c(decl_loads_mb(blocks), out_loads),
       paths = paths, covs = covs, zero_covs = zero_covs, rescovs = rescovs,
       fixed_nonzero = character(0), equalities = character(0))
}
B1  <- list(factors = c("F1", "F2"), items = 1:6)
B2  <- list(factors = c("F3", "F4"), items = 7:12)
B3  <- list(factors = c("F5", "F6", "F7"), items = 13:21)
X4  <- c("F1~~F3", "F1~~F4", "F2~~F3", "F2~~F4")
P4  <- c("F3<-F1", "F3<-F2", "F4<-F1", "F4<-F2")
P6  <- c("F5<-F3", "F5<-F4", "F6<-F3", "F6<-F4", "F7<-F3", "F7<-F4")
B2two <- list(factors = B2$factors, items = c(4L, B2$items))
B2g   <- list(factors = c("F3", "F4"), items = 10:15)
PAT <- list(
  mbf = mk_pat(list(B1, B2), covs = X4),
  mbz = mk_pat(list(B1, B2), zero_covs = X4),
  mbi = mk_pat(list(B1, B2two), covs = X4),
  mbr = mk_pat(list(B1, B2), covs = X4, rescovs = "y2~~y8"),
  mbp = mk_pat(list(B1, B2), paths = P4, covs = "F3~~F4"),
  mbc = mk_pat(list(B1, B2, B3), paths = c(P4, P6), covs = c("F3~~F4", "F5~~F6", "F5~~F7", "F6~~F7")),
  mbo = mk_pat(list(B1, B2), outside = "G", out_loads = sprintf("y%d<-G", 13:15),
               paths = c("F1<-G", "F2<-G", P4), covs = c("F1~~F2", "F3~~F4")),
  mbg = mk_pat(list(B1, B2g), outside = "G", out_loads = sprintf("y%d<-G", 7:9),
               paths = c("G<-F1", "G<-F2", "F3<-G", "F4<-G"), covs = "F3~~F4"))
P_ITEMS <- c(mbf = 12L, mbz = 12L, mbi = 12L, mbr = 12L, mbp = 12L, mbc = 21L, mbo = 15L, mbg = 15L)
stopifnot(identical(names(PAT), CASE_NAMES), identical(names(P_ITEMS), CASE_NAMES))

# the description lines gen_esem_mb_data.R wrote into its manifest, rebuilt from MY declaration
mb_desc_lines <- function(nm, p, pat) {
  fnames <- c(unlist(lapply(pat$blocks, function(b) b$factors)), pat$outside)
  pred <- block_roles_mb(pat)
  blk <- vapply(seq_along(pat$blocks), function(k)
    sprintf("b%d = %s on %s (%s)", k, paste(pat$blocks[[k]]$factors, collapse = ","),
            paste0("y", range(pat$blocks[[k]]$items), collapse = "-"),
            if (pred[k]) "predicted" else "exogenous"), "")
  two <- names(which(table(unlist(lapply(pat$blocks, function(b) b$items))) > 1))
  c(sprintf("case %s: p %d, q %d (factors in order %s), %d categories", nm, p, length(fnames),
            paste(fnames, collapse = " "), 4L),
    sprintf("case %s blocks: %s; items in two blocks: %s", nm, paste(blk, collapse = "; "), sm(two)),
    sprintf("case %s declared: paths %s | free covariances %s | fixed-0 covariances %s | rescovs %s",
            nm, sm(pat$paths), sm(pat$covs), sm(pat$zero_covs), sm(pat$rescovs)))
}
stopifnot(file.exists(DMAN))
dman_txt <- paste(readLines(DMAN, warn = FALSE), collapse = "\n")

# --- case structure derived from the declaration --------------------------------------------
make_cs <- function(nm) {
  pat <- PAT[[nm]]; blocks <- pat$blocks; K <- length(blocks)
  fn_k <- lapply(blocks, function(b) b$factors)
  lp <- strsplit(pat$loads, "<-", fixed = TRUE)
  li <- vapply(lp, `[`, "", 1); lf <- vapply(lp, `[`, "", 2)
  outs <- as.character(pat$outside)
  out_items <- setNames(lapply(outs, function(g) as.integer(sub("^y", "", li[lf == g]))), outs)
  list(nm = nm, p = P_ITEMS[[nm]], pat = pat, K = K, blocks = blocks, fn_k = fn_k,
       bf = unlist(fn_k), outs = outs, out_items = out_items,
       eps = eps_rule(max(vapply(fn_k, length, 1L))))
}
make_pos <- function(cs) {
  nm <- c(cs$bf, cs$outs, sprintf("y%d", seq_len(60)))
  setNames(seq_along(nm), nm)
}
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
# the declared free parameters, as a table (op, lhs, rhs, label); fixed-0 covariances apart
decl_table <- function(cs) {
  pat <- cs$pat; pos <- make_pos(cs)
  ld <- strsplit(pat$loads, "<-", fixed = TRUE)
  d1 <- data.frame(op = "=~", lhs = vapply(ld, `[`, "", 2), rhs = vapply(ld, `[`, "", 1), stringsAsFactors = FALSE)
  pa <- strsplit(pat$paths, "<-", fixed = TRUE)
  d2 <- if (length(pa)) data.frame(op = "~", lhs = vapply(pa, `[`, "", 1), rhs = vapply(pa, `[`, "", 2),
                                   stringsAsFactors = FALSE) else d1[0, ]
  pairs <- function(x) {
    if (!length(x)) return(data.frame(op = character(0), lhs = character(0), rhs = character(0), stringsAsFactors = FALSE))
    z <- lapply(strsplit(x, "~~", fixed = TRUE), function(z) z[order(-pos[z])])
    data.frame(op = "~~", lhs = vapply(z, `[`, "", 1), rhs = vapply(z, `[`, "", 2), stringsAsFactors = FALSE)
  }
  within <- unlist(lapply(cs$fn_k, function(f)
    if (length(f) > 1) vapply(combn(f, 2, simplify = FALSE), function(z) paste0(z[1], "~~", z[2]), "") else character(0)))
  fc <- pairs(unique(c(pat$covs, within)))
  fc <- fc[!duplicated(paste(fc$lhs, fc$rhs)), ]
  rc <- strsplit(pat$rescovs, "~~", fixed = TRUE)
  d4 <- if (length(rc)) data.frame(op = "~~", lhs = vapply(rc, function(z) z[order(-pos[z])][1], ""),
                                   rhs = vapply(rc, function(z) z[order(-pos[z])][2], ""), stringsAsFactors = FALSE) else d1[0, ]
  d <- rbind(d1, d2, fc, d4)
  d$label <- mapply(lab_of, d$op, d$lhs, d$rhs, MoreArgs = list(pos = pos))
  stopifnot(!anyDuplicated(d$label))
  zero <- pairs(pat$zero_covs)
  zero_lab <- if (nrow(zero)) mapply(lab_of, zero$op, zero$lhs, zero$rhs, MoreArgs = list(pos = pos)) else character(0)
  stopifnot(!any(zero_lab %in% d$label))
  list(d = d, zero = zero, zero_lab = unname(zero_lab),
       ff_lab = d$label[d$op == "~~" & d$lhs %in% c(cs$bf, cs$outs) & d$rhs %in% c(cs$bf, cs$outs)])
}

# lavaan syntax from the declaration; blk_order is a LIST of item vectors (one per block),
# outs_order a named list (one per outside factor)
model_syntax <- function(cs, blk_order, outs_order) {
  pat <- cs$pat; lines <- character(0)
  for (k in seq_len(cs$K))
    lines <- c(lines, paste(paste(sprintf('efa("b%d")*%s', k, cs$fn_k[[k]]), collapse = " + "), "=~",
                            paste(sprintf("y%d", blk_order[[k]]), collapse = " + ")))
  for (g in cs$outs)
    lines <- c(lines, paste(g, "=~", paste(sprintf("y%d", outs_order[[g]]), collapse = " + ")))
  if (length(pat$paths)) {
    pa <- strsplit(pat$paths, "<-", fixed = TRUE)
    to <- vapply(pa, `[`, "", 1); fr <- vapply(pa, `[`, "", 2)
    for (g in unique(to)) lines <- c(lines, paste(g, "~", paste(fr[to == g], collapse = " + ")))
  }
  # fixed-0 covariances are written; FREE covariances (cross-block, and each block's interior,
  # a predicted block's disturbance covariance included) are lavaan's defaults and are
  # ASSERTED present in the free table, never written
  for (z in strsplit(pat$zero_covs, "~~", fixed = TRUE)) lines <- c(lines, paste(z[1], "~~ 0*", z[2], sep = ""))
  for (r in pat$rescovs) lines <- c(lines, gsub("~~", " ~~ ", r, fixed = TRUE))
  paste(lines, collapse = "\n")
}

free_table <- function(fit, cs) {
  pt  <- parTable(fit)
  fi  <- which(pt$free > 0); fi <- fi[order(pt$free[fi])]
  pos <- make_pos(cs)
  d <- data.frame(op = pt$op[fi], lhs = pt$lhs[fi], rhs = pt$rhs[fi],
                  est = pt$est[fi], se = pt$se[fi], stringsAsFactors = FALSE)
  d$label <- mapply(lab_of, d$op, d$lhs, d$rhs, MoreArgs = list(pos = pos))
  stopifnot(!anyDuplicated(d$label), !anyNA(d$est), !anyNA(d$se))
  d
}

# --- fitting --------------------------------------------------------------------------------
fit_one <- function(dat, cs, blk_order, outs_order, rot, eps, wrn_env) {
  yn <- names(dat)
  mod <- model_syntax(cs, blk_order, outs_order)
  args <- list(model = mod, data = dat, ordered = yn, estimator = "WLSMV",
               parameterization = "delta", test = "scaled.shifted",
               zero.add = c(0.5, 0.0), zero.keep.margins = TRUE, std.lv = TRUE,
               information.bread = BREAD, rotation = rot)
  args <- c(args, OPTIM_EXTRA)
  if (rot == "geomin")
    args$rotation.args <- list(geomin_epsilon = eps, rstarts = RSTARTS,
                               row_weights = "none", std_ov = STD_OV,
                               gpa_tol = GPA_TOL, gpa_algorithm = GPA_ALG,
                               max_iter = MAX_ITER, order_lv_by = "index",
                               orthogonal = FALSE)
  withCallingHandlers(do.call(lavaan::sem, args),
    warning = function(w) { wrn_env$w <- c(wrn_env$w, conditionMessage(w))
                            invokeRestart("muffleWarning") })
}

# --- geomin criterion and the oblique GPA stationarity measure (base R) ---------------------
geomin_Q <- function(L, eps) sum(exp(rowSums(log(L^2 + eps)) / ncol(L)))
geomin_Gq <- function(L, eps) {                      # dQ/dL
  m <- ncol(L)
  (2 * L / (m * (L^2 + eps))) * exp(rowSums(log(L^2 + eps)) / m)
}
gpa_oblq_norm <- function(L, Phi, eps) {
  Tm <- chol(Phi)
  G  <- -t(t(L) %*% geomin_Gq(L, eps) %*% solve(Tm))
  Gp <- G - Tm %*% diag(c(rep(1, nrow(Tm)) %*% (Tm * G)), nrow(Tm))
  sqrt(sum(diag(crossprod(Gp))))
}
{
  set.seed(1)
  L0 <- matrix(runif(12, -.8, .8), 6, 2); e0 <- 1e-3; h <- 1e-6
  Gn <- L0
  for (i in seq_along(L0)) { Lp <- L0; Lm <- L0; Lp[i] <- Lp[i] + h; Lm[i] <- Lm[i] - h
                             Gn[i] <- (geomin_Q(Lp, e0) - geomin_Q(Lm, e0)) / (2 * h) }
  P0 <- matrix(c(1, .3, .3, 1), 2)
  stopifnot(max(abs(Gn - geomin_Gq(L0, e0))) < 1e-6, gpa_oblq_norm(L0, P0, e0) > 1e-3)
}

perms <- function(n) {
  if (n == 1) return(matrix(1L, 1, 1))
  do.call(rbind, lapply(seq_len(n), function(i) {
    sub <- perms(n - 1); rest <- setdiff(seq_len(n), i)
    cbind(i, matrix(rest[sub], nrow(sub)))
  }))
}
fmt17 <- function(x) sprintf("%.17g", x)

# --- dwlsmv's canonical sign and column order: COPIED VERBATIM from gen_esem_lavaan.R ------
# (spec Module 12, "Sign and column order")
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

minrv <- function(fit) min(diag(lavInspect(fit, "est")$theta))

rows <- list(); vrows <- list(); seeds <- numeric(0); wrn_log <- character(0)
chk_log <- character(0); eps_log <- character(0); opt_log <- character(0)
run_cases <- if (nzchar(ONLY)) strsplit(ONLY, ",", fixed = TRUE)[[1]] else CASE_NAMES
stopifnot(all(run_cases %in% CASE_NAMES))
for (nm in run_cases) {
  cs  <- make_cs(nm); K <- cs$K; eps <- cs$eps; fn_k <- cs$fn_k; bf <- cs$bf
  allf <- c(bf, cs$outs); pos <- make_pos(cs)
  stopifnot(eps == EPS_SPEC[[nm]])
  # the declared pattern is closed (before anything is fitted), and is the pattern the data
  # generator declared: its own description lines and every data md5 are in its manifest
  stopifnot(isTRUE(closed_class_mb(cs$pat)))
  dl <- mb_desc_lines(nm, cs$p, cs$pat)
  for (z in dl) if (!grepl(z, dman_txt, fixed = TRUE))
    stop("declared pattern of case ", nm, " differs from the data manifest line: ", z)
  dfile <- file.path(DATA_DIR, sprintf("esem_mb_%s.csv", nm))
  md5_man <- regmatches(dman_txt, regexec(sprintf('"fixtures/data/esem_mb_%s.csv": "([0-9a-f]{32})"', nm), dman_txt))[[1]][2]
  stopifnot(!is.na(md5_man), unname(tools::md5sum(dfile)) == md5_man)
  dat <- read.csv(dfile); dat[] <- lapply(dat, ordered)
  N   <- nrow(dat); yn <- names(dat); np <- length(yn)
  stopifnot(np == cs$p, identical(yn, sprintf("y%d", seq_len(np))),
            all(vapply(dat, nlevels, 1L) == 4L))
  blk_o <- lapply(cs$blocks, function(b) as.integer(b$items))      # original item order, per block
  outs_o <- cs$out_items
  bn_k  <- lapply(blk_o, function(v) sprintf("y%d", v))
  wenv <- new.env(); wenv$w <- character(0)

  # ---- fits ------------------------------------------------------------------------------
  f0 <- fit_one(dat, cs, blk_o, outs_o, "none", eps, wenv)
  seeds[nm] <- case_seed(nm)
  set.seed(seeds[[nm]])
  f1 <- fit_one(dat, cs, blk_o, outs_o, "geomin", eps, wenv)
  stopifnot(lavInspect(f0, "converged"), lavInspect(f1, "converged"))
  if (length(wenv$w)) wrn_log <- c(wrn_log, paste0("case ", nm, " (main fits): ", wenv$w))
  stopifnot(!any(grepl("GP rotation|half-stepping|converge", wenv$w)))
  if (length(wenv$w))
    stop("check 5: lavaan warned for case ", nm, ": ", paste(wenv$w, collapse = " | "))
  op <- lavInspect(f1, "options"); ra <- op$rotation.args
  # a comparison with an absent name has length zero and passes stopifnot(), so the names come first (D15b)
  stopifnot(all(c("geomin_epsilon", "rstarts", "row_weights", "std_ov", "gpa_tol", "gpa_algorithm",
                  "max_iter", "order_lv_by", "orthogonal") %in% names(ra)))
  stopifnot(ra$geomin_epsilon == eps, ra$rstarts == RSTARTS, ra$row_weights == "none",
            isFALSE(ra$std_ov), ra$gpa_tol == GPA_TOL, ra$gpa_algorithm == GPA_ALG,
            ra$max_iter == MAX_ITER, ra$order_lv_by == "index", isFALSE(ra$orthogonal),
            identical(op$rotation.se, "bordered"), isTRUE(op$std.lv),
            identical(op$information.bread, BREAD), identical(op$rotation, "geomin"),
            identical(tolower(op$optim.method), "gn"), length(op$gn.args) >= length(GN_ARGS),
            identical(lapply(op$gn.args[names(GN_ARGS)], as.numeric), lapply(GN_ARGS, as.numeric)))
  gr <- max(abs(lavTech(f1, "gradient")))
  chk(gr <= TOL_GRAD, sprintf("case %s: max|gradient| %.3e above %.0e at the Gauss-Newton solution", nm, gr, TOL_GRAD))
  opt_log <- c(opt_log, sprintf("%s: %d Gauss-Newton iterations, max|gradient| %.2e (tol %.0e)", nm,
                                as.integer(f1@optim$iterations), gr, TOL_GRAD))
  eps_log <- c(eps_log, sprintf("%s: epsilon %g in every block (m_k = %s)", nm, eps,
                                paste(vapply(fn_k, length, 1L), collapse = ",")))

  # ---- check 5 / check 1 set-up: the declared free parameters, nothing dropped or fixed ------
  ft <- free_table(f1, cs); pt <- parTable(f1)
  dtab <- decl_table(cs)
  n_thr <- sum(vapply(yn, function(v) nlevels(dat[[v]]) - 1L, integer(1)))
  n_exp <- n_thr + nrow(dtab$d)
  stopifnot(nrow(ft) == n_exp, sum(pt$free > 0) == n_exp)
  stopifnot(all(dtab$d$label %in% ft$label), nrow(ft) - n_thr == nrow(dtab$d))
  # free factor-factor covariances in lavaan's table = exactly the declared ones (cross-block,
  # block-outside, each block's interior), none else
  ff_fit <- ft$label[ft$op == "~~" & ft$lhs %in% allf & ft$rhs %in% allf & ft$lhs != ft$rhs]
  stopifnot(setequal(ff_fit, dtab$ff_lab), length(ff_fit) == length(dtab$ff_lab))
  # degrees of freedom re-derived from the declaration: nw - n_free + sum_k m_k (m_k - 1)
  nw_exp <- n_thr + np * (np - 1) / 2
  mk_v <- vapply(fn_k, length, 1L)
  df_exp <- nw_exp - n_exp + sum(mk_v * (mk_v - 1))
  stopifnot(unname(fitMeasures(f1, "df")) == df_exp)
  npar_lav <- unname(fitMeasures(f1, "npar"))      # free parameters less the rotational restrictions m_k (m_k - 1) of each block
  stopifnot(npar_lav == n_exp - sum(mk_v * (mk_v - 1)))
  # the unit-variance normalization: every latent Psi diagonal (block and outside factors) is 1
  e1 <- lavInspect(f1, "est"); e0 <- lavInspect(f0, "est")
  stopifnot(setequal(colnames(e1$psi), allf), max(abs(diag(e1$psi) - 1)) < 1e-12)

  # fixed entries involving a factor: unit variances and the declared fixed-0 covariances ONLY
  fx <- pt[pt$free == 0 & (pt$lhs %in% allf | pt$rhs %in% allf) & pt$op %in% c("=~", "~", "~~"), ]
  is_norm <- fx$op == "~~" & fx$lhs == fx$rhs & abs(fx$est - 1) < 1e-10
  is_zero <- fx$op == "~~" & fx$lhs != fx$rhs & fx$est == 0
  zero_fit <- unname(mapply(lab_of, fx$op[is_zero], fx$lhs[is_zero], fx$rhs[is_zero], MoreArgs = list(pos = pos)))
  stopifnot(setequal(zero_fit, dtab$zero_lab), length(zero_fit) == length(dtab$zero_lab))
  if (any(!is_norm & !is_zero)) print(fx[!is_norm & !is_zero, c("lhs", "op", "rhs", "free", "user", "est")])

  # ---- check 1: closure on the FITTED table --------------------------------------------------
  fr <- ft[ft$op %in% c("=~", "~", "~~"), ]
  ffi <- fr$op == "~~" & fr$lhs %in% allf & fr$rhs %in% allf
  fit_pat <- list(
    blocks = cs$blocks, outside = cs$outs,
    loads = sprintf("%s<-%s", fr$rhs[fr$op == "=~"], fr$lhs[fr$op == "=~"]),
    paths = sprintf("%s<-%s", fr$lhs[fr$op == "~"], fr$rhs[fr$op == "~"]),
    covs  = sprintf("%s~~%s", fr$lhs[ffi], fr$rhs[ffi]),
    zero_covs = sprintf("%s~~%s", fx$lhs[is_zero], fx$rhs[is_zero]),
    rescovs = sprintf("%s~~%s", fr$lhs[fr$op == "~~" & grepl("^y", fr$lhs) & grepl("^y", fr$rhs)],
                      fr$rhs[fr$op == "~~" & grepl("^y", fr$lhs) & grepl("^y", fr$rhs)]),
    fixed_nonzero = if (any(!is_norm & !is_zero)) "fixed nonzero" else character(0),
    equalities = if (any(pt$op == "==") || anyDuplicated(pt$label[nzchar(pt$label) & pt$free > 0]) > 0)
                   "equality" else character(0))
  stopifnot(isTRUE(closed_class_mb(fit_pat)))
  stopifnot(setequal(fit_pat$paths, cs$pat$paths))
  stopifnot(setequal(fit_pat$loads, cs$pat$loads))

  # ---- extract ---------------------------------------------------------------------------------
  Lb_k  <- lapply(seq_len(K), function(k) e1$lambda[bn_k[[k]], fn_k[[k]], drop = FALSE])
  Phi_k <- lapply(seq_len(K), function(k) e1$psi[fn_k[[k]], fn_k[[k]], drop = FALSE])
  th <- diag(e1$theta)
  stopifnot(!anyNA(unlist(Lb_k)))
  V <- vcov(f1); stopifnot(nrow(V) == nrow(ft), !anyNA(V),
                           max(abs(sqrt(diag(V)) - ft$se)) < 1e-12)
  dimnames(V) <- list(ft$label, ft$label)
  ll <- which(lower.tri(V, diag = TRUE), arr.ind = TRUE)
  impl <- function(e) { lv <- colnames(e$lambda); q <- length(lv)
    B <- if (is.null(e$beta)) matrix(0, q, q) else e$beta[lv, lv, drop = FALSE]
    IB <- solve(diag(q) - B)
    e$lambda %*% IB %*% e$psi[lv, lv, drop = FALSE] %*% t(IB) %*% t(e$lambda) + e$theta[yn, yn] }
  d_imp <- max(abs(impl(e1) - impl(e0)))

  # ---- check 4: constraint residual -----------------------------------------------------------------
  mod <- f1@Model
  xr0 <- lavaan:::lav_model_get_parameters(mod)
  rr  <- lavaan:::lav_model_efa_rotate_border_x(xr0, lavmodel = mod,
           lavoptions = f1@Options, lavpartable = f1@ParTable)

  # ---- check 3: I1 per block, raw block rows -------------------------------------------------------------
  Q_k <- numeric(K); s_i1 <- numeric(K); s_std <- numeric(K); Qstd_k <- numeric(K)
  sc_min <- numeric(K); sc_max <- numeric(K)
  for (k in seq_len(K)) {
    Q_k[k]   <- geomin_Q(Lb_k[[k]], eps)
    s_i1[k]  <- gpa_oblq_norm(Lb_k[[k]], Phi_k[[k]], eps)
    sj       <- sqrt(diag(Lb_k[[k]] %*% Phi_k[[k]] %*% t(Lb_k[[k]])) + th[bn_k[[k]]])   # block part + residual (diagnostic)
    Lstd     <- Lb_k[[k]] / sj
    s_std[k] <- gpa_oblq_norm(Lstd, Phi_k[[k]], eps); Qstd_k[k] <- geomin_Q(Lstd, eps)
    sc_min[k] <- min(sj); sc_max[k] <- max(sj)
    chk(s_i1[k] <= TOL_I1, sprintf("case %s check 3: I1 stationarity b%d %.3e > %.0e", nm, k, s_i1[k], TOL_I1))
  }

  # ---- check 2: permuted item order ----------------------------------------------------------------------
  blk_p  <- lapply(blk_o, rev)
  outs_p <- lapply(outs_o, rev)
  ord_p  <- unique(c(unlist(blk_p), unlist(outs_p, use.names = FALSE)))   # first group in declaration order listing an item
  stopifnot(length(ord_p) == np, setequal(ord_p, seq_len(np)), !anyDuplicated(ord_p),
            all(unlist(blk_p) %in% ord_p))
  vp <- sprintf("y%d", ord_p)
  bnp_k <- lapply(blk_p, function(v) sprintf("y%d", v))          # each block's own item order in the permuted fit

  sa1  <- lavInspect(f1, "sampstat")
  S0   <- matrix(as.numeric(sa1$cov), np, np, dimnames = dimnames(sa1$cov))
  th0  <- as.numeric(sa1$th); names(th0) <- names(sa1$th)
  mn0  <- setNames(rep(0, np), yn)
  wo0  <- lavInspect(f1, "wls.obs"); wl0 <- names(wo0)
  nw   <- length(wl0)
  Gam0 <- matrix(as.numeric(lavInspect(f1, "gamma")), nw, nw)
  Wv0  <- matrix(as.numeric(lavInspect(f1, "wls.v")), nw, nw)
  stopifnot(nw == nw_exp, nw == length(th0) + np * (np - 1) / 2, identical(wl0[seq_along(th0)], names(th0)),
            max(abs(as.numeric(wo0)[seq_along(th0)] - th0)) < 1e-14)

  stats_for_order <- function(vo) {
    thn <- unlist(lapply(vo, function(v) names(th0)[startsWith(names(th0), paste0(v, "|"))]))
    cn  <- character(0)
    for (j in seq_len(np - 1)) for (i in (j + 1):np) cn <- c(cn, paste0(vo[j], "~~", vo[i]))
    lab <- c(thn, cn)
    ol  <- vapply(lab, function(z) {
             if (z %in% wl0) return(z)
             q <- strsplit(z, "~~", fixed = TRUE)[[1]]; paste0(q[2], "~~", q[1]) }, "")
    ix  <- match(ol, wl0)
    stopifnot(!anyNA(ix), !anyDuplicated(ix), length(ix) == nw)
    th  <- th0[thn]
    attr(th, "th.idx") <- rep(seq_along(vo), times = vapply(vo, function(v)
      sum(startsWith(names(th0), paste0(v, "|"))), integer(1)))
    list(S = S0[vo, vo], mean = mn0[vo], th = th, nacov = Gam0[ix, ix], wls.v = Wv0[ix, ix], ix = ix,
         labels = lab, wls_obs = c(th0[thn], vapply(cn, function(z) {
           q <- strsplit(z, "~~", fixed = TRUE)[[1]]; S0[q[1], q[2]] }, numeric(1))))
  }
  stat_diff <- function(fit, st) {
    wf <- as.numeric(lavInspect(fit, "wls.obs"))
    gf <- matrix(as.numeric(lavInspect(fit, "gamma")), nw, nw)
    vf <- matrix(as.numeric(lavInspect(fit, "wls.v")), nw, nw)
    wb <- numeric(nw); wb[st$ix] <- wf
    gb <- matrix(0, nw, nw); gb[st$ix, st$ix] <- gf
    vb <- matrix(0, nw, nw); vb[st$ix, st$ix] <- vf
    max(abs(wb - as.numeric(wo0)), abs(gb - Gam0), abs(vb - Wv0))
  }
  fit_from_stats <- function(st, vo, blk_order, outs_order, wenv) {
    args <- list(model = model_syntax(cs, blk_order, outs_order),
                 sample.cov = st$S, sample.mean = st$mean, sample.th = st$th,
                 sample.nobs = as.integer(N), nacov = st$nacov, wls.v = st$wls.v,
                 ordered = vo, estimator = "WLSMV", parameterization = "delta",
                 test = "scaled.shifted", std.lv = TRUE, information.bread = BREAD,
                 rotation = "geomin", start = "simple",
                 rotation.args = list(geomin_epsilon = eps, rstarts = RSTARTS,
                                      row_weights = "none", std_ov = STD_OV,
                                      gpa_tol = GPA_TOL, gpa_algorithm = GPA_ALG,
                                      max_iter = MAX_ITER, order_lv_by = "index",
                                      orthogonal = FALSE))
    args <- c(args, OPTIM_EXTRA)
    fit <- withCallingHandlers({
      fit <- do.call(lavaan::sem, args)
      stopifnot(lavInspect(fit, "converged"),
                identical(names(lavInspect(fit, "wls.obs")), st$labels),
                stat_diff(fit, st) == 0)
      fit
    }, warning = function(w) { wenv$w <- c(wenv$w, trimws(conditionMessage(w))); invokeRestart("muffleWarning") })
    fit
  }
  nwarn_extra <- 0L
  with_wrn <- function(expr, what) {
    w <- character(0)
    r <- withCallingHandlers(expr, warning = function(z) {
      w <<- c(w, trimws(conditionMessage(z))); invokeRestart("muffleWarning") })
    if (length(w)) {
      wrn_log <<- c(wrn_log, paste0("case ", nm, " (", what, "): ", w))
      nwarn_extra <<- nwarn_extra + length(w)
    }
    r
  }
  warn_gate <- function(wenv, what) {
    if (length(wenv$w)) wrn_log <<- c(wrn_log, paste0("case ", nm, " (", what, "): ", wenv$w))
    stopifnot(!any(grepl("GP rotation|half-stepping|converge", wenv$w)))
    if (length(wenv$w) && what == "permuted raw-data refit")
      stop("check 5: lavaan warned in the ", what, " of case ", nm, ": ", paste(wenv$w, collapse = " | "))
  }

  # ---- canonical form and rule-based alignment, PER BLOCK -----------------------------------------------
  blk_lambda <- function(fit, rows, f) lavInspect(fit, "est")$lambda[rows, f, drop = FALSE]
  blk_phi    <- function(fit, f) lavInspect(fit, "est")$psi[f, f, drop = FALSE]
  agreement_search <- function(Lr, Lp) {
    mm <- ncol(Lr)
    pm <- perms(mm); sg <- expand.grid(rep(list(c(1, -1)), mm))
    cand <- list(); d <- numeric(0)
    for (ip in seq_len(nrow(pm))) for (is in seq_len(nrow(sg))) {
      prm <- pm[ip, ]; s <- unname(unlist(sg[is, ]))
      d <- c(d, max(abs(Lr - sweep(Lp[, prm, drop = FALSE], 2, s, "*"))))
      cand[[length(d)]] <- list(prm = as.integer(prm), s = s)
    }
    o <- order(d)
    list(best = cand[[o[1]]], d_best = d[o[1]], d_second = d[o[2]])
  }
  # alignment of `fp` to `ref`, one signed permutation per block (the group is block-diagonal):
  # Lambda_ref_k[, j] ~ s_k[j] * Lambda_fp_k[, prm_k[j]]; both fits' rows taken by label in the
  # ORIGINAL item order of the block
  rule_align <- function(ref, fp) {
    lapply(seq_len(K), function(k) {
      f <- fn_k[[k]]; mk <- length(f)
      Lr <- blk_lambda(ref, bn_k[[k]], f); Lp <- blk_lambda(fp, bn_k[[k]], f)
      cr <- dwlsmv_canon(Lr, blk_phi(ref, f)); cp <- dwlsmv_canon(Lp, blk_phi(fp, f))
      prm <- integer(mk); s <- numeric(mk)
      prm[cr$perm] <- cp$perm; s[cr$perm] <- cr$signs * cp$signs
      stopifnot(identical(sort(prm), seq_len(mk)), all(s %in% c(-1, 1)))   # a signed permutation
      ag <- agreement_search(Lr, Lp)
      stopifnot(identical(ag$best$prm, as.integer(prm)), identical(ag$best$s, unname(s)))  # cross-check
      list(prm = prm, s = s, d_rule = max(abs(Lr - sweep(Lp[, prm, drop = FALSE], 2, s, "*"))),
           d_best = ag$d_best, d_second = ag$d_second)
    })
  }
  canon_identity <- function(fit, rows_k, what) {
    lapply(seq_len(K), function(k) {
      cn <- dwlsmv_canon(blk_lambda(fit, rows_k[[k]], fn_k[[k]]), blk_phi(fit, fn_k[[k]]))
      if (!identical(as.integer(cn$perm), seq_len(length(fn_k[[k]]))) || any(cn$signs != 1))
        stop("canonical form: ", what, " of case ", nm, " block b", k, " is not canonical in its own item order (perm ",
             paste(cn$perm, collapse = ""), ", signs ", paste(cn$signs, collapse = " "), ")")
      cn
    })
  }
  # factor name -> (block, local index)
  f_blk <- setNames(rep(seq_len(K), vapply(fn_k, length, 1L)), bf)
  f_loc <- setNames(unlist(lapply(fn_k, seq_along)), bf)
  map_params <- function(ref, fp, al) {
    ftr <- free_table(ref, cs); fpt <- free_table(fp, cs)
    stopifnot(setequal(fpt$label, ftr$label))
    map_name <- function(v) if (v %in% bf) fn_k[[f_blk[[v]]]][al[[f_blk[[v]]]]$prm[f_loc[[v]]]] else v
    sign_of <- function(nms) { z <- 1; for (v in nms) if (v %in% bf) z <- z * al[[f_blk[[v]]]]$s[f_loc[[v]]]; z }
    involved <- ftr$lhs %in% bf | ftr$rhs %in% bf
    idx_p <- integer(nrow(ftr)); sgn <- numeric(nrow(ftr))
    for (i in seq_len(nrow(ftr))) {
      pl <- lab_of(ftr$op[i], map_name(ftr$lhs[i]), map_name(ftr$rhs[i]), pos)
      idx_p[i] <- match(pl, fpt$label)
      sgn[i] <- if (ftr$op[i] == "|") 1 else sign_of(c(ftr$lhs[i], ftr$rhs[i]))
      if (!involved[i]) stopifnot(pl == ftr$label[i], sgn[i] == 1)         # identity outside the blocks
    }
    stopifnot(!anyNA(idx_p), !anyDuplicated(idx_p))
    # the set that must be transformed, from the DECLARATION: every declared parameter naming a block factor
    dd <- dtab$d
    exp_inv <- dd$label[dd$lhs %in% bf | dd$rhs %in% bf]
    stopifnot(setequal(ftr$label[involved], exp_inv), sum(involved) == length(exp_inv))
    list(ftr = ftr, fpt = fpt, idx = idx_p, sgn = sgn, n_involved = sum(involved), n_identity = sum(!involved))
  }
  ck <- list()                              # check rows of this case, in order
  put <- function(label, value) { stopifnot(length(value) == 1, is.finite(value), !label %in% names(ck)); ck[[label]] <<- as.numeric(value) }

  # f1 is canonical in its own item order, key 1 decides every adjacent pair of every block
  cn1 <- canon_identity(f1, bn_k, "the raw-data fit f1")
  for (k in seq_len(K)) {
    stopifnot(!any(cn1[[k]]$decided != 1))
    for (j in seq_along(fn_k[[k]])) put(sprintf("canon_key1_b%d_%s", k, fn_k[[k]][j]), cn1[[k]]$key1[j])
    put(sprintf("canon_key1_mingap_b%d", k), min(diff(cn1[[k]]$key1)))
    put(sprintf("canon_decided_maxkey_f1_b%d", k), max(cn1[[k]]$decided))
    put(sprintf("canon_signmargin_minsum_b%d", k), min(cn1[[k]]$sums))
    put(sprintf("canon_membership_margin_b%d", k),
        min(abs(sweep(abs(Lb_k[[k]]), 2, apply(abs(Lb_k[[k]]), 2, max), "/") - 0.8)))
    put(sprintf("canon_identity_f1_b%d", k), 1)
  }

  # P2 (sanity)
  wenv_s <- new.env(); wenv_s$w <- character(0)
  st_o <- stats_for_order(yn)
  set.seed(seeds[[nm]])
  fS <- fit_from_stats(st_o, yn, blk_o, outs_o, wenv_s)
  warn_gate(wenv_s, "P2 fit from statistics")
  p2_stat <- stat_diff(fS, st_o)
  fSt <- with_wrn(free_table(fS, cs), "P2 fit, parameter table")
  # lavaan orders the free table by first appearance of a variable in the syntax (raw fit) or by the
  # sample.cov order (statistics route); mbg lists outside G's items after block b2, so the ORDER can differ.
  # Parameters are mapped by LABEL everywhere, so the assertion is on the label set.
  stopifnot(setequal(fSt$label, ft$label), nrow(fSt) == nrow(ft))
  f1min <- unname(fitMeasures(f1, "fmin"))
  p2_fmin <- abs(unname(with_wrn(fitMeasures(fS, "fmin"), "P2 fit, fit measures")) - f1min) / abs(f1min)
  al2 <- rule_align(f1, fS); map2 <- map_params(f1, fS, al2)
  p2_est  <- max(abs(map2$ftr$est - map2$sgn * map2$fpt$est[map2$idx]))
  invisible(canon_identity(fS, bn_k, "the original-order statistics-route fit fS"))
  for (k in seq_len(K)) {
    put(sprintf("canon_identity_fS_b%d", k), 1)
    put(sprintf("p2_align_best_b%d", k), al2[[k]]$d_best); put(sprintf("p2_align_second_b%d", k), al2[[k]]$d_second)
    put(sprintf("p2_align_rule_b%d", k), al2[[k]]$d_rule)
  }
  p2_df   <- abs(fS@test$scaled.shifted$df - f1@test$scaled.shifted$df)
  cat(sprintf("case %-3s P2 sanity (original order, statistics route vs raw data): stats maxdiff %g  fmin rel %.2e (<= %.0e)  est abs %.2e (<= %.0e)  df diff %g\n",
              nm, p2_stat, p2_fmin, SAN_FMIN, p2_est, SAN_EST, p2_df))
  chk(p2_fmin <= SAN_FMIN, sprintf("case %s P2: fmin rel %.3e > %.0e", nm, p2_fmin, SAN_FMIN))
  chk(p2_est  <= SAN_EST,  sprintf("case %s P2: estimate abs %.3e > %.0e", nm, p2_est, SAN_EST))
  chk(p2_df == 0,          sprintf("case %s P2: df differs by %g", nm, p2_df))

  chi_rows <- c("chisq.scaled", "baseline.chisq", "baseline.chisq.scaled")
  compare_perm <- function(fp, ref) {
    al  <- rule_align(ref, fp)
    mpp <- map_params(ref, fp, al)
    ftr <- mpp$ftr; fpt <- mpp$fpt; idx_p <- mpp$idx; sgn <- mpp$sgn
    Vr  <- vcov(ref); dimnames(Vr) <- list(ftr$label, ftr$label)
    Vp  <- vcov(fp); dimnames(Vp) <- list(fpt$label, fpt$label)
    Vm  <- Vp[idx_p, idx_p] * outer(sgn, sgn)
    sdv <- sqrt(diag(Vr))
    fr  <- unname(fitMeasures(ref, "fmin")); ssr <- ref@test$scaled.shifted; ssp <- fp@test$scaled.shifted
    fmr <- fitMeasures(ref, FM); fmp <- fitMeasures(fp, FM)
    ci  <- FM %in% chi_rows
    list(al = al, align = max(vapply(al, function(a) a$d_rule, 0)),
         est = max(abs(ftr$est - sgn * fpt$est[idx_p])),
         se  = max(abs(ftr$se - fpt$se[idx_p]) / ftr$se),
         V   = max(abs(Vr - Vm)), Vc = max(abs((Vr - Vm) / outer(sdv, sdv))),
         fmin = abs(fr - unname(fitMeasures(fp, "fmin"))) / abs(fr),
         T3  = abs(ssr$stat - ssp$stat) / abs(ssr$stat),
         df  = abs(ssr$df - ssp$df),
         chi = max(abs(fmp[ci] - fmr[ci]) / abs(fmr[ci])),
         sf  = max(abs(fmp[!ci] - fmr[!ci])),
         chiv = abs(fmp[ci] - fmr[ci]) / abs(fmr[ci]), sfv = abs(fmp[!ci] - fmr[!ci]),
         n_involved = mpp$n_involved, n_identity = mpp$n_identity)
  }
  ss1 <- f1@test$scaled.shifted
  fm1 <- fitMeasures(f1, FM)

  # P3 (DECIDING)
  wenv_a <- new.env(); wenv_a$w <- character(0)
  st_p <- stats_for_order(vp)
  set.seed(seeds[[nm]])
  fPa <- fit_from_stats(st_p, vp, blk_p, outs_p, wenv_a)
  warn_gate(wenv_a, "P3 permuted fit from statistics")
  p3_stat <- stat_diff(fPa, st_p)
  invisible(canon_identity(fPa, bnp_k, "the permuted statistics-route fit fPa"))
  for (k in seq_len(K)) put(sprintf("canon_identity_fPa_b%d", k), 1)
  mp <- with_wrn(compare_perm(fPa, fS), "P3 comparison, post-fit calls")
  cat(sprintf("case %-3s P3 DECIDING (permuted route vs original-order route): stats maxdiff %g  align max|dL| %.2e perm %s sign %s | fmin %.2e T3 %.2e df %g chi-rel %.2e scalefree %.2e est %.2e se %.2e vcov %.2e (corr %.2e)\n",
              nm, p3_stat, mp$align,
              paste(vapply(mp$al, function(a) paste(a$prm, collapse = ""), ""), collapse = "|"),
              paste(vapply(mp$al, function(a) paste(ifelse(a$s > 0, "+", "-"), collapse = ""), ""), collapse = "|"),
              mp$fmin, mp$T3, mp$df, mp$chi, mp$sf, mp$est, mp$se, mp$V, mp$Vc))
  chk(mp$fmin <= TOL_FMIN, sprintf("case %s P3: fmin rel diff %.3e > %.0e", nm, mp$fmin, TOL_FMIN))
  chk(mp$T3   <= TOL_T3,   sprintf("case %s P3: T3 rel diff %.3e > %.0e", nm, mp$T3, TOL_T3))
  chk(mp$df == 0,          sprintf("case %s P3: df differs by %g", nm, mp$df))
  chk(mp$chi  <= TOL_CHI,  sprintf("case %s P3: chi-square-type fit index REL diff %.3e > %.0e (%s)", nm, mp$chi, TOL_CHI,
                                   paste(sprintf("%s %.2e", FM[FM %in% chi_rows], mp$chiv), collapse = ", ")))
  chk(mp$sf   <= TOL_FIT,  sprintf("case %s P3: scale-free fit index abs diff %.3e > %.0e (%s)", nm, mp$sf, TOL_FIT,
                                   paste(sprintf("%s %.2e", FM[!(FM %in% chi_rows)], mp$sfv), collapse = ", ")))
  chk(mp$est  <= TOL_EST,  sprintf("case %s P3: estimate abs diff %.3e > %.0e", nm, mp$est, TOL_EST))
  chk(mp$se   <= TOL_SE,   sprintf("case %s P3: SE rel diff %.3e > %.0e", nm, mp$se, TOL_SE))

  # P3 vs the original RAW-data fit: diagnostic, never asserted
  m3 <- with_wrn(compare_perm(fPa, f1), "P3-vs-raw comparison, post-fit calls")

  # P1 (DIAGNOSTIC): raw-data permuted refit vs the original raw-data fit
  datp <- dat[, vp]
  wenv_p <- new.env(); wenv_p$w <- character(0)
  set.seed(seeds[[nm]])
  fp <- fit_one(datp, cs, blk_p, outs_p, "geomin", eps, wenv_p)
  stopifnot(lavInspect(fp, "converged"))
  warn_gate(wenv_p, "permuted raw-data refit")
  invisible(canon_identity(fp, bnp_k, "the permuted raw-data refit fp"))
  for (k in seq_len(K)) put(sprintf("canon_identity_fp_b%d", k), 1)
  md <- with_wrn(compare_perm(fp, f1), "P1 comparison, post-fit calls")
  sap <- lavInspect(fp, "sampstat")
  d_s1cov <- max(abs(sa1$cov - sap$cov[rownames(sa1$cov), colnames(sa1$cov)]))
  d_s1th  <- max(abs(sa1$th - sap$th[names(sa1$th)]))
  cat(sprintf("case %-3s P3-vs-raw diagnostic: fmin %.2e T3 %.2e chi-rel %.2e scalefree %.2e est %.2e se %.2e\n",
              nm, m3$fmin, m3$T3, m3$chi, m3$sf, m3$est, m3$se))
  cat(sprintf("case %-3s P1 diagnostic (raw-data permuted refit vs raw): fmin %.2e T3 %.2e chi-rel %.2e scalefree %.2e est %.2e se %.2e | stage-1 cov %.2e th %.2e\n",
              nm, md$fmin, md$T3, md$chi, md$sf, md$est, md$se, d_s1cov, d_s1th))
  for (z in list(list("p3", mp), list("p3raw", m3), list("p1", md)))
    for (k in seq_len(K)) {
      put(sprintf("%s_align_best_b%d", z[[1]], k), z[[2]]$al[[k]]$d_rule)       # equals the cross-check's best (asserted by identical picks)
      put(sprintf("%s_align_second_b%d", z[[1]], k), z[[2]]$al[[k]]$d_second)
    }
  put("scope_n_involved", mp$n_involved); put("scope_n_identity", mp$n_identity)

  # ---- records (fixture values come from the ORIGINAL raw-data fit f1 only) ------------------------------
  idx <- unlist(lapply(seq_len(K), function(k) {
    v <- sapply(seq_along(fn_k[[k]]), function(j) mean(which(abs(Lb_k[[k]][, j]) >= 0.8 * max(abs(Lb_k[[k]][, j])))))
    setNames(v, sprintf("index_b%d_%s", k, fn_k[[k]]))
  }))
  minabs <- vapply(seq_len(K), function(k) min(abs(Lb_k[[k]])) / sqrt(eps), 0)
  fm1v <- unname(fm1); fmin1 <- unname(fitMeasures(f1, "fmin"))
  nwarn <- length(wenv$w) + length(wenv_s$w) + length(wenv_a$w) + length(wenv_p$w) + nwarn_extra
  base_ck <- c(closed_class_declared = 1, closed_class_fitted = 1, n_free_expected = n_exp, n_free = nrow(ft),
               df_expected = df_exp, lavaan_npar = npar_lav,
               p2_stats_maxabsdiff = p2_stat, p2_fmin_reldiff = p2_fmin, p2_est_maxabsdiff = p2_est, p2_df_absdiff = p2_df,
               p3_stats_maxabsdiff = p3_stat, p3_align_maxabs_lambda = mp$align, p3_fmin_reldiff = mp$fmin,
               p3_T3_reldiff = mp$T3, p3_df_absdiff = mp$df, p3_chi_maxreldiff = mp$chi,
               p3_scalefree_fit_maxabsdiff = mp$sf, p3_est_maxabsdiff = mp$est, p3_se_maxreldiff = mp$se,
               p3_vcov_maxabsdiff = mp$V, p3_vcov_corrscale_maxabsdiff = mp$Vc,
               p3raw_diag_fmin_reldiff = m3$fmin, p3raw_diag_T3_reldiff = m3$T3, p3raw_diag_df_absdiff = m3$df,
               p3raw_diag_chi_maxreldiff = m3$chi, p3raw_diag_scalefree_fit_maxabsdiff = m3$sf,
               p3raw_diag_est_maxabsdiff = m3$est, p3raw_diag_se_maxreldiff = m3$se,
               p1_diag_fmin_reldiff = md$fmin, p1_diag_T3_reldiff = md$T3, p1_diag_df_absdiff = md$df,
               p1_diag_chi_maxreldiff = md$chi, p1_diag_scalefree_fit_maxabsdiff = md$sf,
               p1_diag_est_maxabsdiff = md$est, p1_diag_se_maxreldiff = md$se,
               p1_stage1_cov_maxabs_diag = d_s1cov, p1_stage1_th_maxabs_diag = d_s1th)
  blk_ck <- unlist(lapply(seq_len(K), function(k) setNames(
    c(s_i1[k], s_std[k], Q_k[k], Qstd_k[k], sc_min[k], sc_max[k]),
    sprintf(c("i1_stationarity_raw_b%d", "i1_stationarity_stdov_diag_b%d", "i1_Q_raw_b%d", "i1_Q_stdov_diag_b%d",
              "stdov_scale_min_b%d", "stdov_scale_max_b%d"), k))))
  tail_ck <- c(constraint_maxabs = max(abs(rr)), implied_cov_rot_vs_unrot_maxabs_diag = d_imp,
               min_resid_var_raw_diag = minrv(f1), min_resid_var_p2route_diag = minrv(fS),
               min_resid_var_p3route_diag = minrv(fPa), n_warnings = nwarn)
  ck_all <- c(base_ck, blk_ck, tail_ck)
  stopifnot(!anyDuplicated(c(names(ck_all), names(ck))), !anyNA(ck_all))
  rows[[nm]] <- rbind(
    data.frame(case = nm, quantity = "test",
               label = c("T", "df", "trM", "trM2", "a", "b", "T3"),
               value = c(f1@test$standard$stat, ss1$df, ss1$trace.UGamma, ss1$trace.UGamma2,
                         1 / ss1$scaling.factor, ss1$shift.parameter, ss1$stat)),
    data.frame(case = nm, quantity = "fit", label = c(FM, "fmin"), value = c(fm1v, fmin1)),
    data.frame(case = nm, quantity = "rot",
               label = c("eps", "Q", paste0("Q_b", seq_len(K)), "N", "gpa_tol", paste0("r", seq_along(rr))),
               value = c(eps, sum(Q_k), Q_k, N, GPA_TOL, rr)),
    data.frame(case = nm, quantity = "est", label = ft$label, value = ft$est),
    data.frame(case = nm, quantity = "se",  label = ft$label, value = ft$se),
    data.frame(case = nm, quantity = "order",
               label = c(names(idx), paste0("minabs_over_sqrteps_b", seq_len(K))),
               value = c(unname(idx), minabs)),
    data.frame(case = nm, quantity = "check", label = c(names(ck_all), names(ck)), value = c(unname(ck_all), unname(unlist(ck)))))
  vrows[[nm]] <- data.frame(case = nm, row = ft$label[ll[, 1]], col = ft$label[ll[, 2]],
                            value = V[ll])
  chk_log <- c(chk_log, sprintf(
    "case %s: I1 stationarity raw max %.3e (tol %.0e), std_ov diagnostic max %.3e; P2 fmin rel %.2e est abs %.2e; P3 fmin %.2e T3 %.2e chi-rel %.2e scalefree %.2e est %.2e se %.2e; P3-vs-raw diag chi-rel %.2e est %.2e; P1 diag chi-rel %.2e est %.2e; constraint max|r| %.2e; lavaan npar %g (n_free %d, df %g)",
    nm, max(s_i1), TOL_I1, max(s_std), p2_fmin, p2_est, mp$fmin, mp$T3, mp$chi, mp$sf, mp$est, mp$se,
    m3$chi, m3$est, md$chi, md$est, max(abs(rr)), npar_lav, nrow(ft), df_exp))
  cat(sprintf(paste0("case %-3s K=%d m=%s eps=%g N=%d  T3 %.4f df %d  Q %.10f  max|r| %.2e  ",
                     "I1 norm raw max %.2e / std_ov diag max %.2e  free %d  warnings %d\n"),
              nm, K, paste(mk_v, collapse = ","), eps, N, ss1$stat, as.integer(ss1$df), sum(Q_k), max(abs(rr)),
              max(s_i1), max(s_std), nrow(ft), nwarn))
}

if (DIAG || length(FAILS)) {
  cat("\nDIAGNOSTIC MODE (DWLSMV_ESEM_DIAG): NOTHING IS EVER WRITTEN IN THIS MODE; failed checks:\n")
  cat(paste0("  ", FAILS), sep = "\n")
  stop("diagnostic mode: nothing written")
}
out  <- do.call(rbind, rows);  rownames(out)  <- NULL
vout <- do.call(rbind, vrows); rownames(vout) <- NULL
stopifnot(!anyNA(out$value), !anyNA(vout$value))
f1p <- file.path(OUT, "lavaan_esem_mb.csv")
f2p <- file.path(OUT, "lavaan_esem_mb_vcov.csv")
write_csv_lf(transform(out,  value = fmt17(value)), f1p)
write_csv_lf(transform(vout, value = fmt17(value)), f2p)

write_manifest(MAN, c(f1p, f2p),
  seeds = as.list(seeds),
  extra = list(packages = c(
    paste("lavaan", as.character(packageVersion("lavaan")), "from separate library",
          if (nzchar(Sys.getenv("DWLSMV_LAVAAN_LIB"))) "DWLSMV_LAVAAN_LIB" else "%LOCALAPPDATA%/R/lib-lavaan-0.7-3",
          "(as gen_esem_lavaan.R)"),
    "estimator WLSMV, parameterization delta, test scaled.shifted, std.lv TRUE",
    "zero.add c(0.5, 0), zero.keep.margins TRUE (as C4)",
    "se robust.sem; information expected; information.bread expected; vcov(fit) singular by construction, not regularised",
    "rotation geomin, oblique, SEVERAL efa('bk') blocks inside sem() (block k = efa('bk')*F.. =~ items; an item of two blocks listed under both labels; mbz cross-block covariances fixed 0)",
    "geomin_epsilon: ONE value per case, never per block (lavaan 0.7.3 passes the single value to every efa set; D9 choice, spec.md): 1e-4 where every block has m = 2, 1e-3 for mbc (m = 2, 2, 3) in all three blocks",
    eps_log,
    paste0("optimizer (owner, 2026-12-21, D12c; docs/notes/esem-release-d/se-misses/): optim.method GN, gn.args max_iter ",
           GN_ARGS$max_iter, ", tol_x ", format(GN_ARGS$tol_x), ", tol_g ", format(GN_ARGS$tol_g),
           ", in every fit of both routes; until 2026-12-21 lavaan's default (nlminb)"),
    opt_log,
    paste0("rotation.args: rstarts ", RSTARTS, " (seeded per case: ", SEED, " + sum(utf8ToInt(case))), row_weights none, ",
           "std_ov FALSE (comparator setting and, by decision I1, the convention: each block's own raw rows), ",
           "gpa_tol ", format(GPA_TOL), ", gpa_algorithm ", GPA_ALG, ", max_iter ", MAX_ITER,
           ", order_lv_by index, orthogonal FALSE; rotation.se bordered"),
    "inputs: fixtures/data/esem_mb_{mbf,mbz,mbi,mbr,mbp,mbc,mbo,mbg}.csv (gen_esem_mb_data.R); md5 of each asserted against MANIFEST_esem_mb_data.json, and the declared pattern against that manifest's description lines",
    paste("helper md5 fixtures/generate/esem_mb_common.R", unname(tools::md5sum(file.path(GEN_DIR, "esem_mb_common.R")))),
    paste("helper md5 fixtures/generate/esem_common.R", unname(tools::md5sum(file.path(GEN_DIR, "esem_common.R")))),
    "check 2 (as C4, owner decision 2026-12-04 after measuring), per block alignment: permutation reverses the items within each block and within each outside factor, block order and factor names fixed, a shared item once at its first group; P1 diagnostic (p1_diag_*); P2 sanity; P3 DECIDING (fmin and T3 rel 1e-7, df exact, est abs 1e-5, SE rel 1e-4, scale-free fit indices abs 1e-7, chi-square-type rows rel 1e-7), same Stage-1-statistics route, start = simple. Passing P2 does not establish P3.",
    "alignment: dwlsmv_canon() per block on the block's raw rows (shared items included), block-diagonal signed permutation acting with the product of the signs of the block factors in a label; exhaustive search per block as cross-check only",
    sprintf("tolerances fixed before any run (C4, none new): fmin rel %.0e, T3 rel %.0e, fit indices abs %.0e, estimates abs %.0e, SE rel %.0e, I1 stationarity %.0e",
            TOL_FMIN, TOL_T3, TOL_FIT, TOL_EST, TOL_SE, TOL_I1),
    "measured check values (also in lavaan_esem_mb.csv, quantity check):", chk_log,
    if (length(wrn_log)) c("lavaan warnings, verbatim:", wrn_log) else "lavaan warnings: none in any fit",
    R.version.string)))

cat("lavaan_esem_mb.csv, lavaan_esem_mb_vcov.csv and", MAN, "written.\n")
