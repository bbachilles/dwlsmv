# ---------------------------------------------------------------------------
# Drafted by a read-only agent (Release D, session D8, 2026-12-17).
# Reviewed and executed by the main session from the repository root
# 2026-12-17 (R 4.6.0): every stop-the-line check held; the data are
# byte-identical to the agent's scratch run; verify.R clean. Main-session
# changes: no output redirect; exog-endog-cov judges free covariances only.
#
# dwlsmv fixture generation -- tier 1: data for multi-block ordinal ESEM
# (Release D, session D8; spec Module 12, ESEM "Release D", accepted class
# (1)-(6) and "Closed is not admitted"; derivations {#sec-esem-mb},
# {#sec-esem-mb-pred}).
#
# Several geomin-rotated blocks, exogenous or predicted, each block of m_k
# factors. Eight cases; ALL constants (loadings, paths, covariances, rescovs,
# thresholds, seed, N) were CHOSEN BY THE MAIN SESSION BEFORE ANY DATA WERE
# GENERATED and are copied here, not tuned. p items, 4 categories everywhere.
#
#   block membership   b1 = F1,F2 on y1-y6 (y3 also .3 on F2)
#                      b2 = F3,F4 on y7-y12 (y9 also .3 on F4)
#                      b3 = F5,F6,F7 on y13-y21 (y15 .3 on F6, y18 .3 on F7)
#   mbf  b1, b2 exogenous; cross-block Psi F1F3 .30, F1F4 .20, F2F3 .15,
#        F2F4 .25, all four declared free.                              p = 12
#   mbz  b1, b2 exogenous; cross-block Psi all 0, DECLARED fixed at 0 (the
#        whole 2x2 set).                                                p = 12
#   mbi  mbf plus item y4 (a b1 item, .7 on F2) ALSO in b2, .3 on F3; y4 is
#        declared on F1, F2, F3, F4 (item of two blocks, I1).           p = 12
#   mbr  mbf plus the cross-block rescov theta(y2,y8) = .20.            p = 12
#   mbp  b1 exogenous, b2 predicted by b1: B F3<-F1 .4, F3<-F2 .2, F4<-F1 .1,
#        F4<-F2 .3 (all four declared); b2 disturbance covariance F3F4 .3.
#                                                                        p = 12
#   mbc  chain b1 -> b2 -> b3 (m = 2, 2, 3). b2<-b1 as mbp; b3<-b2: F5<-F3 .30,
#        F5<-F4 .20, F6<-F3 .15, F6<-F4 .35, F7<-F3 .20, F7<-F4 .10. No path
#        b3<-b1. Disturbance covariances .3 within b2 and within b3.    p = 21
#   mbo  g -> b1 -> b2: G an exogenous outside CFA factor on y13-y15 (loadings
#        .6, var 1); b1 predicted by G (F1<-G .5, F2<-G .3); b2 predicted by b1
#        as mbp; disturbance covariance .3 within b1 and within b2.     p = 15
#   mbg  b1 -> G -> b2: G an outside CFA factor on y7-y9 (loadings .6),
#        endogenous: G<-F1 .4, G<-F2 .3, psi_GG = 1 its disturbance variance;
#        b2 = F3,F4 on y10-y15 (F3 y10-y12, F4 y13-y15, y12 also .3 on F4),
#        F3<-G .5, F4<-G .3; b2 disturbance covariance .3.              p = 15
#
# Parameterization (Delta, as C4's gen_esem_data.R). Within-block factor
# correlation .3: for an exogenous block it is Psi (unit variances); for a
# PREDICTED block it is the DISTURBANCE covariance (disturbance variances 1,
# psi_ff = 1) and its Phi is derived, Phi = (I-B)^-1 Psi (I-B)^-T, never set.
# An outside factor's psi = 1 (the disturbance variance if endogenous). Items:
# y* = Lambda eta + e, e ~ N(0, Theta), Theta diagonal = 1 - communality (so
# var y* = 1), off-diagonal = the declared rescovs; y* cut at the population
# thresholds of PI4 = (.15,.35,.30,.20). eta ~ N(0, Phi). Case seed =
# SEED + sum(utf8ToInt(case name)), set inside make_case_mb (never by position).
#
# STOP-THE-LINE checks, all before anything is written (stopifnot / stop):
#   1. the eight case names have distinct seed offsets (case_sums_distinct);
#   2. esem_selftest_closed_class_mb() (esem_mb_common.R): the closed base
#      pattern and twelve further admitted patterns are accepted, and twenty-one
#      patterns, one per rule, are each refused BY THE NAMED RULE;
#   3. per case, closed_class_mb(pat) on the DECLARED pattern, first, before
#      any matrix is solved;
#   4. the declared pattern tied to the population both ways: every nonzero
#      loading declared; no outside item loads on a block factor; paths:
#      nonzero B = declared paths (setequal); covariances: nonzero off-diagonal
#      Psi outside exogenous blocks' interiors = declared free covariances
#      (setequal); every declared fixed covariance is 0; rescovs = nonzero
#      off-diagonal Theta (setequal). Declared loadings may be population 0;
#   5. a block is exogenous iff its B rows are zero, and equals the role the
#      declared paths give it (block_roles_mb); each block's Psi_kk equals
#      .3 + .7 I to 1e-15 (so diag Psi_kk = 1: unit variance, or disturbance
#      variance 1 for a predicted block); outside diag Psi == 1;
#   6. B nilpotent (acyclic) before solve(I - B);
#   7. Phi, Psi, Theta, Sigma positive definite; every communality < 1;
#      max |diag Sigma - 1| < 1e-14; every category observed in every item.
#   Tolerances chosen in drafting, before any run: 1e-14 (fixed by the main
#   session) and 1e-15 as C4's.
#   Reported, never asserted: per block |P_k| (block items not shared, not in
#   two blocks, in no rescov) against 2m_k+1; max communality; smallest category
#   count; derived diag Phi of each predicted block.
#
#   fixtures/data/esem_mb_mbf.csv ... esem_mb_mbg.csv  raw ordinal data, integer-valued
#   fixtures/MANIFEST_esem_mb_data.json                seeds and population values
#
# Run from the repository root:  Rscript fixtures/generate/gen_esem_mb_data.R
# ---------------------------------------------------------------------------
#
# SPDX-License-Identifier: GPL-3.0-or-later
# SPDX-FileCopyrightText: 2026 Erik Ruzek

GEN_DIR  <- file.path("fixtures", "generate")
source(file.path(GEN_DIR, "00_common.R"))
source(file.path(GEN_DIR, "esem_common.R"))      # case_sums_distinct
source(file.path(GEN_DIR, "esem_mb_common.R"))

SEED <- 20261217
N    <- 5000
DATA_DIR <- file.path("fixtures", "data")
MAN  <- file.path("fixtures", "MANIFEST_esem_mb_data.json")

PI4 <- c(0.15, 0.35, 0.30, 0.20)
thr_of <- function(pmf) qnorm(cumsum(pmf)[-length(pmf)])
case_seed <- function(nm) SEED + sum(utf8ToInt(nm))
CASE_NAMES <- c("mbf", "mbz", "mbi", "mbr", "mbp", "mbc", "mbo", "mbg")
case_sums_distinct(CASE_NAMES)
esem_selftest_closed_class_mb()

# --- population builders -------------------------------------------------------
prim <- c(0.7, 0.7, 0.6)
ent  <- function(item, f, v) list(item = item, f = f, v = v)
prim_entries <- function(first_item, factors)     # factor j on items first_item + 3(j-1) + 1:3
  unlist(lapply(seq_along(factors), function(j)
    lapply(1:3, function(r) ent(first_item + 3 * (j - 1) + r, factors[j], prim[r]))), recursive = FALSE)
out_entries <- function(items, f, v = 0.6) lapply(items, function(i) ent(i, f, v))
pth <- function(to, from, v) list(to = to, from = from, v = v)
cvr <- function(a, b, v) list(a = a, b = b, v = v)

B1  <- list(factors = c("F1", "F2"), items = 1:6)
B2  <- list(factors = c("F3", "F4"), items = 7:12)
B3  <- list(factors = c("F5", "F6", "F7"), items = 13:21)
lam_b1 <- c(prim_entries(0, B1$factors), list(ent(3, "F2", 0.3)))
lam_b2 <- c(prim_entries(6, B2$factors), list(ent(9, "F4", 0.3)))
lam_b3 <- c(prim_entries(12, B3$factors), list(ent(15, "F6", 0.3), ent(18, "F7", 0.3)))
cross4 <- list(cvr("F1", "F3", 0.30), cvr("F1", "F4", 0.20), cvr("F2", "F3", 0.15), cvr("F2", "F4", 0.25))
X4 <- c("F1~~F3", "F1~~F4", "F2~~F3", "F2~~F4")
paths_b2b1 <- list(pth("F3", "F1", 0.4), pth("F3", "F2", 0.2), pth("F4", "F1", 0.1), pth("F4", "F2", 0.3))
P4 <- c("F3<-F1", "F3<-F2", "F4<-F1", "F4<-F2")
paths_b3b2 <- list(pth("F5", "F3", 0.30), pth("F5", "F4", 0.20), pth("F6", "F3", 0.15),
                   pth("F6", "F4", 0.35), pth("F7", "F3", 0.20), pth("F7", "F4", 0.10))
P6 <- c("F5<-F3", "F5<-F4", "F6<-F3", "F6<-F4", "F7<-F3", "F7<-F4")

# declared pattern: written by hand from the case table, NOT derived from the population
mk_pat <- function(blocks, outside = character(0), out_loads = character(0), paths = character(0),
                   covs = character(0), zero_covs = character(0), rescovs = character(0)) {
  list(blocks = blocks, outside = outside, loads = c(decl_loads_mb(blocks), out_loads),
       paths = paths, covs = covs, zero_covs = zero_covs, rescovs = rescovs,
       fixed_nonzero = character(0), equalities = character(0))
}

pair_key <- function(a, b, fnames) {
  ia <- match(a, fnames); ib <- match(b, fnames)
  if (ia <= ib) paste0(a, "~~", b) else paste0(b, "~~", a)
}

make_case_mb <- function(nm, p, pat, lam, Bent, cross, rescov, npi) {
  blocks <- pat$blocks; K <- length(blocks)
  fnames <- c(unlist(lapply(blocks, function(b) b$factors)), pat$outside)
  q <- length(fnames); nbf <- length(unlist(lapply(blocks, function(b) b$factors)))
  bidx <- lapply(blocks, function(b) match(b$factors, fnames))
  oidx <- if (length(pat$outside)) match(pat$outside, fnames) else integer(0)
  stopifnot(!anyNA(unlist(bidx)), identical(unlist(bidx), seq_len(nbf)))      # blocks first, in order
  # (3) the declared pattern is a closed, admitted pattern: judged before any matrix is built
  closed_class_mb(pat)
  # population matrices
  Lam <- matrix(0, p, q)
  for (e in lam) { j <- match(e$f, fnames); stopifnot(!is.na(j), e$item <= p); Lam[e$item, j] <- e$v }
  B <- matrix(0, q, q)
  for (e in Bent) { i <- match(e$to, fnames); j <- match(e$from, fnames); stopifnot(!is.na(i), !is.na(j)); B[i, j] <- e$v }
  Psi <- diag(q)
  for (k in seq_len(K)) Psi[bidx[[k]], bidx[[k]]] <- 0.3 + 0.7 * diag(length(bidx[[k]]))
  for (e in cross) { i <- match(e$a, fnames); j <- match(e$b, fnames); stopifnot(!is.na(i), !is.na(j)); Psi[i, j] <- Psi[j, i] <- e$v }
  stopifnot(dim(Lam) == c(p, q), dim(B) == c(q, q), isSymmetric(Psi))
  # (4) declared pattern tied to the population, both ways
  dl <- paste0("y", row(Lam)[Lam != 0], "<-", fnames[col(Lam)[Lam != 0]])
  stopifnot(all(dl %in% pat$loads))                                          # every nonzero loading declared
  for (k in seq_len(K)) {
    others <- setdiff(seq_len(p), blocks[[k]]$items)
    stopifnot(all(Lam[others, bidx[[k]], drop = FALSE] == 0))                # item outside block k: no loading on it
  }
  nzB <- which(B != 0, arr.ind = TRUE)
  dp <- if (nrow(nzB)) paste0(fnames[nzB[, 1]], "<-", fnames[nzB[, 2]]) else character(0)
  stopifnot(setequal(dp, pat$paths))                                         # nonzero B <-> declared paths
  pred_B <- vapply(bidx, function(ix) any(B[ix, , drop = FALSE] != 0), TRUE)
  for (k in seq_len(K))                                                      # block exogenous iff its B rows are zero
    stopifnot(all(vapply(bidx[[k]], function(i) any(B[i, ] != 0), TRUE) == pred_B[k]))
  stopifnot(identical(unname(pred_B), unname(block_roles_mb(pat))))
  inside_exog <- matrix(FALSE, q, q)
  for (k in seq_len(K)) if (!pred_B[k]) inside_exog[bidx[[k]], bidx[[k]]] <- TRUE
  dc <- character(0)
  for (i in seq_len(q - 1L)) for (j in (i + 1L):q)
    if (Psi[i, j] != 0 && !inside_exog[i, j]) dc <- c(dc, paste0(fnames[i], "~~", fnames[j]))
  stopifnot(setequal(dc, pat$covs))                                          # nonzero Psi <-> declared free covariances
  for (z in pat$zero_covs) {
    ab <- strsplit(z, "~~", fixed = TRUE)[[1]]
    stopifnot(Psi[match(ab[1], fnames), match(ab[2], fnames)] == 0)          # declared fixed at 0 is 0
  }
  rs <- vapply(rescov, function(r) sprintf("y%d~~y%d", min(r[1:2]), max(r[1:2])), "")
  stopifnot(setequal(rs, pat$rescovs))
  # (5) block structure
  for (k in seq_len(K))
    stopifnot(max(abs(Psi[bidx[[k]], bidx[[k]], drop = FALSE] -
                      (0.3 + 0.7 * diag(length(bidx[[k]]))))) < 1e-15)       # Psi_kk pattern; diag 1
  stopifnot(all(diag(Psi)[oidx] == 1))                                       # outside psi = 1
  # (6) acyclic: B nilpotent, before solve
  Pw <- diag(q); for (i in seq_len(q)) Pw <- Pw %*% B
  stopifnot(all(Pw == 0))
  # (7) population implied matrices
  IB  <- solve(diag(q) - B)
  Phi <- IB %*% Psi %*% t(IB)
  Phi <- (Phi + t(Phi)) / 2
  mineig <- function(M) min(eigen(M, symmetric = TRUE, only.values = TRUE)$values)
  stopifnot(mineig(Phi) > 0, mineig(Psi) > 0)
  comm <- diag(Lam %*% Phi %*% t(Lam))
  stopifnot(all(comm < 1))
  Theta <- diag(1 - comm, p, p)
  for (r in rescov) Theta[r[1], r[2]] <- Theta[r[2], r[1]] <- r[3]
  stopifnot(mineig(Theta) > 0)
  Sigma <- Lam %*% Phi %*% t(Lam) + Theta
  stopifnot(mineig(Sigma) > 0, max(abs(diag(Sigma) - 1)) < 1e-14)
  thr <- thr_of(npi)
  # simulate (C4's sequence: eta then e), keyed by the case seed
  set.seed(case_seed(nm))
  eta   <- matrix(rnorm(N * q), N, q) %*% chol(Phi)
  e     <- matrix(rnorm(N * p), N, p) %*% chol(Theta)
  ystar <- eta %*% t(Lam) + e
  Y <- vapply(seq_len(p), function(j) findInterval(ystar[, j], thr), integer(N))
  colnames(Y) <- sprintf("y%d", seq_len(p))
  stopifnot(all(vapply(seq_len(p), function(j) length(unique(Y[, j])) == length(thr) + 1, logical(1))))
  # reported only
  shared <- which(rowSums(abs(Lam[, oidx, drop = FALSE])) > 0)
  inres  <- unique(unlist(lapply(rescov, function(r) r[1:2])))
  twob   <- as.integer(names(which(table(unlist(lapply(blocks, function(b) b$items))) > 1)))
  nP <- integer(K)
  for (k in seq_len(K)) {
    Pset <- setdiff(blocks[[k]]$items, c(shared, twob, inres))
    nP[k] <- length(Pset)
  }
  cat(sprintf("case %-3s p=%2d q=%d N=%d max comm %.3f, smallest category count %d, predicted blocks %s\n",
              nm, p, q, N, max(comm),
              min(vapply(seq_len(p), function(j) min(tabulate(Y[, j] + 1)), integer(1))),
              if (any(pred_B)) paste0("b", which(pred_B), collapse = ",") else "none"))
  for (k in seq_len(K))
    cat(sprintf("   b%d m=%d |P|=%d (2m+1=%d, %s)%s\n", k, length(bidx[[k]]), nP[k], 2 * length(bidx[[k]]) + 1,
                if (nP[k] >= 2 * length(bidx[[k]]) + 1) "met" else "NOT met",
                if (pred_B[k]) sprintf("; derived diag Phi: %s",
                                       paste(format(diag(Phi)[bidx[[k]]], digits = 6), collapse = " ")) else ""))
  list(Y = Y, Lam = Lam, B = B, Psi = Psi, Phi = Phi, Theta = Theta, thr = thr, npi = npi,
       p = p, q = q, fnames = fnames, blocks = blocks, pred = pred_B, nP = nP, pat = pat)
}

# --- the eight cases -----------------------------------------------------------
pat_mbf <- mk_pat(list(B1, B2), covs = X4)
C_mbf <- make_case_mb("mbf", 12, pat_mbf, c(lam_b1, lam_b2), list(), cross4, list(), PI4)

pat_mbz <- mk_pat(list(B1, B2), zero_covs = X4)
C_mbz <- make_case_mb("mbz", 12, pat_mbz, c(lam_b1, lam_b2), list(), list(), list(), PI4)

B2two <- list(factors = B2$factors, items = c(4L, B2$items))
pat_mbi <- mk_pat(list(B1, B2two), covs = X4)
C_mbi <- make_case_mb("mbi", 12, pat_mbi, c(lam_b1, lam_b2, list(ent(4, "F3", 0.3))), list(), cross4, list(), PI4)

pat_mbr <- mk_pat(list(B1, B2), covs = X4, rescovs = "y2~~y8")
C_mbr <- make_case_mb("mbr", 12, pat_mbr, c(lam_b1, lam_b2), list(), cross4, list(c(2, 8, 0.20)), PI4)

pat_mbp <- mk_pat(list(B1, B2), paths = P4, covs = "F3~~F4")
C_mbp <- make_case_mb("mbp", 12, pat_mbp, c(lam_b1, lam_b2), paths_b2b1, list(), list(), PI4)

pat_mbc <- mk_pat(list(B1, B2, B3), paths = c(P4, P6),
                  covs = c("F3~~F4", "F5~~F6", "F5~~F7", "F6~~F7"))
C_mbc <- make_case_mb("mbc", 21, pat_mbc, c(lam_b1, lam_b2, lam_b3), c(paths_b2b1, paths_b3b2),
                      list(), list(), PI4)

pat_mbo <- mk_pat(list(B1, B2), outside = "G", out_loads = sprintf("y%d<-G", 13:15),
                  paths = c("F1<-G", "F2<-G", P4), covs = c("F1~~F2", "F3~~F4"))
C_mbo <- make_case_mb("mbo", 15, pat_mbo, c(lam_b1, lam_b2, out_entries(13:15, "G")),
                      c(list(pth("F1", "G", 0.5), pth("F2", "G", 0.3)), paths_b2b1),
                      list(), list(), PI4)

B2g <- list(factors = c("F3", "F4"), items = 10:15)
pat_mbg <- mk_pat(list(B1, B2g), outside = "G", out_loads = sprintf("y%d<-G", 7:9),
                  paths = c("G<-F1", "G<-F2", "F3<-G", "F4<-G"), covs = "F3~~F4")
C_mbg <- make_case_mb("mbg", 15, pat_mbg,
                      c(lam_b1, prim_entries(9, B2g$factors), list(ent(12, "F4", 0.3)), out_entries(7:9, "G")),
                      list(pth("G", "F1", 0.4), pth("G", "F2", 0.3), pth("F3", "G", 0.5), pth("F4", "G", 0.3)),
                      list(), list(), PI4)

CS <- list(mbf = C_mbf, mbz = C_mbz, mbi = C_mbi, mbr = C_mbr, mbp = C_mbp, mbc = C_mbc, mbo = C_mbo, mbg = C_mbg)
stopifnot(identical(names(CS), CASE_NAMES))

files <- character(0)
for (nm in names(CS)) {
  f <- file.path(DATA_DIR, sprintf("esem_mb_%s.csv", nm))
  write_csv_lf(CS[[nm]]$Y, f)
  files <- c(files, f)
}

vec <- function(M) paste(format(as.vector(M)), collapse = " ")
sm  <- function(x) if (length(x)) paste(x, collapse = " ") else "none"
desc <- unlist(lapply(names(CS), function(nm) {
  x <- CS[[nm]]
  blk <- vapply(seq_along(x$blocks), function(k)
    sprintf("b%d = %s on %s (%s)", k, paste(x$blocks[[k]]$factors, collapse = ","),
            paste0("y", range(x$blocks[[k]]$items), collapse = "-"),
            if (x$pred[k]) "predicted" else "exogenous"), "")
  c(sprintf("case %s: p %d, q %d (factors in order %s), %d categories", nm, x$p, x$q,
            paste(x$fnames, collapse = " "), length(x$thr) + 1),
    sprintf("case %s blocks: %s; items in two blocks: %s", nm, paste(blk, collapse = "; "),
            sm(names(which(table(unlist(lapply(x$blocks, function(b) b$items))) > 1)))),
    sprintf("case %s declared: paths %s | free covariances %s | fixed-0 covariances %s | rescovs %s",
            nm, sm(x$pat$paths), sm(x$pat$covs), sm(x$pat$zero_covs), sm(x$pat$rescovs)),
    sprintf("case %s thresholds (all items): %s", nm, vec(round(x$thr, 6))),
    sprintf("case %s Lambda (column-major %dx%d): %s", nm, x$p, x$q, vec(x$Lam)),
    sprintf("case %s B (to x from, column-major %dx%d): %s", nm, x$q, x$q, vec(x$B)),
    sprintf("case %s Psi (column-major %dx%d; a predicted block's and an endogenous outside factor's diagonal is the disturbance variance): %s", nm, x$q, x$q, vec(x$Psi)),
    sprintf("case %s Phi = (I-B)^-1 Psi (I-B)^-T, derived (column-major %dx%d): %s", nm, x$q, x$q, vec(x$Phi)),
    sprintf("case %s Theta (column-major %dx%d): %s", nm, x$p, x$p, vec(x$Theta)),
    sprintf("case %s |P_k| per block %s vs 2m_k+1 %s (reported only)", nm,
            paste(x$nP, collapse = ","), paste(2 * vapply(x$blocks, function(b) length(b$factors), 1L) + 1, collapse = ",")))
}))
write_manifest(MAN, files,
  seeds = as.list(setNames(vapply(names(CS), case_seed, numeric(1)), names(CS))),
  extra = list(packages = c(
    "none (base R only)",
    paste("N", N),
    "seed per case = 20261217 + sum(utf8ToInt(case name)); constants chosen by the main session before any data were generated",
    "class membership asserted by closed_class_mb() (Release D accepted class) on the declared pattern; self-tested against twenty-one refused and twelve further admitted patterns",
    paste("helper md5 fixtures/generate/esem_mb_common.R", unname(tools::md5sum(file.path(GEN_DIR, "esem_mb_common.R")))),
    paste("helper md5 fixtures/generate/esem_common.R", unname(tools::md5sum(file.path(GEN_DIR, "esem_common.R")))),
    desc)))

cat(length(files), "data files and", MAN, "written.\n")
