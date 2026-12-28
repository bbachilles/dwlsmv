# ---------------------------------------------------------------------------
# Drafted by a read-only agent (Release D, session D8, 2026-12-17); reviewed
# and executed by the main session from the repository root, 2026-12-17. Main-
# session change: a covariance fixed at 0 is an absent line, so exog-endog-cov
# judges free covariances only (admitted pattern exog_endog_zero added).
#
# dwlsmv fixture generation -- helper for the multi-block ESEM generators
# (gen_esem_mb_data.R): the Release D accepted class (spec Module 12, ESEM
# "Release D", Accepted class (1)-(6) and "Closed is not admitted") written
# independently of any simulation or fit, so the same rule can judge the
# DECLARED pattern (tier 1) and, later, a fitted parameter table.
# Sourced, not run. No package dependencies. Its md5 is recorded in the
# manifest; it is not a manifest "file".
# ---------------------------------------------------------------------------
#
# SPDX-License-Identifier: GPL-3.0-or-later
# SPDX-FileCopyrightText: 2026 Erik Ruzek

# Pattern fields (all names, never values):
#   blocks        list of list(factors = c("F1","F2"), items = 1:6); an item in two
#                 blocks is listed in both blocks' items
#   outside       names of outside factors
#   loads         "y3<-F2": every FITTED free loading of a block item on a factor
#                 of its block(s), and of any item on an outside factor
#   paths         "F3<-F1" (to<-from), every declared free path
#   covs          "F1~~F3": declared free covariances between factors (blocks'
#                 factors, outside factors) and the free disturbance covariances
#                 of a predicted block (within and between)
#   zero_covs     "F1~~F3": declared FIXED at 0
#   rescovs       "y2~~y8"
#   fixed_nonzero, equalities   character; any entry is refused
# Every refusal is a stop() whose message starts "closed_class_mb[<tag>]:", so a
# self-test can assert WHICH rule fired.

closed_class_mb <- function(pat) {
  bad <- function(tag, ...) stop("closed_class_mb[", tag, "]: ", sprintf(...), call. = FALSE)
  blocks <- pat$blocks; K <- length(blocks)
  bfac <- lapply(blocks, function(b) b$factors)
  m  <- vapply(bfac, length, 1L)
  bf <- unlist(bfac); of <- as.character(pat$outside)
  allf <- c(bf, of)
  if (anyDuplicated(allf))
    bad("factor-in-two-blocks", "factor %s is named more than once", paste(allf[duplicated(allf)], collapse = ","))
  blk <- setNames(c(rep(seq_len(K), m), rep(0L, length(of))), allf)
  split2 <- function(x, sep) {
    if (!length(x)) return(list(a = character(0), b = character(0)))
    s <- strsplit(x, sep, fixed = TRUE)
    list(a = vapply(s, `[`, "", 1), b = vapply(s, `[`, "", 2))
  }
  ld <- split2(pat$loads, "<-"); pa <- split2(pat$paths, "<-")
  cv <- split2(pat$covs, "~~");  zc <- split2(pat$zero_covs, "~~")
  used <- c(ld$b, pa$a, pa$b, cv$a, cv$b, zc$a, zc$b)
  if (!all(used %in% allf))
    bad("unknown-factor", "factor %s is in no block and not outside", paste(setdiff(used, allf), collapse = ","))
  bl <- function(x) unname(blk[x])
  tb <- bl(pa$a); fb <- bl(pa$b)
  ca <- bl(cv$a); cb <- bl(cv$b)
  za <- bl(zc$a); zb <- bl(zc$b)
  # (R1, R2) block items load on every factor of their block; others on none
  items_k <- lapply(blocks, function(b) sprintf("y%d", b$items))
  for (k in seq_len(K)) {
    for (it in items_k[[k]]) {
      n <- sum(ld$a == it & ld$b %in% bfac[[k]])
      if (n != m[k]) bad("item-loads-all", "item %s of block b%d loads on %d of %d block factors", it, k, n, m[k])
    }
    for (it in setdiff(unique(ld$a), items_k[[k]])) {
      if (any(ld$a == it & ld$b %in% bfac[[k]]))
        bad("outside-item", "item %s is not in block b%d but loads on its factors", it, k)
    }
  }
  # (R3) no path within a block
  if (any(tb > 0L & tb == fb)) bad("path-within-block", "a path inside one block")
  # (R4-R7) per pair of blocks: path sets, covariance sets, the (e)-pair
  if (K >= 2L) {
    for (k in seq_len(K - 1L)) for (l in (k + 1L):K) {
      mm <- m[k] * m[l]
      np_kl <- sum(tb == k & fb == l); np_lk <- sum(tb == l & fb == k)
      if (!(np_kl %in% c(0L, mm)) || !(np_lk %in% c(0L, mm)))
        bad("path-set", "blocks b%d and b%d: partial set of paths (%d, %d of %d)", k, l, np_kl, np_lk, mm)
      nf <- sum((ca == k & cb == l) | (ca == l & cb == k))
      nz <- sum((za == k & zb == l) | (za == l & zb == k))
      if (nf > 0L && nz > 0L) bad("cov-mixed", "blocks b%d and b%d: free and fixed covariances mixed", k, l)
      if (!(nf %in% c(0L, mm))) bad("cov-set", "blocks b%d and b%d: %d of %d free covariances", k, l, nf, mm)
      if (!(nz %in% c(0L, mm))) bad("zero-cov-set", "blocks b%d and b%d: %d of %d fixed covariances", k, l, nz, mm)
      if ((np_kl + np_lk) > 0L && nf > 0L)
        bad("epair", "blocks b%d and b%d have both paths and a free covariance", k, l)
    }
  }
  # (R8-R10) outside factor against each block
  for (g in of) for (k in seq_len(K)) {
    np_gk <- sum(tb == k & pa$b == g); np_kg <- sum(pa$a == g & fb == k)
    if (!(np_gk %in% c(0L, m[k])) || !(np_kg %in% c(0L, m[k])))
      bad("outside-path-set", "outside %s and block b%d: partial paths (%d, %d of %d)", g, k, np_gk, np_kg, m[k])
    nfg <- sum((cv$a == g & cb == k) | (cv$b == g & ca == k))
    nzg <- sum((zc$a == g & zb == k) | (zc$b == g & za == k))
    if (nfg > 0L && nzg > 0L) bad("cov-mixed", "outside %s and block b%d: free and fixed covariances mixed", g, k)
    if (!(nfg %in% c(0L, m[k])) || !(nzg %in% c(0L, m[k])))
      bad("outside-cov-set", "outside %s and block b%d: partial covariances (%d free, %d fixed of %d)", g, k, nfg, nzg, m[k])
    if ((np_gk + np_kg) > 0L && nfg > 0L)
      bad("outside-epair", "outside %s and block b%d have both paths and a free covariance", g, k)
  }
  # predicted / endogenous status by path
  entered <- allf %in% unique(pa$a)
  names(entered) <- allf
  pred_blk <- vapply(seq_len(K), function(k) any(entered[bfac[[k]]]), TRUE)
  norm_pair <- function(a, b) {
    ia <- match(a, allf); ib <- match(b, allf)
    ifelse(ia <= ib, paste0(a, "~~", b), paste0(b, "~~", a))
  }
  fkeys <- norm_pair(cv$a, cv$b); zkeys <- norm_pair(zc$a, zc$b)
  for (k in seq_len(K)) {
    if (m[k] < 2L) next
    for (i in seq_len(m[k] - 1L)) for (j in (i + 1L):m[k]) {
      key <- norm_pair(bfac[[k]][i], bfac[[k]][j])
      if (pred_blk[k]) {
        if (key %in% zkeys) bad("pred-cov-fixed", "disturbance covariance %s of predicted block b%d is fixed", key, k)
        if (!(key %in% fkeys)) bad("pred-cov-absent", "disturbance covariance %s of predicted block b%d is not declared free", key, k)
      } else {
        if (key %in% zkeys) bad("exog-cov-fixed", "covariance %s inside exogenous block b%d is fixed", key, k)
      }
    }
  }
  # (R11) a FREE covariance between an exogenous and an endogenous factor (sem rc 498);
  # one fixed at 0 is the same as an absent line and is not refused
  if (length(cv$a) && any(entered[cv$a] != entered[cv$b]))
    bad("exog-endog-cov", "a covariance between an exogenous factor and an endogenous disturbance")
  # (R12) a shared item in a predicted block
  for (k in seq_len(K)) {
    if (pred_blk[k] && any(ld$a %in% items_k[[k]] & ld$b %in% of))
      bad("shared-pred", "an item of predicted block b%d loads on an outside factor", k)
  }
  # (R13) feedback loop: adjacency (from -> to) nilpotent iff acyclic
  nq <- length(allf)
  if (length(pa$a)) {
    A <- matrix(0, nq, nq)
    for (i in seq_along(pa$a)) A[match(pa$b[i], allf), match(pa$a[i], allf)] <- 1
    Pw <- diag(nq)
    for (i in seq_len(nq)) Pw <- Pw %*% A
    if (any(Pw != 0)) bad("cycle", "feedback loop among the declared paths")
  }
  if (length(pat$fixed_nonzero)) bad("fixed-nonzero", "a parameter fixed at a nonzero value")
  if (length(pat$equalities))    bad("equality", "an equality constraint")
  TRUE
}

# which blocks the DECLARED paths make predicted (logical, one per block)
block_roles_mb <- function(pat) {
  to <- if (length(pat$paths)) vapply(strsplit(pat$paths, "<-", fixed = TRUE), `[`, "", 1) else character(0)
  vapply(pat$blocks, function(b) any(b$factors %in% to), TRUE)
}

decl_loads_mb <- function(blocks) {
  unlist(lapply(blocks, function(b)
    as.vector(outer(sprintf("y%d", b$items), b$factors, function(i, f) paste(i, f, sep = "<-")))))
}

# the tag of the rule that refused a pattern; NA if accepted; the full message if
# the failure was not a closed_class_mb refusal (so the comparison below fails)
mb_refusal_tag <- function(pat) {
  r <- tryCatch({ closed_class_mb(pat); NA_character_ }, error = function(e) conditionMessage(e))
  if (is.na(r)) return(NA_character_)
  sub("^closed_class_mb\\[([a-z-]+)\\].*$", "\\1", r)
}

esem_selftest_closed_class_mb <- function() {
  b1 <- list(factors = c("F1", "F2"), items = 1:6)
  b2 <- list(factors = c("F3", "F4"), items = 7:12)
  b3 <- list(factors = c("F5", "F6", "F7"), items = 13:21)
  X4 <- c("F1~~F3", "F1~~F4", "F2~~F3", "F2~~F4")
  P4 <- c("F3<-F1", "F3<-F2", "F4<-F1", "F4<-F2")
  mk <- function(blocks, outside = character(0), out_loads = character(0), paths = character(0),
                 covs = character(0), zero_covs = character(0), rescovs = character(0)) {
    list(blocks = blocks, outside = outside, loads = c(decl_loads_mb(blocks), out_loads),
         paths = paths, covs = covs, zero_covs = zero_covs, rescovs = rescovs,
         fixed_nonzero = character(0), equalities = character(0))
  }
  gl <- sprintf("y%d<-G", 13:15)
  base <- mk(list(b1, b2), "G", gl, covs = X4)
  wh <- function(...) { x <- base; a <- list(...); x[names(a)] <- a; x }
  stopifnot(isTRUE(closed_class_mb(base)))

  # admitted patterns beyond the eight generator cases
  b2two <- list(factors = c("F3", "F4"), items = c(4L, 7:12))
  acc <- list(
    zero_cross   = wh(covs = character(0), zero_covs = X4),
    item_two     = mk(list(b1, b2two), covs = X4),
    chain3       = mk(list(b1, b2, b3), paths = c(P4, "F5<-F3", "F5<-F4", "F6<-F3", "F6<-F4", "F7<-F3", "F7<-F4"),
                      covs = c("F3~~F4", "F5~~F6", "F5~~F7", "F6~~F7")),
    outside_pred = mk(list(b1, b2), "G", gl, paths = c("F1<-G", "F2<-G"), covs = c("F1~~F2")),
    outside_chain = mk(list(b1, b2), "G", sprintf("y%d<-G", 13:15), paths = c("G<-F1", "G<-F2", "F3<-G", "F4<-G"),
                       covs = "F3~~F4"),
    two_pred_cov = mk(list(b1, b2, b3), paths = c(P4, "F5<-F1", "F5<-F2", "F6<-F1", "F6<-F2", "F7<-F1", "F7<-F2"),
                      covs = c("F3~~F4", "F5~~F6", "F5~~F7", "F6~~F7",
                               "F3~~F5", "F3~~F6", "F3~~F7", "F4~~F5", "F4~~F6", "F4~~F7")),
    pred_endo_cov = mk(list(b1, b2), "G", gl, paths = c(P4, "G<-F1", "G<-F2"),
                       covs = c("F3~~F4", "F3~~G", "F4~~G")),
    rescov_cross = wh(rescovs = "y2~~y8"),
    one_factor   = mk(list(list(factors = "F1", items = 1:3), list(factors = "F2", items = 4:6)),
                      paths = "F2<-F1"),
    shared_exog  = wh(loads = c(base$loads, "y1<-G")),
    zero_zero    = wh(covs = character(0), zero_covs = X4, rescovs = c("y2~~y8", "y1~~y7")),
    exog_endog_zero = wh(paths = P4, covs = "F3~~F4", zero_covs = c("F3~~G", "F4~~G"))
  )
  for (nm in names(acc)) {
    if (!isTRUE(closed_class_mb(acc[[nm]]))) stop("selftest: admitted pattern ", nm, " refused")
  }

  # refused patterns: each must be refused by the NAMED rule
  b2dup <- list(factors = c("F2", "F4"), items = 7:12)
  ref <- list(
    list("factor-in-two-blocks", mk(list(b1, b2dup), covs = character(0))),
    list("unknown-factor",       wh(paths = "F9<-F1", covs = character(0))),
    list("item-loads-all",       wh(loads = setdiff(base$loads, "y3<-F2"))),
    list("outside-item",         wh(loads = c(base$loads, "y13<-F1"))),
    list("path-within-block",    wh(paths = "F2<-F1", covs = character(0))),
    list("path-set",             wh(paths = c("F3<-F1", "F3<-F2", "F4<-F1"), covs = character(0))),
    list("cov-set",              wh(covs = X4[1:3])),
    list("zero-cov-set",         wh(covs = character(0), zero_covs = X4[1:2])),
    list("cov-mixed",            wh(covs = X4[1:2], zero_covs = X4[3:4])),
    list("epair",                wh(paths = P4, covs = c(X4, "F3~~F4"))),
    list("outside-path-set",     wh(paths = "G<-F1")),
    list("outside-cov-set",      wh(covs = c(X4, "F1~~G"))),
    list("outside-epair",        wh(paths = c("G<-F1", "G<-F2"), covs = c(X4, "F1~~G", "F2~~G"))),
    list("pred-cov-fixed",       wh(paths = P4, covs = character(0), zero_covs = "F3~~F4")),
    list("pred-cov-absent",      wh(paths = P4, covs = character(0))),
    list("exog-cov-fixed",       wh(zero_covs = "F1~~F2")),
    list("exog-endog-cov",       wh(paths = P4, covs = c("F3~~F4", "F3~~G", "F4~~G"))),
    list("shared-pred",          wh(paths = P4, covs = "F3~~F4", loads = c(base$loads, "y7<-G"))),
    list("cycle",                wh(paths = c("G<-F1", "G<-F2", "F1<-G", "F2<-G"), covs = "F1~~F2")),
    list("fixed-nonzero",        wh(fixed_nonzero = "y1<-F1 @ .7")),
    list("equality",             wh(equalities = "y1<-F1 == y7<-F3"))
  )
  stopifnot(length(ref) >= 12)
  for (r in ref) {
    got <- mb_refusal_tag(r[[2]])
    if (is.na(got) || got != r[[1]])
      stop("selftest: pattern expected refused by [", r[[1]], "] got [", if (is.na(got)) "accepted" else got, "]")
  }
  invisible(TRUE)
}
