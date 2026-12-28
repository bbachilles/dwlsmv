# dwlsmv -- D13d: the untimed checks around the ESEM timings (E-089)
#
# Executed 2026-12-22 (all modes). A diagnostic, not a test. Base R only; reads the files the three drivers wrote.
#
#   Rscript tools/time_esem_check.R population   geomin minima of every block's population loadings (before any data)
#   Rscript tools/time_esem_check.R match        same solution? df, T3, loadings against dwlsmv -> esem_match.csv
#   Rscript tools/time_esem_check.R precision    the precision each program reached -> esem_precision.csv
#
# match reads the default arm and, where a cell misses, the tight arm if it is there. It prints the fits that still
# need the tight arm as the words the lavaan and Mplus scripts take. precision needs Mplus's tight arm for every fit.
#
# SPDX-License-Identifier: GPL-3.0-or-later
# SPDX-FileCopyrightText: 2026 Erik Ruzek

source(file.path("tools", "time_esem_common.R"))
common_selftest()
mode <- commandArgs(trailingOnly = TRUE)[1]
stopifnot(mode %in% c("population", "match", "precision"))
cat(sprintf("TE|machine|%s|%s\n", R.version.string, format(Sys.time(), "%Y-%m-%d %H:%M:%S")))

# --- oblique GPA (Jennrich 2002) from L = A T'^-1, Armijo halving, run until the projected gradient is below tol
gpa <- function(A, T0, eps, tol = 1e-7, maxit = 5000L) {
  Tm <- T0; al <- 1; L <- A %*% t(solve(Tm)); Q <- geomin_Q(L, eps); s <- Inf
  for (it in seq_len(maxit)) {
    G <- -t(t(L) %*% geomin_Gq(L, eps) %*% solve(Tm)); Gp <- G - Tm %*% diag(colSums(Tm * G), nrow(Tm)); s <- sqrt(sum(Gp^2))
    if (s < tol) break
    al <- 2 * al; moved <- FALSE
    for (h in 0:40) {
      X <- Tm - al * Gp; Tt <- sweep(X, 2, sqrt(colSums(X^2)), "/")
      Lt <- tryCatch(A %*% t(solve(Tt)), error = function(e) NULL)
      Qt <- if (is.null(Lt)) Inf else geomin_Q(Lt, eps)
      if (Qt < Q - 0.5 * s^2 * al) { moved <- TRUE; break }
      al <- al / 2
    }
    if (!moved) break
    Tm <- Tt; L <- Lt; Q <- Qt
  }
  list(Q = Q, s = s, L = L)
}
# starts: columns are directions, sign copies and column permutations dropped. m = 2: every pair of angles 0, 10, ..,
# 170 degrees. m >= 3: every nonsingular m-subset of the unit vectors and of (e_i +- e_j)/sqrt(2). Plus NRAND random.
grid_starts <- function(m) {
  V <- if (m == 2L) sapply((0:17) * pi / 18, function(a) c(cos(a), sin(a))) else {
    P <- combn(m, 2)
    cbind(diag(m), do.call(cbind, lapply(seq_len(ncol(P)), function(k) { a <- b <- numeric(m)
      a[P[, k]] <- c(1, 1) / sqrt(2); b[P[, k]] <- c(1, -1) / sqrt(2); cbind(a, b) })))
  }
  S <- combn(ncol(V), m, simplify = FALSE)
  Filter(function(X) abs(det(X)) > 1e-6, lapply(S, function(i) unname(V[, i, drop = FALSE])))
}
NRAND <- 500L
population <- function() {
  x <- read.csv(file.path(TDIR, "esem_pop.csv"), colClasses = c(label = "character", kind = "character"))
  bad <- 0L; seen <- list()
  for (l in LABELS) for (k in unique(x$block[x$label == l])) {
    d <- x[x$label == l & x$block == k, ]; g <- function(kind) { z <- d[d$kind == kind, ]
      M <- matrix(0, max(z$row) - min(z$row) + 1L, max(z$col)); M[cbind(z$row - min(z$row) + 1L, z$col)] <- z$value; M }
    L <- g("lambda"); Phi <- g("phi"); eps <- d$value[d$kind == "eps"]; m <- ncol(L)
    ky <- paste(c(eps, sprintf("%.12g", L), sprintf("%.12g", Phi)), collapse = " ")
    if (!is.null(seen[[ky]])) { cat(sprintf("TE|population|%s b%s|same block as %s\n", l, k, seen[[ky]])); next }
    seen[[ky]] <- paste0(l, " b", k)
    A <- L %*% t(chol(Phi))                                  # an unrotated solution with the same L Phi L'
    set.seed(20261222L)
    st <- c(grid_starts(m), lapply(seq_len(NRAND), function(i) { X <- matrix(rnorm(m * m), m); sweep(X, 2, sqrt(colSums(X^2)), "/") }))
    r <- lapply(st, function(T0) gpa(A, T0, eps)); r <- r[vapply(r, function(z) z$s < 1e-5, NA)]
    r <- r[order(vapply(r, `[[`, 0, "Q"))]; q <- vapply(r, `[[`, 0, "Q")
    # near-equal Q with different loadings: two solutions the Q comparison alone would merge
    tie <- max(vapply(r[q <= 1.01 * q[1]], function(z) col_gap(z$L, r[[1]]$L), 0))
    new <- c(TRUE, diff(q) > 1e-8 + 1e-6 * head(q, -1)); mins <- q[new]; n <- tabulate(cumsum(new))
    gap <- if (length(mins) > 1) mins[2] / mins[1] - 1 else NA
    fl <- (!is.na(gap) && gap < 0.01) || tie > 1e-3; bad <- bad + fl
    cat(sprintf("TE|population|%s b%s|m %d|eps %g|starts %d (grid %d)|converged %d|distinct minima %d|best Q %.8f (%d starts)|second +%s%%|loadings within 1%% of best Q differ by %.1e|Q at the population loadings %.8f|%s\n",
                l, k, m, eps, length(st), length(st) - NRAND, length(q), length(mins), mins[1], n[1],
                if (is.na(gap)) "none" else sprintf("%.3f", 100 * gap), tie, geomin_Q(L, eps), if (fl) "NEW PATTERN NEEDED" else "ok"))
    flush.console()
  }
  cat(sprintf("TE|population|blocks needing a new pattern: %d\n", bad))
}

# --- the match -------------------------------------------------------------------------------------------------
perms <- function(n) if (n == 1) matrix(1L, 1, 1) else do.call(rbind, lapply(seq_len(n), function(i) {
  s <- perms(n - 1); r <- setdiff(seq_len(n), i); cbind(i, matrix(r[s], nrow(s))) }))
# largest loading difference after the best signed permutation of the columns (a sign per column is chosen column by
# column, since the maximum over columns separates)
col_gap <- function(X, Y) {
  m <- ncol(X)
  D <- outer(seq_len(m), seq_len(m), Vectorize(function(i, j) min(max(abs(X[, i] - Y[, j])), max(abs(X[, i] + Y[, j])))))
  min(apply(perms(m), 1, function(p) max(D[cbind(seq_len(m), p)])))
}
lambda_gap <- function(a, b, sp, model) {
  if (model == "cfa") return(max(vapply(sp$fac, function(f) { i <- which(sp$main == f)
    col_gap(a$L[i, f, drop = FALSE], b$L[i, f, drop = FALSE]) }, 0)))
  max(c(vapply(sp$blocks, function(k) col_gap(a$L[k$items, k$factors, drop = FALSE], b$L[k$items, k$factors, drop = FALSE]), 0),
        vapply(sp$outs, function(o) col_gap(a$L[o$items, o$factor, drop = FALSE], b$L[o$items, o$factor, drop = FALSE]), 0)))
}
Qs <- function(s, sp) vapply(sp$blocks, function(b) geomin_Q(s$L[b$items, b$factors, drop = FALSE], sp$eps), 0)
TOL_T3 <- 1e-3; TOL_L <- 0.01
judge <- function(o, s, sp, model, program) {
  if (is.null(s)) return(NULL)
  if (!s$conv || !o$conv) return(list(ok = FALSE, df = NA, t3 = NA, lam = NA, q = "", why = "not converged"))
  if (o$scalar$df != df_of(sp, model)) stop(sp$label, " ", model, ": dwlsmv's df is not the design's")
  ref <- if (program == "mplus") o$scalar$T3n else o$scalar$T3        # Mplus: on its own N scaling (protocol of 2026-11)
  t3 <- abs(s$scalar$T3 - ref) / ref; lam <- lambda_gap(o, s, sp, model); dfok <- s$scalar$df == o$scalar$df
  list(ok = dfok && t3 <= TOL_T3 && lam <= TOL_L, df = s$scalar$df, t3 = t3, lam = lam,
       q = if (model == "esem") paste(sprintf("%.6f/%.6f", Qs(o, sp), Qs(s, sp)), collapse = " ") else "",
       why = paste(c(if (!dfok) "df", if (t3 > TOL_T3) "T3", if (lam > TOL_L) "loadings"), collapse = "+"))
}
match_all <- function(verbose = TRUE) {
  D <- read_match("dwlsmv", "default"); stopifnot(!is.null(D)); g <- fits_of(); out <- list()
  for (program in c("lavaan", "mplus")) {
    X <- read_match(program, "default"); Y <- read_match(program, "tight"); todo <- character(0)
    if (is.null(X)) { cat("TE|match|no file for ", program, "\n", sep = ""); next }
    for (i in seq_len(nrow(g))) {
      sp <- spec_of(g$label[i]); model <- g$model[i]; cell <- g$cell[i]
      o <- sol_of(D, sp, cell, model); if (is.null(o)) stop("no dwlsmv fit: ", cell, " ", model)
      j <- judge(o, sol_of(X, sp, cell, model), sp, model, program)
      if (is.null(j)) stop("no ", program, " fit: ", cell, " ", model)
      for (k in c("df", "T3")) if (is.null(o$scalar[[k]])) o$scalar[[k]] <- NA      # the command stopped
      j2 <- if (!j$ok && !is.null(Y)) judge(o, sol_of(Y, sp, cell, model), sp, model, program)
      # a cell where a program does not converge at the settings timed is unmatched, whatever the tight arm says
      v <- if (j$ok) "matched" else if (j$why == "not converged") "UNMATCHED" else if (is.null(j2)) "MISS, tight arm needed" else
        if (j2$ok) "matched when tightened" else "UNMATCHED"
      # withheld SEs: the solution may match, but that program did less work, so its time is not compared
      s0 <- sol_of(X, sp, cell, model); wh <- c(if (isTRUE(o$scalar$withheld == 1)) "dwlsmv", if (isTRUE(s0$scalar$withheld == 1)) program)
      if (startsWith(v, "matched") && length(wh)) v <- paste0(v, ", SEs withheld (", paste(wh, collapse = ", "), "): time not compared")
      if (v == "MISS, tight arm needed") todo <- c(todo, paste(cell, model, sep = "/"))
      z <- function(x, k) if (is.null(x)) NA else x[[k]]
      out[[length(out) + 1L]] <- data.frame(program = program, cell = cell, model = model, verdict = v, df = o$scalar$df, df_other = j$df,
        T3 = o$scalar$T3, T3_rel = j$t3, loading_gap = j$lam, why = j$why, T3_rel_tight = z(j2, "t3"), loading_gap_tight = z(j2, "lam"),
        Q_ours_theirs = j$q, Q_tight = if (is.null(j2)) "" else j2$q, stringsAsFactors = FALSE)
      if (verbose) cat(sprintf("TE|match|%s|%s|%s|%s|df %g/%g|T3 rel %.1e|loadings %.1e|%s|tight: T3 rel %.1e loadings %.1e|Q %s|Q tight %s\n",
        program, cell, model, v, o$scalar$df, j$df, j$t3, j$lam, j$why, z(j2, "t3"), z(j2, "lam"), j$q, if (is.null(j2)) "" else j2$q))
    }
    if (length(todo) && verbose) cat("TE|todo|", program, "|tight ", paste(todo, collapse = " "), "\n", sep = "")
  }
  do.call(rbind, out)
}

# --- the precision reached ----------------------------------------------------------------------------------------
round8 <- function(s) { for (k in c("tau", "L", "B", "P")) s[[k]] <- signif(s[[k]], 8); s }
stage1_of <- function(s, sp) {
  z <- function(k) { x <- s$d[s$d$kind == k, ]; v <- x$value[match(item_labels(sp$p), x$row)]; stopifnot(!anyNA(v)); v }
  list(s = z("s"), w = z("w"))
}
precision <- function() {
  M <- match_all(verbose = FALSE); stopifnot(!any(M$verdict == "MISS, tight arm needed"))
  D <- read_match("dwlsmv", "default"); L <- read_match("lavaan", "default")
  X <- read_match("mplus", "default"); Y <- read_match("mplus", "tight"); stopifnot(!is.null(Y))
  g <- fits_of(); out <- list()
  for (i in seq_len(nrow(g))) {
    sp <- spec_of(g$label[i]); model <- g$model[i]; cell <- g$cell[i]; esem <- model == "esem"
    o <- sol_of(D, sp, cell, model); if (!o$conv) next
    st <- stage1_of(o, sp); rot <- function(s) if (esem) max(rot_norms(s, sp)) else NA
    f0 <- gn_change(o, sp, model, st$s, st$w); r0 <- rot(o)
    lf <- gn_change(round8(o), sp, model, st$s, st$w); lr <- rot(round8(o))
    # dwlsmv's own report of the gradient, as a check on this script's function
    if (esem) { q <- o$d[o$d$kind == "rot" & o$d$col == "gpnorm", "value"]
      if (max(abs(q - rot_norms(o, sp))) > 1e-9) stop(cell, ": the projected gradient differs from dwlsmv's own") }
    for (program in c("lavaan", "mplus")) {
      v <- M$verdict[M$program == program & M$cell == cell & M$model == model]
      s <- sol_of(if (program == "lavaan") L else X, sp, cell, model)
      f1 <- r1 <- NA
      if (startsWith(v, "matched")) {
        r1 <- rot(s)
        if (program == "lavaan") { w <- stage1_of(s, sp); f1 <- gn_change(s, sp, model, w$s, w$w) } else {
          t <- sol_of(Y, sp, cell, model); if (!is.null(t) && t$conv) f1 <- max(abs(implied_of(s) - implied_of(t))) }
      }
      le <- function(a, b, lim) !is.na(b) && (a <= b || a <= lim)
      cl <- if (!startsWith(v, "matched")) "unmatched, not compared" else if (is.na(f1)) "NO EVIDENCE (no tight refit)" else if (le(f0, f1, lf) && (!esem || le(r0, r1, lr))) "supported" else "NOT SUPPORTED"
      out[[length(out) + 1L]] <- data.frame(cell = cell, model = model, program = program, verdict = v, fit_ours = f0, fit_theirs = f1, fit_limit = lf,
        rot_ours = r0, rot_theirs = r1, rot_limit = lr, claim = cl, stringsAsFactors = FALSE)
      sh <- function(x, lim) if (is.na(x)) "-" else if (x <= lim) "below the limit" else sprintf("%.1e", x)
      cat(sprintf("TE|precision|%s|%s|%s|fit: ours %s theirs %s limit %.1e|rotation: ours %s theirs %s limit %s|%s\n",
                  cell, model, program, sh(f0, lf), sh(f1, lf), lf, sh(r0, lr), sh(r1, lr), if (esem) sprintf("%.1e", lr) else "-", cl))
      flush.console()
    }
  }
  do.call(rbind, out)
}

wr <- function(d, f) { con <- file(file.path(TDIR, f), "wb"); write.csv(d, con, row.names = FALSE, eol = "\n"); close(con) }
if (mode == "population") population()
if (mode == "match") {
  M <- match_all(); wr(M, "esem_match.csv")
  print(table(M$program, M$verdict))
}
if (mode == "precision") { P <- precision(); wr(P, "esem_precision.csv"); print(table(P$program, P$claim)) }
cat(sprintf("TE|done|%s|%s\n", mode, format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
