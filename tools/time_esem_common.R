# dwlsmv -- D13d: shared by time_esem_lavaan.R, time_esem_mplus.R and time_esem_check.R
# (E-089). Sourced, never run.
#
# Executed 2026-12-22.
#
# The grid, the match-file format, the geomin criterion and its projected gradient (as in
# fixtures/generate/gen_esem_mb_lavaan.R), and the implied moments with their analytic Jacobian.
#
# MATCH FILES, one per program and setting: match_<program>_<arm>.csv, columns cell, model, kind, row, col, value.
#   scalar  N, npar, df, T3, converged, ... (row = the name); dwlsmv also T3n, its T3 on Mplus's N scaling
#   tau     item, threshold number;  lambda item, factor;  beta outcome, predictor;  psi factor, factor
#   s, w    label y1|t1 or y1~~y2: the program's own Stage 1 statistics and weights (dwlsmv, lavaan)
#   rot     block, name: what dwlsmv reports about its rotation
#
# SPDX-License-Identifier: GPL-3.0-or-later
# SPDX-FileCopyrightText: 2026 Erik Ruzek

TDIR   <- file.path("fixtures", "replication", "timing")
LABELS <- c("E2-10", "E2-20", "E3-20", "E4-20", "E4-40", "O-20", "O-40", "X-20", "X-40", "P-30", "P-40")
NS     <- c(1000L, 10000L)
NCAT   <- 5L

# restated from te_popof() in tools/time_esem.do; df and the free-parameter count are compared at the match
spec_of <- function(label) {
  ty <- substr(label, 1, 1); p <- as.integer(sub("^.*-", "", label))
  m  <- if (ty == "E") as.integer(substr(label, 2, 2)) else if (label == "P-40") 3L else 2L
  n  <- switch(ty, E = p, O = p / 2, X = rep(p / 2, 2), P = if (p == 30L) c(10, 10, 10) else c(13, 13, 14))
  no <- if (ty == "O") rep(p / 4, 2) else numeric(0)
  stopifnot(sum(n) + sum(no) == p)
  end <- cumsum(c(n, no)); beg <- c(1, head(end, -1) + 1)
  nb <- length(n)
  blocks <- lapply(seq_len(nb), function(k) list(items = as.integer(beg[k]:end[k]), factors = sprintf("F%d", (k - 1) * m + seq_len(m))))
  outs <- lapply(seq_along(no), function(k) list(items = as.integer(beg[nb + k]:end[nb + k]), factor = sprintf("F%d", nb * m + k)))
  main <- character(p)
  for (b in blocks) main[b$items] <- b$factors[ceiling(seq_along(b$items) * m / length(b$items))]
  for (o in outs)   main[o$items] <- o$factor
  q <- nb * m + length(no); fac <- sprintf("F%d", seq_len(q)); pred <- ty == "P"
  endo <- if (pred) blocks[[3]]$factors else character(0)
  list(label = label, p = p, m = m, q = q, fac = fac, blocks = blocks, outs = outs, main = main, pred = pred,
       endo = endo, exo = setdiff(fac, endo), eps = if (m == 2L) 1e-4 else if (m == 3L) 1e-3 else 1e-2)
}
# free elements: loadings (item, factor), paths, factor covariances. Exogenous factors covary freely; so do the
# predicted block's disturbances.
free_of <- function(sp, model) {
  if (model == "esem") {
    L <- do.call(rbind, c(lapply(sp$blocks, function(b) expand.grid(i = b$items, f = b$factors, stringsAsFactors = FALSE)),
                          lapply(sp$outs, function(o) data.frame(i = o$items, f = o$factor, stringsAsFactors = FALSE))))
  } else L <- data.frame(i = seq_len(sp$p), f = sp$main, stringsAsFactors = FALSE)
  L <- data.frame(item = sprintf("y%d", L$i), f = L$f, stringsAsFactors = FALSE)
  B <- if (sp$pred) expand.grid(to = sp$endo, from = sp$exo, stringsAsFactors = FALSE) else NULL
  pr <- function(f) if (length(f) > 1) t(combn(f, 2)) else NULL
  list(L = L, B = B, C = rbind(pr(sp$exo), pr(sp$endo)))
}
# parameters written (the rotated ones carry m(m-1) redundancies per block) and the df
nrot_of <- function(sp, model) if (model == "esem") length(sp$blocks) * sp$m * (sp$m - 1L) else 0L
nfree_of <- function(sp, model) {
  fr <- free_of(sp, model)
  sp$p * (NCAT - 1L) + nrow(fr$L) + (if (is.null(fr$B)) 0L else nrow(fr$B)) + nrow(fr$C) - nrot_of(sp, model)
}
nstat_of <- function(sp) sp$p * (NCAT - 1L) + sp$p * (sp$p - 1L) / 2L
df_of <- function(sp, model) nstat_of(sp) - nfree_of(sp, model)

cell_of <- function(label, N) sprintf("%s_N%d", label, N)
data_file <- function(label, N) file.path(TDIR, sprintf("esem_%s_N%d.csv", label, N))
reps_of <- function(sp, N) if (sp$p == 40L && N == 10000L) 3L else 5L

fmt17 <- function(x) sprintf("%.17g", x)
match_file <- function(program, arm) file.path(TDIR, sprintf("match_%s_%s.csv", program, arm))
row_of <- function(kind, row, col, value) data.frame(kind = kind, row = row, col = col, value = value, stringsAsFactors = FALSE)
start_match <- function(f) { con <- file(f, "wb"); writeLines("cell,model,kind,row,col,value", con, sep = "\n"); close(con) }
# with named fits, an existing file keeps its other fits
open_match <- function(f, g, named) {
  if (!named || !file.exists(f)) return(start_match(f))
  z <- readLines(f); k <- sub("^([^,]*,[^,]*),.*$", "\\1", z)
  con <- file(f, "wb"); writeLines(z[!(k %in% paste(g$cell, g$model, sep = ","))], con, sep = "\n"); close(con)
}
append_match <- function(f, cell, model, d) {
  con <- file(f, "ab")
  writeLines(paste(cell, model, d$kind, d$row, d$col, fmt17(d$value), sep = ","), con, sep = "\n"); close(con)
}
read_match <- function(program, arm) {
  f <- match_file(program, arm)
  if (!file.exists(f)) return(NULL)
  d <- read.csv(f, colClasses = "character"); d$value <- suppressWarnings(as.numeric(d$value)); d
}

# the solution of one fit as matrices; NULL when the fit is not in the file
sol_of <- function(d, sp, cell, model) {
  d <- d[d$cell == cell & d$model == model, ]
  if (!nrow(d)) return(NULL)
  it <- sprintf("y%d", seq_len(sp$p)); fr <- free_of(sp, model)
  sc <- d[d$kind == "scalar", ]
  out <- list(scalar = setNames(as.list(sc$value), sc$row), conv = isTRUE(sc$value[sc$row == "converged"] == 1))
  if (!any(d$kind == "lambda")) { out$conv <- FALSE; return(out) }      # a failed fit has scalars only
  get <- function(kind, a, b) {
    x <- d[d$kind == kind, ]; i <- match(paste(a, b), paste(x$row, x$col))
    if (anyNA(i)) stop(cell, " ", model, ": ", kind, " not in the match file: ", paste(a, b)[is.na(i)][1])
    x$value[i]
  }
  tau <- matrix(get("tau", rep(it, each = NCAT - 1L), rep(seq_len(NCAT - 1L), sp$p)), NCAT - 1L, sp$p, dimnames = list(NULL, it))
  L <- matrix(0, sp$p, sp$q, dimnames = list(it, sp$fac)); L[cbind(fr$L$item, fr$L$f)] <- get("lambda", fr$L$item, fr$L$f)
  B <- matrix(0, sp$q, sp$q, dimnames = list(sp$fac, sp$fac)); if (sp$pred) B[cbind(fr$B$to, fr$B$from)] <- get("beta", fr$B$to, fr$B$from)
  P <- diag(sp$q); dimnames(P) <- list(sp$fac, sp$fac)
  x <- d[d$kind == "psi", ]; v <- setNames(c(x$value, x$value), c(paste(x$row, x$col), paste(x$col, x$row)))
  if (!is.null(fr$C)) {
    z <- unname(v[paste(fr$C[, 1], fr$C[, 2])]); if (anyNA(z)) stop(cell, " ", model, ": a factor covariance is not in the match file")
    P[fr$C] <- z; P[fr$C[, 2:1, drop = FALSE]] <- z
  }
  # anything nonzero the file holds beyond the declared free elements is an error
  extra <- c(setdiff(paste(d$row, d$col)[d$kind == "lambda" & d$value != 0], paste(fr$L$item, fr$L$f)),
             setdiff(paste(d$row, d$col)[d$kind == "beta" & d$value != 0], if (sp$pred) paste(fr$B$to, fr$B$from)))
  if (length(extra)) stop(cell, " ", model, ": undeclared parameter ", extra[1])
  dg <- x$value[x$row == x$col]
  if (length(dg) && max(abs(dg - 1)) > 1e-6) stop(cell, " ", model, ": a factor (disturbance) variance is not 1")
  c(out, list(tau = tau, L = L, B = B, P = P, d = d))
}

# --- geomin criterion and the oblique GPA stationarity measure (as gen_esem_mb_lavaan.R) ------------------
geomin_Q <- function(L, eps) sum(exp(rowSums(log(L^2 + eps)) / ncol(L)))
geomin_Gq <- function(L, eps) { m <- ncol(L); (2 * L / (m * (L^2 + eps))) * exp(rowSums(log(L^2 + eps)) / m) }
gpa_oblq_norm <- function(L, Phi, eps) {
  Tm <- chol(Phi)
  G  <- -t(t(L) %*% geomin_Gq(L, eps) %*% solve(Tm))
  Gp <- G - Tm %*% diag(colSums(Tm * G), nrow(Tm))
  sqrt(sum(Gp^2))
}

# --- implied moments, c(thresholds item by item, correlations of the lower triangle column by column) -----
item_labels <- function(p) {
  z <- outer(seq_len(p), seq_len(p), function(i, j) sprintf("y%d~~y%d", j, i))
  c(sprintf("y%d|t%d", rep(seq_len(p), each = NCAT - 1L), rep(seq_len(NCAT - 1L), p)), z[lower.tri(z)])
}
implied_of <- function(s) {
  A <- solve(diag(nrow(s$B)) - s$B); S <- s$L %*% A %*% s$P %*% t(A) %*% t(s$L)
  c(as.numeric(s$tau), S[lower.tri(S)])
}
jacobian_of <- function(s, sp, model) {
  fr <- free_of(sp, model); p <- sp$p; lt <- lower.tri(diag(p)); nt <- p * (NCAT - 1L)
  A <- solve(diag(sp$q) - s$B); Phi <- A %*% s$P %*% t(A); G <- s$L %*% A; M <- s$L %*% Phi
  colnames(G) <- colnames(M) <- sp$fac
  sym <- function(a, b) { S <- tcrossprod(a, b); (S + t(S))[lt] }       # a b' + b a'
  unit <- function(i) { e <- numeric(p); e[i] <- 1; e }
  J <- cbind(vapply(seq_len(nrow(fr$L)), function(k) sym(unit(as.integer(sub("y", "", fr$L$item[k]))), M[, fr$L$f[k]]), numeric(sum(lt))),
             if (sp$pred) vapply(seq_len(nrow(fr$B)), function(k) sym(G[, fr$B$to[k]], M[, fr$B$from[k]]), numeric(sum(lt))),
             if (!is.null(fr$C)) vapply(seq_len(nrow(fr$C)), function(k) sym(G[, fr$C[k, 1]], G[, fr$C[k, 2]]), numeric(sum(lt))))
  rbind(cbind(diag(nt), matrix(0, nt, ncol(J))), cbind(matrix(0, sum(lt), nt), J))
}
# largest change in an implied moment from one further Gauss-Newton step on (st, w): the W-projection of the
# residual on the column space of the Jacobian. The rotated parameters' redundancies do not matter to it, and
# the rank is asserted.
gn_change <- function(s, sp, model, st, w) {
  J <- jacobian_of(s, sp, model) * sqrt(w); r <- (st - implied_of(s)) * sqrt(w)
  z <- qr(J, tol = 1e-8)
  if (z$rank != nfree_of(sp, model)) stop(sp$label, " ", model, ": Jacobian rank ", z$rank, ", expected ", nfree_of(sp, model))
  max(abs(qr.fitted(z, r) / sqrt(w)))
}
rot_norms <- function(s, sp) vapply(sp$blocks, function(b)
  gpa_oblq_norm(s$L[b$items, b$factors, drop = FALSE], s$P[b$factors, b$factors, drop = FALSE], sp$eps), 0)

# self-tests: the gradient and the Jacobian against finite differences, and the free-parameter counts
common_selftest <- function() {
  set.seed(1)
  L0 <- matrix(runif(12, -.8, .8), 6, 2); h <- 1e-6; Gn <- L0
  for (i in seq_along(L0)) { a <- b <- L0; a[i] <- a[i] + h; b[i] <- b[i] - h; Gn[i] <- (geomin_Q(a, 1e-3) - geomin_Q(b, 1e-3)) / (2 * h) }
  stopifnot(max(abs(Gn - geomin_Gq(L0, 1e-3))) < 1e-6)
  sp <- spec_of("P-30"); fr <- free_of(sp, "esem"); it <- sprintf("y%d", 1:30)
  s <- list(tau = matrix(rnorm(120), 4), L = matrix(0, 30, 6, dimnames = list(it, sp$fac)),
            B = matrix(0, 6, 6, dimnames = list(sp$fac, sp$fac)), P = diag(6))
  dimnames(s$P) <- dimnames(s$B)
  s$L[cbind(fr$L$item, fr$L$f)] <- runif(nrow(fr$L), -.5, .5); s$B[cbind(fr$B$to, fr$B$from)] <- runif(8, -.3, .3)
  s$P[fr$C] <- s$P[fr$C[, 2:1]] <- runif(nrow(fr$C), -.2, .2)
  fd <- function(set) (implied_of(set(s, h)) - implied_of(set(s, -h))) / (2 * h)
  Jn <- cbind(sapply(1:120, function(k) fd(function(s, d) { s$tau[k] <- s$tau[k] + d; s })),
              sapply(seq_len(nrow(fr$L)), function(k) fd(function(s, d) { i <- cbind(fr$L$item[k], fr$L$f[k]); s$L[i] <- s$L[i] + d; s })),
              sapply(seq_len(nrow(fr$B)), function(k) fd(function(s, d) { i <- cbind(fr$B$to[k], fr$B$from[k]); s$B[i] <- s$B[i] + d; s })),
              sapply(seq_len(nrow(fr$C)), function(k) fd(function(s, d) { a <- fr$C[k, 1]; b <- fr$C[k, 2]
                                                                           s$P[a, b] <- s$P[a, b] + d; s$P[b, a] <- s$P[b, a] + d; s })))
  stopifnot(max(abs(Jn - jacobian_of(s, sp, "esem"))) < 1e-7)
  # hand counts: E2-10: 40 thresholds + 20 + 1 - 2; O-20 CFA: 80 + 20 + 6; P-30: 120 + 60 + 8 + 7 - 6
  stopifnot(nfree_of(spec_of("E2-10"), "esem") == 59, nfree_of(spec_of("O-20"), "cfa") == 106, nfree_of(sp, "esem") == 189)
  invisible(TRUE)
}

# "all" or "cell/model" words after the mode and arm -> the fits to run
fits_of <- function(words = character(0), smoke = FALSE) {
  g <- expand.grid(model = c("esem", "cfa"), N = NS, label = LABELS, stringsAsFactors = FALSE)
  g$cell <- cell_of(g$label, g$N)
  if (smoke) g <- g[g$label %in% c("E2-10", "P-30") & g$N == 1000L, ]
  if (length(words)) {
    k <- paste(g$cell, g$model, sep = "/")
    if (!all(words %in% k)) stop("unknown fit: ", setdiff(words, k)[1])
    g <- g[k %in% words, ]
  }
  g
}
