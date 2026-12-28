# dwlsmv -- D13d: EFA/ESEM timings, lavaan (E-089)
#
# Executed 2026-12-22 and 23: match, smoke and time. NOT YET EXECUTED: tight (no cell needed it). A diagnostic, not a test.
#
#   Rscript tools/time_esem_lavaan.R match [fit ...]   one untimed fit each at the timed settings -> match_lavaan_default.csv
#   Rscript tools/time_esem_lavaan.R tight [fit ...]   the fixtures' tightened settings -> match_lavaan_tight.csv (cells that miss)
#   Rscript tools/time_esem_lavaan.R time              median of 5 (3 at p 40, N 10,000) after one warm-up
#   Rscript tools/time_esem_lavaan.R smoke             time, E2-10 and P-30 at N 1,000
# A fit is written cell/model, e.g. P-30_N1000/esem.
#
# Syntax adapted from fixtures/generate/gen_esem_mb_lavaan.R. The default arm leaves the optimizer, gpa_tol,
# gpa_algorithm and max_iter at lavaan's defaults; the tight arm sets them as that generator does.
#
# SPDX-License-Identifier: GPL-3.0-or-later
# SPDX-FileCopyrightText: 2026 Erik Ruzek

source(file.path("tools", "time_esem_common.R"))
common_selftest()
LIB <- Sys.getenv("DWLSMV_LAVAAN_LIB", file.path(Sys.getenv("LOCALAPPDATA"), "R", "lib-lavaan-0.7-3"))
suppressPackageStartupMessages(library(lavaan, lib.loc = LIB))
stopifnot(as.character(packageVersion("lavaan")) == "0.7.3")
a <- commandArgs(trailingOnly = TRUE); mode <- a[1]
stopifnot(mode %in% c("match", "tight", "time", "smoke"))
cat(sprintf("TE|machine|%s|lavaan %s from %s|%s\n", R.version.string, packageVersion("lavaan"), dirname(find.package("lavaan")),
            format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
SEED <- 20261222L

plus <- function(x) paste(x, collapse = " + ")
syntax_of <- function(sp, model) {
  y <- function(i) plus(sprintf("y%d", i))
  if (model == "esem") {
    out <- vapply(seq_along(sp$blocks), function(k)
      paste(plus(sprintf('efa("b%d")*%s', k, sp$blocks[[k]]$factors)), "=~", y(sp$blocks[[k]]$items)), "")
    for (o in sp$outs) out <- c(out, paste(o$factor, "=~", y(o$items)))
  } else out <- vapply(sp$fac, function(f) paste(f, "=~", y(which(sp$main == f))), "")
  if (sp$pred) {
    for (g in sp$endo) out <- c(out, paste(g, "~", plus(sp$exo)))
    # efa() frees a predicted block's disturbance covariances by default; the free set is asserted below
    if (model == "cfa") { z <- combn(sp$endo, 2); out <- c(out, paste(z[1, ], "~~", z[2, ])) }
  }
  paste(out, collapse = "\n")
}
args_of <- function(sp, model, d, tight) {
  x <- list(model = syntax_of(sp, model), data = d, ordered = names(d), estimator = "WLSMV", parameterization = "delta",
            test = "scaled.shifted", zero.add = c(0.5, 0), zero.keep.margins = TRUE, std.lv = TRUE,
            information.bread = "expected", baseline = FALSE)
  if (model == "esem") {
    x$rotation <- "geomin"; x$rotation.se <- "bordered"
    x$rotation.args <- list(geomin_epsilon = sp$eps, rstarts = 30L, row_weights = "none", std_ov = FALSE, orthogonal = FALSE)
    if (tight) x$rotation.args <- c(x$rotation.args, list(gpa_tol = 1e-12, gpa_algorithm = "bb", max_iter = 10000L))
  }
  if (tight) { x$optim.method <- "GN"; x$gn.args <- list(max_iter = 500L, tol_x = 1e-12, tol_g = 1e-12) }
  x
}
fit_of <- function(x) { set.seed(SEED); do.call(lavaan::sem, x) }
read_y <- function(label, N) { d <- read.csv(data_file(label, N), colClasses = "integer"); d[] <- lapply(d, ordered, levels = 0:(NCAT - 1L)); d }

# settings from lavaan's own record, every name checked to exist
settings_of <- function(f, sp, model) {
  op <- lavInspect(f, "options")
  need <- function(x, n) { if (!(n %in% names(x))) stop("lavaan option absent: ", n); x[[n]] }
  stopifnot("scaled.shifted" %in% need(op, "test"), identical(need(op, "parameterization"), "delta"),
            identical(need(op, "std.lv"), TRUE), identical(need(op, "baseline"), FALSE),
            identical(need(op, "information.bread"), "expected"))
  s <- sprintf("estimator %s|optim.method %s", need(op, "estimator"), paste(need(op, "optim.method"), collapse = "/"))
  if (model == "esem") {
    ra <- need(op, "rotation.args")
    stopifnot(identical(tolower(need(op, "rotation")), "geomin"), identical(need(op, "rotation.se"), "bordered"),
              isTRUE(need(ra, "geomin_epsilon") == sp$eps), isTRUE(need(ra, "rstarts") == 30), identical(need(ra, "std_ov"), FALSE),
              identical(need(ra, "row_weights"), "none"), identical(need(ra, "orthogonal"), FALSE))
    s <- sprintf("%s|rotation geomin oblique bordered eps %g starts 30 std_ov FALSE row_weights none|gpa_algorithm %s gpa_tol %g max_iter %g",
                 s, sp$eps, need(ra, "gpa_algorithm"), need(ra, "gpa_tol"), need(ra, "max_iter"))
  }
  s
}
withheld_of <- function(f, model, sp) {
  pt <- parTable(f); se <- pt$se[pt$free > 0]
  length(se) == 0 || anyNA(se) || any(se <= 0)
}

rows_of <- function(f, sp, model) {
  e <- lavInspect(f, "est"); it <- sprintf("y%d", seq_len(sp$p)); fr <- free_of(sp, model)
  pt <- parTable(f); fp <- pt[pt$free > 0, ]
  # the free set is the declared one, nothing extra and nothing missing
  key <- function(a, b) paste(pmin(a, b), pmax(a, b))
  z <- fp[fp$op == "~~", ]
  stopifnot(setequal(paste(fp$rhs, fp$lhs)[fp$op == "=~"], paste(fr$L$item, fr$L$f)),
            setequal(paste(fp$lhs, fp$rhs)[fp$op == "~"], if (sp$pred) paste(fr$B$to, fr$B$from) else character(0)),
            setequal(key(z$lhs, z$rhs), key(fr$C[, 1], fr$C[, 2])), !any(z$lhs == z$rhs), sum(fp$op == "|") == sp$p * (NCAT - 1L))
  L <- e$lambda[it, sp$fac, drop = FALSE]; P <- e$psi[sp$fac, sp$fac, drop = FALSE]
  t0 <- setNames(as.numeric(e$tau), rownames(e$tau)); tl <- item_labels(sp$p)[seq_len(sp$p * (NCAT - 1L))]
  stopifnot(setequal(names(t0), tl)); t0 <- t0[tl]
  w <- lavInspect(f, "wls.obs"); W <- lavInspect(f, "wls.v"); W <- if (is.matrix(W)) diag(W) else as.numeric(W)
  lab <- names(w); ours <- item_labels(sp$p)
  sw <- function(x) vapply(strsplit(x, "~~", fixed = TRUE), function(k) paste(rev(k), collapse = "~~"), "")
  lab[!(lab %in% ours)] <- sw(lab[!(lab %in% ours)])
  stopifnot(length(W) == length(w), setequal(lab, ours), all(W > 0))
  tt <- lavInspect(f, "test")
  out <- rbind(
    row_of("scalar", c("N", "npar", "df", "T3", "converged", "withheld", "iterations"), "",
           c(lavInspect(f, "ntotal"), nstat_of(sp) - tt$standard$df, tt$scaled.shifted$df, tt$scaled.shifted$stat,
             as.integer(lavInspect(f, "converged")), as.integer(withheld_of(f, model, sp)), lavInspect(f, "iterations"))),
    row_of("tau", sub("\\|.*", "", tl), sub(".*\\|t", "", tl), unname(t0)),
    row_of("lambda", rep(it, sp$q), rep(sp$fac, each = sp$p), as.numeric(L)),
    row_of("psi", rep(sp$fac, sp$q), rep(sp$fac, each = sp$q), as.numeric(P)))
  if (sp$pred) out <- rbind(out, row_of("beta", rep(sp$fac, sp$q), rep(sp$fac, each = sp$q), as.numeric(e$beta[sp$fac, sp$fac])))
  rbind(out, row_of("s", lab, "", as.numeric(w)), row_of("w", lab, "", W))
}

tight <- mode == "tight"
g <- fits_of(a[-1], smoke = mode == "smoke")
if (mode %in% c("match", "tight")) {
  out <- match_file("lavaan", if (tight) "tight" else "default"); open_match(out, g, length(a) > 1L)
}
for (i in seq_len(nrow(g))) {
  sp <- spec_of(g$label[i]); model <- g$model[i]; N <- g$N[i]; cell <- g$cell[i]
  d <- read_y(g$label[i], N); x <- args_of(sp, model, d, tight)
  wrn <- character(0)
  f <- tryCatch(withCallingHandlers(fit_of(x), warning = function(w) { wrn <<- c(wrn, conditionMessage(w)); invokeRestart("muffleWarning") }),
                error = function(e) e)
  for (w in unique(wrn)) cat(sprintf("TE|warning|lavaan|%s|%s|%s\n", cell, model, gsub("\\s+", " ", w)))
  if (inherits(f, "error")) {
    cat(sprintf("TE|error|lavaan|%s|%s|%s\n", cell, model, gsub("\\s+", " ", conditionMessage(f))))
    if (mode %in% c("match", "tight")) append_match(out, cell, model, row_of("scalar", "converged", "", 0))
    next
  }
  # a failure of this script on one fit is printed and leaves that fit out of the file; it is not non-convergence
  tryCatch({
  cat(sprintf("TE|settings|lavaan|%s|%s|%s\n", cell, model, settings_of(f, sp, model)))
  if (mode %in% c("match", "tight")) {
    if (!lavInspect(f, "converged")) {
      append_match(out, cell, model, row_of("scalar", "converged", "", 0))
      cat(sprintf("TE|%s|lavaan|%s|%s|converged 0\n", mode, cell, model))
    } else {
    append_match(out, cell, model, rows_of(f, sp, model))
    fm <- lavInspect(f, "test")$scaled.shifted
    cat(sprintf("TE|%s|lavaan|%s|%s|df %g|T3 %.6f|converged 1|iterations %d\n", mode, cell, model, fm$df, fm$stat,
                as.integer(lavInspect(f, "iterations"))))
    }
  } else {
    R <- reps_of(sp, N); t <- numeric(R)
    for (r in seq_len(R)) {
      t0 <- proc.time()[["elapsed"]]
      f <- suppressWarnings(fit_of(x))
      t[r] <- proc.time()[["elapsed"]] - t0
    }
    cat(sprintf("TE|time|lavaan|%s|%s|reps %d|total %9.4f|converged %d|iterations %d|withheld %d|each %s\n", cell, model, R, median(t),
                as.integer(lavInspect(f, "converged")), as.integer(lavInspect(f, "iterations")),
                as.integer(withheld_of(f, model, sp)), paste(sprintf("%.3f", t), collapse = " ")))
  }
  }, error = function(e) cat(sprintf("TE|scripterror|lavaan|%s|%s|%s\n", cell, model, gsub("\\s+", " ", conditionMessage(e)))))
  flush.console()
}
cat(sprintf("TE|done|%s|%s\n", mode, format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
