# dwlsmv -- D13d: EFA/ESEM timings, Mplus (E-089)
#
# Executed 2026-12-22 and 23: every mode. A diagnostic, not a test.
#
#   Rscript tools/time_esem_mplus.R match [fit ...]   one untimed run each at the timed settings -> match_mplus_default.csv
#   Rscript tools/time_esem_mplus.R tight [fit ...]   CONVERGENCE = 1e-7, the fixtures' setting -> match_mplus_tight.csv
#                                                     (the precision table needs all 44; also used for cells that miss)
#   Rscript tools/time_esem_mplus.R time              median of 5 (3 at p 40, N 10,000) after one run, PROCESSORS 1 and 6
#   Rscript tools/time_esem_mplus.R smoke             time, E2-10 and P-30 at N 1,000
# A fit is written cell/model, e.g. P-30_N1000/esem.
#
# Input syntax and the output parsers (TECH1 numbering, MODEL RESULTS, the RESULTS file's order) are adapted from
# fixtures/generate/gen_esem_mb_mplus.R. The timed input has no OUTPUT and no SAVEDATA command. The match and tight
# runs' .inp, .out and .res files are kept in fixtures/replication/timing/mplus_<arm>/.
#
# SPDX-License-Identifier: GPL-3.0-or-later
# SPDX-FileCopyrightText: 2026 Erik Ruzek

source(file.path("tools", "time_esem_common.R"))
common_selftest()
a <- commandArgs(trailingOnly = TRUE); mode <- a[1]
stopifnot(mode %in% c("match", "tight", "time", "smoke"))
mplus_exe <- "C:/Program Files/Mplus/Mplus.exe"
stopifnot(file.exists(mplus_exe))
work <- file.path(tempdir(), "dwlsmv_time_esem_mplus"); dir.create(work, showWarnings = FALSE, recursive = TRUE)
CONV_TIGHT <- 1e-7

run_once <- function(inp) {
  owd <- setwd(work); on.exit(setwd(owd))
  t0 <- proc.time()[["elapsed"]]
  processx::run(mplus_exe, inp, error_on_status = FALSE)
  proc.time()[["elapsed"]] - t0
}
wrap_stmt <- function(head, items, final = ";", width = 84) {
  # a block label stays on its last item's line: Mplus refuses "(*k)" on a line of its own (seen 2026-12-22)
  toks <- items; toks[length(toks)] <- paste0(toks[length(toks)], if (identical(final, ";")) ";" else paste0(" ", final))
  out <- character(0); cur <- head
  for (tk in toks) if (nchar(cur) + 1L + nchar(tk) > width) { out <- c(out, cur); cur <- paste0("      ", tk) } else cur <- paste(cur, tk)
  c(out, cur)
}
input_of <- function(stem, base, sp, model, np, tight, save) {
  ys <- sprintf("y%d", seq_len(sp$p)); y <- function(i) sprintf("y%d", i); esem <- model == "esem"
  L <- c(sprintf("TITLE: dwlsmv D13d timing %s", base), sprintf("DATA: FILE IS %s.dat;", stem), "VARIABLE:",
         wrap_stmt("  NAMES =", ys), wrap_stmt("  CATEGORICAL =", ys),
         "ANALYSIS:", "  ESTIMATOR = WLSMV;", "  PARAMETERIZATION = DELTA;", sprintf("  PROCESSORS = %d;", np),
         if (esem) c(sprintf("  ROTATION = GEOMIN (OBLIQUE %s);", format(sp$eps, scientific = FALSE)),
                     "  ROWSTANDARDIZATION = CORRELATION;", "  RSTARTS = 30;"),
         if (tight) sprintf("  CONVERGENCE = %s;", format(CONV_TIGHT, scientific = FALSE)), "MODEL:")
  one <- function(f, i) { v <- y(i); v[1] <- paste0(v[1], "*"); c(wrap_stmt(sprintf("  %s BY", f), v), sprintf("  %s@1;", f)) }
  if (esem) {
    for (k in seq_along(sp$blocks)) {
      b <- sp$blocks[[k]]
      L <- c(L, wrap_stmt(sprintf("  %s-%s BY", b$factors[1], b$factors[sp$m]), y(b$items), final = sprintf("(*%d);", k)))
    }
    for (o in sp$outs) L <- c(L, one(o$factor, o$items))
  } else for (f in sp$fac) L <- c(L, one(f, which(sp$main == f)))
  for (g in sp$endo) L <- c(L, wrap_stmt(sprintf("  %s ON", g), sp$exo))
  # factor covariances; inside an efa block they are Mplus's own default and are not written
  C <- free_of(sp, model)$C
  blk <- setNames(seq_along(sp$fac) + 100L, sp$fac)
  if (esem) for (k in seq_along(sp$blocks)) blk[sp$blocks[[k]]$factors] <- k
  C <- C[blk[C[, 1]] != blk[C[, 2]], , drop = FALSE]
  for (g in unique(C[, 2])) L <- c(L, wrap_stmt(sprintf("  %s WITH", g), C[C[, 2] == g, 1]))
  if (save) L <- c(L, "OUTPUT: TECH1;", "SAVEDATA:", sprintf("  RESULTS ARE %s.res;", base))
  stopifnot(nchar(L) <= 90)
  L
}

# --- output parsers ------------------------------------------------------------------------------------------
kv <- function(lines, key) {
  ix <- grep(paste0("^\\s*", key, "\\s{2,}"), lines)
  if (length(ix) != 1L) stop("output: '", key, "' found ", length(ix), " times")
  trimws(sub(paste0("^\\s*", key, "\\s+"), "", lines[ix]))
}
num_d <- function(s) as.numeric(sub("D", "E", s, fixed = TRUE))
num_tok <- function(line, k) as.numeric(sub("\\*$", "", strsplit(trimws(line), "\\s+")[[1]][k]))
printed_fit <- function(lines) {
  i <- grep("^Chi-Square Test of Model Fit\\s*$", lines)[1]
  if (is.na(i)) stop("output: no chi-square block")
  at <- function(from, rx) from - 1L + grep(rx, lines[from:length(lines)])[1]
  list(chi = num_tok(lines[at(i, "^\\s+Value\\s")], 2), df = num_tok(lines[at(i, "^\\s+Degrees of Freedom\\s")], 4),
       nfree = num_tok(lines[grep("^Number of Free Parameters\\s", lines)[1]], 5))
}
low <- function(x) sub("^Y", "y", x)       # Mplus prints upper case; the factors F1.. are upper case already
# TECH1 PARAMETER SPECIFICATION (the rotated solution's for an ESEM): number, kind, row, col
tech1 <- function(lines, esem) {
  i0 <- if (esem) grep("TECHNICAL 1 OUTPUT FOR THE ROTATED SOLUTION", lines, fixed = TRUE) else grep("^TECHNICAL 1 OUTPUT", lines)
  if (length(i0) != 1L) stop("TECH1 heading found ", length(i0), " times")
  rest <- lines[(i0 + 1L):length(lines)]
  s <- grep("^\\s+PARAMETER SPECIFICATION\\s*$", rest)[1]; e <- grep("^\\s+STARTING VALUES\\s*$", rest)[1]
  if (is.na(s) || is.na(e) || e <= s) stop("TECH1: PARAMETER SPECIFICATION / STARTING VALUES not found")
  rest <- rest[(s + 1L):(e - 1L)]; st <- 0L; mn <- ""; cn <- character(0); ent <- list()
  for (L in rest) {
    blank <- !nzchar(trimws(L))
    if (st == 0L) { if (blank) next
      mn <- trimws(L); if (!(mn %in% c("TAU", "NU", "LAMBDA", "THETA", "ALPHA", "BETA", "PSI"))) stop("TECH1: matrix '", mn, "'"); st <- 1L; next }
    if (st == 1L) { cn <- strsplit(trimws(L), "\\s+")[[1]]; st <- 2L; next }
    if (st == 2L) { if (!grepl("^\\s*_+", L)) stop("TECH1: no underscore line after ", mn); st <- 3L; next }
    if (blank) { st <- 0L; next }
    tk <- strsplit(trimws(L), "\\s+")[[1]]; vec <- mn %in% c("TAU", "NU", "ALPHA")
    rn <- if (vec) "" else tk[1]; v <- suppressWarnings(as.numeric(if (vec) tk else tk[-1]))
    if (anyNA(v) || length(v) > length(cn)) stop("TECH1: unreadable row in ", mn, ": ", L)
    for (j in seq_along(v)) ent[[length(ent) + 1L]] <- data.frame(num = v[j], mn = mn, row = rn, col = cn[j], stringsAsFactors = FALSE)
  }
  d <- do.call(rbind, ent); d <- d[d$num != 0, ]; d <- d[order(d$num), ]
  if (!identical(as.numeric(d$num), as.numeric(seq_len(nrow(d))))) stop("TECH1: numbers are not 1..n, each once")
  if (!all(d$mn %in% c("TAU", "LAMBDA", "BETA", "PSI"))) stop("TECH1: a free element of ", setdiff(d$mn, c("TAU", "LAMBDA", "BETA", "PSI"))[1])
  if (any(d$mn == "PSI" & d$row == d$col)) stop("TECH1: a free factor variance")
  th <- d$mn == "TAU"
  data.frame(num = d$num, kind = c(TAU = "tau", LAMBDA = "lambda", BETA = "beta", PSI = "psi")[d$mn],
             row = low(ifelse(th, sub("\\$.*", "", d$col), d$row)), col = ifelse(th, sub(".*\\$", "", d$col), d$col), stringsAsFactors = FALSE)
}
# MODEL RESULTS as printed: kind, row, col, estimate, S.E. of the free parameters. The check that the RESULTS file's
# order is TECH1's (a project rule): every saved value must round to the printed one.
printed_results <- function(lines) {
  i0 <- grep("^MODEL RESULTS\\s*$", lines); stopifnot(length(i0) == 1L)
  k <- grep("^(QUALITY OF NUMERICAL RESULTS|R-SQUARE|TECHNICAL|STANDARDIZED)", lines[(i0 + 1L):length(lines)])[1]
  num <- "(-?[0-9]*\\.[0-9]+)"; rx <- paste0("^\\s+(\\S+)\\s+", num, "\\s+", num, "\\s+", num, "\\s+", num, "\\s*$")
  sec <- ""; hl <- ""; out <- list()
  for (L in lines[(i0 + 1L):(i0 + k - 1L)]) {
    if (!nzchar(trimws(L)) || grepl("Two-Tailed|Estimate\\s+S\\.E\\.", L)) next
    h <- regmatches(L, regexec("^\\s*(\\S+)\\s+(BY|ON|WITH)\\s*$", L))[[1]]
    if (length(h) == 3L) { sec <- h[3]; hl <- h[2]; next }
    if (grepl("^\\s*Thresholds\\s*$", L)) { sec <- "THR"; next }
    if (grepl("^\\s*(Residual )?Variances\\s*$", L)) { sec <- "VAR"; next }
    d <- regmatches(L, regexec(rx, L))[[1]]
    if (length(d) != 6L || sec == "") stop("MODEL RESULTS: unrecognised line: ", L)
    v <- as.numeric(d[3:5]); if (v[3] == 999 && v[2] == 0) next                # fixed
    if (sec == "VAR") stop("MODEL RESULTS: a free variance: ", L)
    out[[length(out) + 1L]] <- data.frame(
      kind = c(THR = "tau", BY = "lambda", ON = "beta", WITH = "psi")[[sec]],
      row = if (sec == "THR") low(sub("\\$.*", "", d[2])) else if (sec == "BY") low(d[2]) else hl,
      col = if (sec == "THR") sub(".*\\$", "", d[2]) else if (sec == "BY") hl else d[2], est = v[1], se = v[2], stringsAsFactors = FALSE)
  }
  do.call(rbind, out)
}
terminated <- function(lines) grepl("THE MODEL ESTIMATION TERMINATED NORMALLY", gsub("\\s+", " ", paste(lines, collapse = " ")), fixed = TRUE)
noted <- function(lines) unique(trimws(grep("WARNING|\\*\\*\\* |COULD NOT BE COMPUTED|NOT POSITIVE DEFINITE", lines, value = TRUE)))
no_se <- function(lines) grepl("STANDARD ERRORS OF THE MODEL PARAMETER ESTIMATES COULD NOT BE COMPUTED",
                               gsub("\\s+", " ", paste(lines, collapse = " ")), fixed = TRUE)

settings_of <- function(lines, sp, model, N, tight) {
  stopifnot(kv(lines, "Estimator") == "WLSMV", kv(lines, "Parameterization") == "DELTA", as.integer(kv(lines, "Number of observations")) == N)
  cv <- num_d(kv(lines, "Convergence criterion"))
  if (tight) stopifnot(abs(cv - CONV_TIGHT) <= 1e-9 * CONV_TIGHT)
  s <- sprintf("estimator WLSMV|parameterization DELTA|convergence %g", cv)
  if (model == "esem") {
    ep <- num_d(kv(lines, "Epsilon value"))
    stopifnot(kv(lines, "Rotation") == "GEOMIN", kv(lines, "Type of rotation") == "OBLIQUE", kv(lines, "Row standardization") == "CORRELATION",
              as.integer(kv(lines, "Number of random starts")) == 30L, abs(ep - sp$eps) <= 1e-9 * sp$eps)
    # the rotation's own stopping rule, which Mplus prints: recorded, not set
    s <- sprintf("%s|rotation GEOMIN OBLIQUE|row standardization CORRELATION|epsilon %g|starts 30|rotation derivative criterion %s", s, ep,
                 kv(lines, "Derivative convergence criterion"))
  }
  s
}
rows_of <- function(lines, resfile, sp, model) {
  par <- tech1(lines, model == "esem"); n <- nrow(par); fr <- free_of(sp, model)
  key <- function(a, b) paste(pmin(a, b), pmax(a, b)); z <- par[par$kind == "psi", ]
  stopifnot(setequal(paste(par$row, par$col)[par$kind == "lambda"], paste(fr$L$item, fr$L$f)),
            setequal(paste(par$row, par$col)[par$kind == "beta"], if (sp$pred) paste(fr$B$to, fr$B$from) else character(0)),
            setequal(key(z$row, z$col), key(fr$C[, 1], fr$C[, 2])), sum(par$kind == "tau") == sp$p * (NCAT - 1L))
  res <- scan(resfile, quiet = TRUE); pf <- printed_fit(lines)
  if (length(res) < 2 * n + 3) stop("RESULTS file has ", length(res), " values for ", n, " parameters")
  tl <- res[(2 * n + 1):length(res)]
  if (!(tl[1] == pf$nfree && abs(tl[2] - pf$chi) <= 5e-4 + 1e-9 && tl[3] == pf$df)) stop("the RESULTS tail does not match the printed fit")
  est <- res[par$num]; se <- res[n + par$num]
  pr <- printed_results(lines); k2 <- function(d) paste(d$kind, ifelse(d$kind == "psi", key(d$row, d$col), paste(d$row, d$col)))
  i <- match(k2(pr), k2(par))
  if (anyNA(i) || nrow(pr) != n || anyDuplicated(i)) stop("MODEL RESULTS and TECH1 list different parameters")
  if (max(abs(est[i] - pr$est)) > 5e-4 + 1e-9 || max(abs(se[i] - pr$se)) > 5e-4 + 1e-9) stop("a saved value does not round to the printed one")
  rbind(row_of("scalar", c("npar", "df", "T3", "converged", "withheld"), "", c(tl[1], tl[3], tl[2], 1, as.integer(no_se(lines)))),
        row_of(par$kind, par$row, par$col, est))
}

g <- fits_of(a[-1], smoke = mode == "smoke")
fitting <- mode %in% c("match", "tight"); tight <- mode == "tight"
arm <- if (tight) "tight" else "default"
if (fitting) {
  out <- match_file("mplus", arm); open_match(out, g, length(a) > 1L)
  keep <- file.path(TDIR, paste0("mplus_", arm)); dir.create(keep, showWarnings = FALSE, recursive = TRUE)
} else {
  set.seed(1)
  write.table(matrix(round(rnorm(20), 3), 10, 2), file.path(work, "trivial.dat"), row.names = FALSE, col.names = FALSE, quote = FALSE)
  writeLines(c("TITLE: trivial", "DATA: FILE IS trivial.dat;", "VARIABLE: NAMES ARE u1 u2;", "ANALYSIS: TYPE = BASIC;"), file.path(work, "trivial.inp"))
  run_once("trivial.inp")
  startup <- median(vapply(1:5, function(i) run_once("trivial.inp"), 0))
  cat(sprintf("TE|time|mplus|startup|reps 5|total %9.4f\n", startup))
}
banner <- FALSE
for (i in seq_len(nrow(g))) {
  sp <- spec_of(g$label[i]); model <- g$model[i]; N <- g$N[i]; cell <- g$cell[i]
  stem <- tolower(gsub("[-_]", "", cell))
  if (!file.exists(file.path(work, paste0(stem, ".dat"))))
    write.table(as.matrix(read.csv(data_file(g$label[i], N), colClasses = "integer")), file.path(work, paste0(stem, ".dat")),
                row.names = FALSE, col.names = FALSE, quote = FALSE)
  for (np in if (fitting) 1L else c(1L, 6L)) {
    base <- sprintf("%s%s%s", stem, substr(model, 1, 1), if (fitting) "" else np)
    writeLines(input_of(stem, base, sp, model, np, tight, fitting), file.path(work, paste0(base, ".inp")))
    unlink(file.path(work, paste0(base, c(".out", ".res"))))
    rd <- function() readLines(file.path(work, paste0(base, ".out")), warn = FALSE)
    run_once(paste0(base, ".inp"))
    o <- rd()
    if (!banner) { cat(sprintf("TE|machine|%s|%s\n", trimws(o[1]), format(Sys.time(), "%Y-%m-%d %H:%M:%S"))); banner <- TRUE }
    for (w in noted(o)) cat(sprintf("TE|warning|mplus|%s|%s|%s\n", cell, model, w))
    ok <- terminated(o); refused <- grep("^\\s*\\*\\*\\* ERROR", o)
    if (fitting) for (x in c(".inp", ".out", ".res")) if (file.exists(file.path(work, paste0(base, x))))
      file.copy(file.path(work, paste0(base, x)), file.path(keep, paste0(base, x)), overwrite = TRUE)
    # a failure of this script on one fit is printed and leaves that fit out of the file; it is not non-convergence
    tryCatch({
    if (length(refused)) stop("Mplus refused the input: ", paste(trimws(o[refused[1] + 0:2]), collapse = " "))
    if (ok) cat(sprintf("TE|settings|mplus|%s|%s|processors %d|%s\n", cell, model, np, settings_of(o, sp, model, N, tight)))
    if (fitting) {
      d <- if (ok) rows_of(o, file.path(work, paste0(base, ".res")), sp, model) else row_of("scalar", "converged", "", 0)
      append_match(out, cell, model, d)
      pf <- if (ok) printed_fit(o) else list(chi = NA, df = NA, nfree = NA)
      cat(sprintf("TE|%s|mplus|%s|%s|npar %g|df %g|chi %.3f|converged %d\n", mode, cell, model, pf$nfree, pf$df, pf$chi, as.integer(ok)))
    } else {
      R <- reps_of(sp, N); t <- vapply(seq_len(R), function(r) run_once(paste0(base, ".inp")), 0); o <- rd()
      cat(sprintf("TE|time|mplus|%s|%s|PROCESSORS %d|reps %d|total %9.4f|startup (beside) %9.4f|converged %d|withheld %d|each %s\n", cell, model, np, R,
                  median(t), startup, as.integer(terminated(o)), as.integer(no_se(o)), paste(sprintf("%.3f", t), collapse = " ")))
    }
    }, error = function(e) cat(sprintf("TE|scripterror|mplus|%s|%s|%s\n", cell, model, gsub("\\s+", " ", conditionMessage(e)))))
    flush.console()
  }
}
cat(sprintf("TE|done|%s|%s\n", mode, format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
