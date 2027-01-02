*! dwlsmv -- D13d: EFA/ESEM timings and the scale check, Stata side (E-089)
*!
*! Executed 2026-12-22 and 23: every mode. A diagnostic, not a test: no pass/fail, and the runner ignores tools/.
*! Executed 2026-12-26 on 0.10.0: match, time and smoke, after te_part() and te_cell() were changed to give an efa() fit
*! the 0.10.0 start and no retry, as dwlsmv_m11_estimate() does. Needs 0.10.0's src/.
*!
*! MODES (from the root of a repo copy; idle machine for time, scale and mem):
*!   population  writes esem_pop.csv: each efa() block's population loadings and correlation matrix in the
*!               fitted metric (unit variance; for a predicted block, unit disturbance variance), read by
*!               tools/time_esem_check.R population BEFORE any data are written.
*!   writedata   simulates the 22 datasets (seed 20261222) and reads each back.
*!   match       one untimed fit per dataset and model: match_dwlsmv_default.csv (time_esem_common.R's format).
*!   time        median of 5 (3 at p 40, N 10,000) after one untimed warm-up, all 44 fits.
*!   smoke       as time, on E2-10 and P-30 at N 1,000.
*!   scale       as time, on the ESEM of P-30 and P-40 at both N.
*!   mem LABEL N cmd|nocmd   one fresh process for the memory check (tools/time_esem_mem.ps1 starts it): loads
*!               the library, reads the data, runs the command once (cmd) or not (nocmd), writes the marker file
*!               esem_mem.flag and sleeps, so that the caller can read the peak working set.
*!
*! Every file is in fixtures/replication/timing/ (gitignored).
*!
*! The estimator total is one timer over dwls_sample_stats(); dwls_identify() through dwls_inference() on the
*! echelon text; dwlsmv_m11_efa_rotate_mb(); dwlsmv_m11_efa_se_mb(). The last two read Stata matrices that
*! dwlsmv_m11_fit() fills, so that routine runs once, untimed. Before a fit is timed the driver's rotated
*! estimates and covariance are compared with the command's e(b) and e(V), names first.
*!
*! CHOICES the design leaves open, made before any run: item i of a block of n loads on factor ceil(i m / n);
*! the cross-loading of item i on factor g is (0, .1, -.1) at 1 + mod(i + g + shift, 3); outside items have no
*! cross-loadings; the .3 correlation of a predicted block's factors is that of its DISTURBANCES (what its rotation uses).
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16
args mode a1 a2 a3
clear all
set more off
set linesize 255

global TE_dir "fixtures/replication/timing"
capture mkdir "fixtures/replication"
capture mkdir "$TE_dir"
* mem uses the library an earlier mode built: building it would raise the process's peak in both runs and hide
* the command's own
if "`mode'" != "mem" quietly do tools/build_mlib.do
else confirm file "build/ldwlsmv.mlib"
local here `c(pwd)'
adopath ++ "`here'/build"
adopath ++ "`here'/src/ado"
mata: mata mlib index

display "TE|machine|stata `c(stata_version)' MP=`c(MP)'|processors `c(processors)'|`c(current_date)' `c(current_time)'"

mata:

struct te_pop {
    string scalar  label
    real scalar    p, q, m, nb, pred, eps
    real matrix    blk          // nb x 2, first and last item of each block
    real matrix    out          // outside factors x 2, first and last item
    real colvector main         // p x 1, each item's main factor
    real matrix    Lam, B, Psi, Phi
}

string rowvector te_labels()
{
    return(("E2-10", "E2-20", "E3-20", "E4-20", "E4-40", "O-20", "O-40", "X-20", "X-40", "P-30", "P-40"))
}

// the shift of the cross-loading pattern of block k. All 0 as designed; a block whose population rotation
// check fails gets another value HERE. P-40, blocks 1 and 2: 1 (2026-12-22, before any data; at 0 the two best
// minima were 0.18% apart in Q).
real scalar te_shift(string scalar label, real scalar k)
{
    return((label == "P-40" & k <= 2) * 1)
}

struct te_pop scalar te_popof(string scalar label)
{
    struct te_pop scalar P
    string scalar ty
    real rowvector n, nout, cr
    real matrix A
    real scalar k, i, j, f, g, a, z, v, bb, ne

    ty      = substr(label, 1, 1)
    P.label = label
    P.p     = strtoreal(substr(label, strpos(label, "-") + 1, .))
    P.m     = (ty == "E" ? strtoreal(substr(label, 2, 1)) : (label == "P-40" ? 3 : 2))
    nout    = J(1, 0, .)
    P.pred  = 0
    if (ty == "E") {
        n = P.p
    }
    else if (ty == "O") {
        n    = P.p / 2
        nout = (P.p / 4, P.p / 4)
    }
    else if (ty == "X") {
        n = (P.p / 2, P.p / 2)
    }
    else if (label == "P-30") {
        n      = (10, 10, 10)
        P.pred = 1
    }
    else if (label == "P-40") {
        n      = (13, 13, 14)
        P.pred = 1
    }
    else {
        _error(3498, "te_popof: unknown label")
    }
    if (sum(n) + sum(nout) != P.p) {
        _error(3498, "te_popof: the items do not add up")
    }
    P.nb  = cols(n)
    P.q   = P.nb * P.m + cols(nout)
    P.eps = (P.m == 2 ? .0001 : (P.m == 3 ? .001 : .01))
    P.blk = J(P.nb, 2, .)
    P.out = J(cols(nout), 2, .)
    P.Lam = J(P.p, P.q, 0)
    P.main = J(P.p, 1, .)
    cr = (0, .1, -.1)
    j  = 0
    for (k = 1; k <= P.nb; k++) {
        P.blk[k, .] = (j + 1, j + n[k])
        for (i = 1; i <= n[k]; i++) {
            f = ceil(i * P.m / n[k])
            a = floor((f - 1) * n[k] / P.m) + 1
            z = floor(f * n[k] / P.m)
            P.main[j + i] = (k - 1) * P.m + f
            for (g = 1; g <= P.m; g++) {
                P.Lam[j + i, (k - 1) * P.m + g] = (g == f ? .5 + .3 * (i - a) / (z - a) :
                                                   cr[1 + mod(i + g + te_shift(label, k), 3)])
            }
        }
        j = j + n[k]
    }
    for (k = 1; k <= cols(nout); k++) {
        P.out[k, .] = (j + 1, j + nout[k])
        for (i = 1; i <= nout[k]; i++) {
            P.main[j + i] = P.nb * P.m + k
            P.Lam[j + i, P.main[j + i]] = .5 + .3 * (i - 1) / (nout[k] - 1)
        }
        j = j + nout[k]
    }
    P.Psi = J(P.q, P.q, .3) + .7 * I(P.q)
    P.B   = J(P.q, P.q, 0)
    if (P.pred) {
        ne = 2 * P.m
        bb = (P.m == 2 ? .2 : .1)
        P.B[|ne + 1, 1 \ P.q, ne|] = J(P.m, ne, bb)
        v  = bb^2 * sum(P.Psi[|1, 1 \ ne, ne|])
        P.Psi[|ne + 1, 1 \ P.q, ne|] = J(P.m, ne, 0)
        P.Psi[|1, ne + 1 \ ne, P.q|] = J(ne, P.m, 0)
        P.Psi[|ne + 1, ne + 1 \ P.q, P.q|] = (1 - v) * (J(P.m, P.m, .3) + .7 * I(P.m))
    }
    A     = luinv(I(P.q) - P.B)
    P.Phi = A * P.Psi * A'
    if (max(abs(diagonal(P.Phi) :- 1)) > 1e-12) {
        _error(3498, "te_popof: a factor's total variance is not 1")
    }
    if (max(diagonal(P.Lam * P.Phi * P.Lam')) >= 1) {
        _error(3498, "te_popof: a communality reaches 1")
    }
    return(P)
}

string scalar te_file(string scalar label, real scalar N)
{
    return(st_global("TE_dir") + "/esem_" + label + "_N" + strofreal(N, "%12.0f") + ".csv")
}

void te_population()
{
    struct te_pop scalar P
    string rowvector lab
    real scalar c, k, i, f, g, fh, a
    real rowvector sd
    string scalar f0, fn

    lab = te_labels()
    fn  = st_global("TE_dir") + "/esem_pop.csv"
    unlink(fn)
    fh  = fopen(fn, "w")
    fput(fh, "label,block,kind,row,col,value")
    for (c = 1; c <= cols(lab); c++) {
        P = te_popof(lab[c])
        printf("TE|population|%s|largest communality %6.4f\n", lab[c], max(diagonal(P.Lam * P.Phi * P.Lam')))
        for (k = 1; k <= P.nb; k++) {
            a  = (k - 1) * P.m
            f0 = lab[c] + "," + strofreal(k) + ","
            sd = sqrt(diagonal(P.Psi))'
            fput(fh, f0 + "eps,0,0," + strofreal(P.eps, "%21.0g"))
            for (f = 1; f <= P.m; f++) {
                for (i = P.blk[k, 1]; i <= P.blk[k, 2]; i++) {
                    fput(fh, f0 + "lambda," + strofreal(i) + "," + strofreal(f) + "," +
                         strofreal(P.Lam[i, a + f] * sd[a + f], "%21.0g"))
                }
                for (g = 1; g <= P.m; g++) {
                    fput(fh, f0 + "phi," + strofreal(f) + "," + strofreal(g) + "," +
                         strofreal(P.Psi[a + f, a + g] / (sd[a + f] * sd[a + g]), "%21.0g"))
                }
            }
        }
    }
    fclose(fh)
}

real matrix te_sim(struct te_pop scalar P, real scalar N)
{
    real matrix eta, Z, Y
    real colvector tau
    real scalar c, j

    eta = rnormal(N, P.q, 0, 1) * cholesky(P.Psi)' * luinv(I(P.q) - P.B)'
    Z   = eta * P.Lam' + rnormal(N, P.p, 0, 1) :* sqrt(1 :- diagonal(P.Lam * P.Phi * P.Lam')')
    tau = invnormal((1::4) / 5)
    Y   = J(N, P.p, 0)
    for (c = 1; c <= 4; c++) {
        Y = Y + (Z :> tau[c])
    }
    for (j = 1; j <= P.p; j++) {
        if (rows(uniqrows(Y[., j])) != 5) {
            _error(3498, "te_sim: a category is empty; the design needs review")
        }
    }
    return(Y)
}

void te_writedata()
{
    string rowvector lab
    string scalar f, q
    real rowvector Ns
    real matrix Y
    real scalar c, d, j

    lab = te_labels()
    Ns  = (1000, 10000)
    q   = char(34)
    for (c = 1; c <= cols(lab); c++) {
        for (d = 1; d <= 2; d++) {
            Y = te_sim(te_popof(lab[c]), Ns[d])
            f = te_file(lab[c], Ns[d])
            stata("clear")
            st_addobs(rows(Y))
            for (j = 1; j <= cols(Y); j++) {
                (void) st_addvar("byte", "y" + strofreal(j))
            }
            st_store(., ., Y)
            stata("quietly export delimited using " + q + f + q + ", replace nolabel")
            stata("quietly import delimited using " + q + f + q + ", delimiters(" + q + "," + q +
                  ") varnames(1) clear")
            if (st_data(., .) != Y) {
                _error(3498, "timing data did not round-trip")
            }
            printf("TE|data|%s|%g x %g|written and read back\n", f, rows(Y), cols(Y))
        }
    }
}

string scalar te_fnames(real scalar a, real scalar z)
{
    string scalar s
    real scalar f

    s = ""
    for (f = a; f <= z; f++) {
        s = s + (f > a ? " " : "") + "F" + strofreal(f)
    }
    return(s)
}

string scalar te_ys(real scalar a, real scalar z)
{
    return("y" + strofreal(a) + "-y" + strofreal(z))
}

// the model in the command's surface syntax, into the caller's locals: paths, sopts (sem options), efaopt
// (the efa(), epsilon() and rstarts() options), efalist ("F1 F2 | F3 F4"), epslist, nefa
void te_syntax(string scalar label, string scalar model)
{
    struct te_pop scalar P
    string scalar paths, sopts, efaopt, efalist, epsl
    real scalar k, f, g, a, esem
    real colvector it

    P     = te_popof(label)
    esem  = (model == "esem")
    paths = sopts = efaopt = efalist = epsl = ""
    for (k = 1; k <= P.nb; k++) {
        a = (k - 1) * P.m
        if (esem) {
            paths   = paths + " (" + te_fnames(a + 1, a + P.m) + " -> " + te_ys(P.blk[k, 1], P.blk[k, 2]) + ")"
            efaopt  = efaopt + " efa(" + te_fnames(a + 1, a + P.m) + ")"
            efalist = efalist + (k > 1 ? " | " : "") + te_fnames(a + 1, a + P.m)
            epsl    = epsl + (k > 1 ? " " : "") + strofreal(P.eps)
        }
    }
    for (f = (esem ? P.nb * P.m + 1 : 1); f <= P.q; f++) {
        it    = selectindex(P.main :== f)
        paths = paths + " (F" + strofreal(f) + " -> " + te_ys(min(it), max(it)) + ")"
    }
    if (P.pred) {
        a     = 2 * P.m
        paths = paths + " (" + te_fnames(a + 1, P.q) + " <- " + te_fnames(1, a) + ")"
        // the CFA's disturbance covariances are written; efa() frees them within a block
        if (!esem) {
            for (f = a + 1; f <= P.q; f++) {
                for (g = f + 1; g <= P.q; g++) {
                    sopts = sopts + " cov(e.F" + strofreal(f) + "*e.F" + strofreal(g) + ")"
                }
            }
        }
    }
    if (esem) {
        efaopt = efaopt + " epsilon(" + strofreal(P.eps) + ") rstarts(30)"
    }
    st_local("paths",   strtrim(paths))
    st_local("sopts",   strtrim(sopts))
    st_local("efaopt",  strtrim(efaopt))
    st_local("efalist", efalist)
    st_local("epslist", epsl)
    st_local("nefa",    strofreal(esem ? P.nb : 0))
}

real scalar te_median(real colvector t)
{
    real colvector s
    real scalar n

    s = sort(t, 1)
    n = rows(s)
    return(mod(n, 2) ? s[(n + 1) / 2] : (s[n / 2] + s[n / 2 + 1]) / 2)
}

// one of the four parts. Parts 3 and 4 read the matrices dwlsmv_m11_fit() filled (TE_b, TE_V).
void te_part(real scalar k, real matrix Y, real colvector K, string scalar canon, string scalar efa,
             string scalar epsl, struct dwlsmv_stage1 scalar st, struct dwlsmv_parmap scalar par,
             struct dwlsmv_fit scalar fit, real scalar sest)
{
    real colvector sta
    if (k == 1) {
        st = dwls_sample_stats(Y, K, 0)
    }
    else if (k == 2) {
        par = dwls_identify(subinstr(canon, ";", char(10)), st.map)
        if (efa != "") {
            // as dwlsmv_m11_estimate(): the block's own start, and no retry
            sta = J(0, 1, .)
            if (dwlsmv_efa_start(st, par, canon, efa, sta)) {
                _error(3498, "te_part: no usable start")
            }
            fit = dwlsmv_fit_noretry(st, par)
        }
        else {
            fit = dwls_fit(st, par)
        }
        dwls_inference(fit)
    }
    else if (k == 3) {
        dwlsmv_m11_efa_rotate_mb("TE_b", canon, efa, epsl, "30", "TE_rb", "TE_lam", "TE_phi", "TE_info")
        // as dwlsmv.ado passes it on
        st_replacematrix("TE_info", strtoreal(strofreal(st_matrix("TE_info"), "%21.0g")))
    }
    else {
        sest = dwlsmv_m11_efa_se_mb("TE_b", "TE_V", canon, "TE_rb", "TE_lam", "TE_phi", "TE_Vr", efa, "TE_info")
    }
}

// the largest relative difference of two matrices with identical column names; names first
real scalar te_same(string scalar a, string scalar b, string scalar what)
{
    if (rows(st_matrix(a)) == 0 | rows(st_matrix(b)) == 0) {
        errprintf("te_same: %s: a matrix is absent\n", what)
        _error(3498, "te_same: nothing to compare")
    }
    if (cols(st_matrix(a)) != cols(st_matrix(b))) {
        errprintf("te_same: %s: the numbers of columns differ\n", what)
        _error(3498, "te_same: the driver and the command differ")
    }
    if (st_matrixcolstripe(a) != st_matrixcolstripe(b)) {
        errprintf("te_same: %s: the names differ\n", what)
        _error(3498, "te_same: the driver and the command differ")
    }
    if (missing(st_matrix(a)) | missing(st_matrix(b))) {
        errprintf("te_same: %s: missing values\n", what)
        _error(3498, "te_same: the driver and the command differ")
    }
    return(mreldif(st_matrix(a), st_matrix(b)))
}

// the four parts once, untimed (the warm-up), then the checks against the command. Returns the fit.
void te_once(string scalar canon, string scalar efa, string scalar epsl,
             struct dwlsmv_stage1 scalar st, struct dwlsmv_parmap scalar par,
             struct dwlsmv_fit scalar fit, real scalar sest, string scalar tag)
{
    real matrix Y, V
    real colvector K, ix
    real scalar esem, k, db, dv, withheld

    esem = (efa != "")
    Y    = *findexternal("dwlsmv_m11_Y")
    st   = *findexternal("dwlsmv_m11_st")
    K    = st.map.K
    sest = 0
    for (k = 1; k <= (esem ? 4 : 2); k++) {
        if (k == 4 & esem) {
            // the command withholds the standard errors of an unconverged or inadmissible fit before this step
            if (!fit.converged | strpos(st_local("rot_inadm"), "1")) {
                sest = 1
                continue
            }
        }
        te_part(k, Y, K, canon, efa, epsl, st, par, fit, sest)
    }
    // a CFA that did not converge is posted without e(V), as an efa() fit is
    if (!esem & !fit.converged) {
        sest = 1
    }
    // the timed unrotated fit is the one the rotation reads: its theta and e(V) against dwlsmv_m11_fit()'s
    ix = J(par.npar, 1, .)
    for (k = 1; k <= par.nall; k++) {
        if (par.free[k]) {
            ix[par.fidx[k]] = k
        }
    }
    V  = st_matrix("TE_V")[ix, ix]
    db = mreldif(fit.theta, st_matrix("TE_b")[1, ix]')
    dv = mreldif(dwlsmv_ev(fit.acov, st.N), V)
    if (missing(db) | missing(dv) | db > 1e-10 | dv > 1e-10) {
        errprintf("te_once: %s: unrotated estimates %9.2e, covariance %9.2e\n", tag, db, dv)
        _error(3498, "te_once: the unrotated fit is not the command's")
    }
    withheld = (st_global("TE_hasV") == "0")
    if ((sest != 0) != withheld) {
        _error(3498, "te_once: the driver and the command disagree on withheld SEs")
    }
    db = te_same((esem ? "TE_rb" : "TE_b"), "TE_cb", tag + " e(b)")
    dv = 0
    if (!withheld) {
        dv = te_same((esem ? "TE_Vr" : "TE_V"), "TE_cV", tag + " e(V)")
    }
    if (db > 1e-10 | dv > 1e-10) {
        errprintf("te_once: %s: e(b) %9.2e, e(V) %9.2e\n", tag, db, dv)
        _error(3498, "te_once: the driver's estimates or SEs are not the command's")
    }
    printf("TE|check|%s|driver against command, mreldif: e(b) %8.1e, e(V) %8.1e%s\n", tag, db, dv,
           (withheld ? " (SEs withheld)" : ""))
}

string scalar te_infocol(real scalar esem, real scalar j)
{
    if (!esem) {
        return("-")
    }
    return(invtokens(strofreal(st_matrix("TE_info")[., j]')))
}

void te_time(string scalar canon, string scalar efa, string scalar epsl, real scalar R, string scalar tag)
{
    struct dwlsmv_stage1 scalar st
    struct dwlsmv_parmap scalar par
    struct dwlsmv_fit    scalar fit, f0
    real matrix Y, T
    real colvector K, tc, tl
    real rowvector md
    real scalar esem, np, k, r, i, n, sest, retried
    string scalar cmd, lp

    esem = (efa != "")
    te_once(canon, efa, epsl, st, par, fit, sest, tag)
    f0      = dwlsmv_fit_noretry(st, par)
    retried = !f0.converged
    Y  = *findexternal("dwlsmv_m11_Y")
    K  = st.map.K
    np = (esem ? (sest ? 3 : 4) : 2)
    T  = J(R, 5, 0)
    for (r = 1; r <= R; r++) {
        for (k = 1; k <= 5; k++) {
            timer_clear(k)
        }
        timer_on(5)
        for (k = 1; k <= np; k++) {
            timer_on(k)
            te_part(k, Y, K, canon, efa, epsl, st, par, fit, sest)
            timer_off(k)
        }
        timer_off(5)
        for (k = 1; k <= np; k++) {
            T[r, k] = timer_value(k)[1]
        }
        T[r, 5] = timer_value(5)[1]
    }
    md = J(1, 5, 0)
    for (k = 1; k <= 5; k++) {
        md[k] = te_median(T[., k])
    }
    // a part shorter than .05 s: looped inside its timer and divided (the breakdown only; the total is untouched)
    lp = ""
    for (k = 1; k <= np; k++) {
        if (md[k] < .05) {
            n  = ceil(.05 / max((md[k], .001)))
            tl = J(R, 1, .)
            for (r = 1; r <= R; r++) {
                timer_clear(6)
                timer_on(6)
                for (i = 1; i <= n; i++) {
                    te_part(k, Y, K, canon, efa, epsl, st, par, fit, sest)
                }
                timer_off(6)
                tl[r] = timer_value(6)[1] / n
            }
            md[k] = te_median(tl)
            lp    = lp + " " + strofreal(k) + "x" + strofreal(n)
        }
    }
    // the command: one warm-up, then R timed
    cmd = "quietly " + st_global("TE_cmd")
    stata(cmd)
    tc = J(R, 1, .)
    for (r = 1; r <= R; r++) {
        timer_clear(7)
        timer_on(7)
        stata(cmd)
        timer_off(7)
        tc[r] = timer_value(7)[1]
    }
    printf("TE|time|dwlsmv|%s|npar %g|df %g|reps %g|stage1 %9.4f|unrotated %9.4f|rotation %9.4f|rotse %9.4f|total %9.4f|command %9.4f\n",
           tag, par.npar, fit.T3_df, R, md[1], md[2], md[3], md[4], md[5], te_median(tc))
    printf("TE|status|dwlsmv|%s|converged %g|iterations %g|retried %g|rot converged %s|rot minima %s|withheld %g|looped%s\n",
           tag, fit.converged, fit.iterations, retried, te_infocol(esem, 2), te_infocol(esem, 3),
           st_global("TE_hasV") == "0", lp == "" ? " none" : lp)
    printf("TE|reps|dwlsmv|%s|total %s|command %s\n", tag, invtokens(strofreal(T[., 5]', "%9.3f")),
           invtokens(strofreal(tc', "%9.3f")))
    displayflush()
}

void te_put(real scalar fh, string scalar pre, string scalar kind, string scalar a, string scalar b, real scalar x)
{
    fput(fh, pre + "," + kind + "," + a + "," + b + "," + strofreal(x, "%21.0g"))
}

string scalar te_strip(string scalar s)
{
    return(substr(s, 1, 2) == "e." ? substr(s, 3, .) : s)
}

// a command that stopped: recorded as not converged, with nothing else
void te_failed(string scalar pre)
{
    real scalar fh

    fh = fopen(st_global("TE_dir") + "/match_dwlsmv_default.csv", "a")
    te_put(fh, pre, "scalar", "converged", "", 0)
    fclose(fh)
}

void te_match(string scalar canon, string scalar efa, string scalar epsl, string scalar cell, string scalar model)
{
    struct dwlsmv_stage1 scalar st
    struct dwlsmv_parmap scalar par
    struct dwlsmv_fit    scalar fit, f0
    string matrix stp
    string rowvector pc, ic
    string scalar pre, eq, nm, tag
    real rowvector b
    real colvector g
    real matrix info
    real scalar i, k, fh, esem, sest

    tag  = cell + "|" + model
    pre  = cell + "," + model
    esem = (efa != "")
    te_once(canon, efa, epsl, st, par, fit, sest, tag)
    f0 = dwlsmv_fit_noretry(st, par)
    fh = fopen(st_global("TE_dir") + "/match_dwlsmv_default.csv", "a")
    te_put(fh, pre, "scalar", "N", "", st.N)
    te_put(fh, pre, "scalar", "npar", "", par.npar)
    te_put(fh, pre, "scalar", "df", "", fit.T3_df)
    te_put(fh, pre, "scalar", "T3", "", fit.T3)
    // Mplus's statistic uses N where ours uses N - 1 (spec 4.9)
    te_put(fh, pre, "scalar", "T3n", "", fit.shift_a * fit.T_raw * st.N / (st.N - 1) + fit.shift_b)
    te_put(fh, pre, "scalar", "converged", "", fit.converged)
    te_put(fh, pre, "scalar", "retried", "", !f0.converged)
    te_put(fh, pre, "scalar", "withheld", "", st_global("TE_hasV") == "0")
    b   = st_matrix("TE_cb")
    stp = st_matrixcolstripe("TE_cb")
    for (i = 1; i <= cols(b); i++) {
        eq = stp[i, 1]
        nm = stp[i, 2]
        if (eq == "/" | eq == "") {
            if (substr(nm, 1, 1) == "/") {
                nm = substr(nm, 2, .)
            }
            if (substr(nm, 1, 4) != "cov(" & substr(nm, 1, 4) != "var(") {
                errprintf("te_match: unknown name %s\n", nm)
                _error(3498, "te_match: an e(b) column is not understood")
            }
            pc = tokens(subinstr(substr(nm, 5, strlen(nm) - 5), ",", " "))
            te_put(fh, pre, "psi", te_strip(pc[1]), te_strip(pc[cols(pc)]), b[i])
        }
        else if (substr(eq, 1, 1) == "/") {
            te_put(fh, pre, "tau", substr(eq, 2, .), substr(nm, 4, .), b[i])
        }
        else if (substr(eq, 1, 1) == "y") {
            te_put(fh, pre, "lambda", eq, nm, b[i])
        }
        else {
            te_put(fh, pre, "beta", eq, nm, b[i])
        }
    }
    g = diagonal(st.Gamma)
    for (i = 1; i <= rows(g); i++) {
        te_put(fh, pre, "s", st.map.label[i], "", st.s[i])
        te_put(fh, pre, "w", st.map.label[i], "", 1 / g[i])
    }
    if (esem) {
        info = st_matrix("TE_info")
        ic   = ("starts", "converged", "minima", "atbest", "Q", "gpnorm", "eps", "gap")
        for (k = 1; k <= rows(info); k++) {
            for (i = 1; i <= 7; i++) {
                te_put(fh, pre, "rot", "b" + strofreal(k), ic[i], info[k, i])
            }
        }
    }
    fclose(fh)
    printf("TE|match|dwlsmv|%s|npar %g|df %g|T3 %12.6f|converged %g|retried %g|rot converged %s|rot minima %s|withheld %s\n",
           tag, par.npar, fit.T3_df, fit.T3, fit.converged, !f0.converged, te_infocol(esem, 2), te_infocol(esem, 3),
           st_global("TE_hasV") == "0" ? "yes" : "no")
    displayflush()
}

end

* one fit: the data, the command once (kept as TE_cb and TE_cV), the canonical text, and dwlsmv_m11_fit(), then
* `what' (time or match). The Mata routines set locals of this program, as they do in dwlsmv.ado.
program te_cell
    args what label N model reps
    mata: te_syntax("`label'", "`model'")
    mata: st_local("file", te_file("`label'", `N'))
    quietly import delimited using "`file'", delimiters(",") varnames(1) clear
    global TE_cmd dwlsmv `paths', metric(unitvariance) `efaopt' `sopts'
    foreach m in TE_b TE_V TE_C TE_bnd TE_rb TE_Vr TE_info TE_cb TE_cV {
        capture matrix drop `m'
    }
    display "TE|command|`label'_N`N'|`model'|$TE_cmd"
    capture noisily quietly $TE_cmd
    if _rc {
        * recorded, and the next cell goes on: an abort is a result here (the scale check's S1)
        display "TE|error|dwlsmv|`label'_N`N'|`model'|the command stopped, rc " _rc
        if "`what'" == "match" mata: te_failed("`label'_N`N',`model'")
        exit
    }
    matrix TE_cb = e(b)
    local emats : e(matrices)
    global TE_hasV = (`: list posof "V" in emats' > 0)
    if $TE_hasV matrix TE_cV = e(V)
    local ecanon `"`e(canon)'"'
    if `nefa' {
        * the settings as the command records them, not as typed
        tempname R C
        matrix `R' = e(rot)
        matrix `C' = e(crit)
        if rowsof(`R') != `nefa' | rowsof(`C') != `nefa' | missing(colnumb(`R', "starts")) | missing(colnumb(`C', "epsilon")) {
            display as error "te_cell: e(rot) or e(crit) does not have the expected rows and columns"
            exit 3498
        }
        forvalues k = 1/`nefa' {
            local es : word `k' of `epslist'
            if `R'[`k', colnumb(`R', "starts")] != 30 | reldif(`C'[`k', colnumb(`C', "epsilon")], `es') > 1e-12 ///
                | "`e(criterion_b`k')'" != "geomin" | "`e(rotation_b`k')'" != "oblique" | "`e(crit_input_b`k')'" != "raw" {
                display as error "te_cell: a rotation setting of block b`k' is not the design's"
                exit 3498
            }
        }
    }
    _dwlsmv_translate , paths(`paths') semopts(`sopts') metric(unitvariance) efa(`efalist')
    local canon    `"`r(canon)'"'
    local ind      `r(ind)'
    local semnames `r(semnames)'
    if `nefa' mata: st_local("canon", dwlsmv_m11_efa_canon(`"`canon'"', `"`efalist'"'))
    if `"`canon'"' == "" | `"`canon'"' != `"`ecanon'"' {
        display as error "te_cell: the canonical text is not the command's"
        exit 3498
    }
    tempvar touse
    quietly generate byte `touse' = 1
    mata: dwlsmv_m11_stage1("`touse'", "`ind'", 0)
    mata: dwlsmv_m11_fit(`"`canon'"', "`ind'", "`semnames'", "TE_b", "TE_V", "TE_C", "TE_bnd", "unitvariance", 0, `"`efalist'"')
    if "`what'" == "time" mata: te_time(`"`canon'"', `"`efalist'"', "`epslist'", `reps', "`label'_N`N'|`model'")
    else mata: te_match(`"`canon'"', `"`efalist'"', "`epslist'", "`label'_N`N'", "`model'")
    mata: dwlsmv_m11_clear()
end

mata: st_local("labels", invtokens(te_labels()))

if "`mode'" == "population" {
    mata: te_population()
}
else if "`mode'" == "writedata" {
    set seed 20261222
    mata: te_writedata()
}
else if "`mode'" == "match" {
    mata: unlink(st_global("TE_dir") + "/match_dwlsmv_default.csv")
    mata: te_fh = fopen(st_global("TE_dir") + "/match_dwlsmv_default.csv", "w")
    mata: fput(te_fh, "cell,model,kind,row,col,value")
    mata: fclose(te_fh)
    foreach l of local labels {
        foreach n in 1000 10000 {
            foreach mod in esem cfa {
                te_cell match `l' `n' `mod'
            }
        }
    }
}
else if inlist("`mode'", "time", "smoke", "scale") {
    if "`mode'" == "smoke" local labels E2-10 P-30
    if "`mode'" == "scale" local labels P-30 P-40
    foreach l of local labels {
        foreach n in 1000 10000 {
            if "`mode'" == "smoke" & `n' > 1000 continue
            local reps = cond(strpos("`l'", "-40") > 0 & `n' == 10000, 3, 5)
            foreach mod in esem cfa {
                if "`mode'" == "scale" & "`mod'" == "cfa" continue
                te_cell time `l' `n' `mod' `reps'
            }
        }
    }
}
else if "`mode'" == "mem" {
    if !inlist("`a3'", "cmd", "nocmd") {
        display as error "mem needs LABEL N cmd|nocmd"
        exit 198
    }
    mata: te_syntax("`a1'", "esem")
    mata: st_local("file", te_file("`a1'", `a2'))
    quietly import delimited using "`file'", delimiters(",") varnames(1) clear
    if "`a3'" == "cmd" {
        timer clear 1
        timer on 1
        quietly dwlsmv `paths', metric(unitvariance) `efaopt' `sopts'
        timer off 1
        quietly timer list 1
        display "TE|mem|`a1'_N`a2'|cmd|seconds " %9.3f r(t1) "|converged " e(converged)
    }
    else display "TE|mem|`a1'_N`a2'|nocmd"
    * the caller reads this process's peak working set while it sleeps
    file open fl using "$TE_dir/esem_mem.flag", write text replace
    file write fl "ready" _n
    file close fl
    sleep 20000
}
else {
    display as error "mode must be population, writedata, match, time, smoke, scale or mem"
    exit 198
}
display "TE|done|`mode'|`c(current_date)' `c(current_time)'"
