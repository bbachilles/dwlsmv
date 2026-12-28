*! Module 7: the post-convergence polish, dwlsmv_polish() (src/mata/dwls_fit.mata).
*!
*! Spec Module 7 (adopted 2026-10-23; keeps its progress since 2026-12-21, E-014, second study);
*! @sec-polish; validation E-014 (both studies).
*! Fixture mg_E (two groups), configural and scalar, built as the front end builds them.
*!
*!   1   wiring: dwls_fit()'s theta equals ULS -> dwlsmv_minimize() -> dwlsmv_polish() -> signcanon
*!       replicated by hand, bitwise; iterations and converged are dwlsmv_minimize()'s (P6, P7). ULS
*!       is replicated unpolished, so a polished ULS would break the equality (P2).
*!   2   fixed point: polishing dwls_fit()'s theta stops by the threshold after one step (status 0).
*!   3   contraction: from theta-hat + a planted offset of 1e-7 (relative, check 6's unit), the polish
*!       returns to within 1e-10 of theta-hat (relative). 1e-10 is 10x the validation's S1 threshold,
*!       chosen after measuring (E-014: max 9.7e-12 across counts under 16.1; 1.4e-11 under 18, polish-s18b).
*!   4   the limit on the first step, 1e-5: from offsets of 1e-3 and 2e-5, status -2 and theta returned
*!       exactly as passed. From 2e-5 the steps would contract, so only the limit stops it.
*!   5   abandonment by a missing step: w = 0 makes H zero, cholsolve() returns missing; status -1
*!       and theta returned exactly as passed.
*!   6   a first step of about 3e-6, between 1e-6 and 1e-5, goes on: status 0, back to theta-hat (1e-10).
*!   7   a step that grows. The plain path of 20 steps is recorded first; the expected theta is then the
*!       iterate on it with the smallest step still to take, bitwise, and the status, the number of steps in it
*!       and that step are checked. Cases a to d: growth at the second step after a first
*!       step below 1e-6 (-3) and above it (-2), both theta as passed; at the third step after a first step below
*!       and above 1e-6 (-3).
*!   8   the cap (status 2), theta kept, configural. 7 and 8 replace s by s + m r, and m is chosen after
*!       measuring (2026-11-02; 7's cases 2026-12-21).
*!   9   the loop against a hand-written one with the same evaluator and solver, bitwise, so it
*!       tests the stopping logic and is not an independent numerical check.
*!   10  G = 1: dwls_fit is polished, as in check 1. 11 a saturated G = 1 fit stops by the threshold.
*!   12  the rule itself on scripted steps: a stub replaces dwlsmv_fdwls(), so that step k is a given number exactly
*!       and moves theta's k-th entry only. It reaches what no fit does: a tie, the limit from both sides, growth
*!       after several steps, a step that cannot be computed after progress.
*!   Not tested here: that no F comparison decides a step (a property of the code, read in review),
*!   and that an unconverged run is left unpolished (no reachable run isolates it yet).
version 16
clear all
set more off
local here `c(pwd)'
quietly do tools/build_mlib.do
adopath ++ "`here'/build"
adopath ++ "`here'/src/ado"
mata: mata mlib index

import delimited using "fixtures/data/mg_E.csv", clear varnames(1) delimiters(",")
quietly dwlsmv (F -> y1 y2 y3 y4 y5), group(g) invariance(configural) metric(unitvariance)

mata:
real scalar tp_rel(real colvector x, real colvector y)
{
    return(max(abs(x - y) :/ (1 :+ abs(y))))
}

// one case of check 7. want: the status; at: the 1-based position on the plain path of the theta to be returned;
// lo, hi: the first step must be in (lo, hi].
// Returns 1 on failure.
real scalar tp_grow(string scalar lbl, real colvector s, real colvector w, struct dwlsmv_parmap scalar par,
                    struct dwlsmv_statmap vector maps, real colvector start, real scalar want, real scalar at,
                    real scalar lo, real scalar hi)
{
    real matrix TH, H
    real colvector t1, d
    real rowvector r, pr, gg
    real scalar k, v, grew, best

    // the plain path up to the first growth: TH[., k] is an iterate, r[k] the step still to take there
    TH   = start
    r    = J(1, 0, .)
    grew = 0
    for (k = 1; k <= 20 & grew == 0; k++) {
        dwlsmv_fdwls(2, TH[., k]', s, w, par, maps, v, gg, H)
        d = cholsolve(H, -gg')
        r = r, max(abs(d) :/ (1 :+ abs(TH[., k])))
        if (k > 1) {
            if (r[k] > r[k - 1]) {
                grew = k
            }
        }
        TH = TH, TH[., k] + d
    }
    // the case must be the one it claims to be: where the growth is, and which side of 1e-6 the first step is on
    if (missing(r) | grew != at + 1 | min(r) <= 1e-11 | r[1] <= lo | r[1] > hi) {
        printf("{err}  7. %s PRECONDITION FAILED: first growth at step %f, not %f; first step %9.2e\n", lbl, grew, at + 1, r[1])
        return(1)
    }
    best = 1
    for (k = 2; k <= grew; k++) {
        if (r[k] < r[best]) {
            best = k
        }
    }
    t1 = start
    pr = dwlsmv_polish(s, w, par, maps, t1)
    if (best == at & pr[1] == want & pr[2] == at - 1 & pr[3] == r[at] & t1 == TH[., at]) {
        printf("  7. %s: status %f, keeps iterate %f, step left %9.2e (start %9.2e), bitwise\n", lbl, pr[1], at - 1, pr[3], r[1])
        return(0)
    }
    printf("{err}  7. %s FAILED: status %f, steps %f, last %9.2e, off the expected theta by %9.2e\n", lbl, pr[1], pr[2], pr[3], tp_rel(t1, TH[., at]))
    return(1)
}

real scalar tp_level(string scalar lev)
{
    struct dwlsmv_stage1 vector sts
    struct dwlsmv_statmap vector maps
    struct dwlsmv_parmap scalar par
    struct dwlsmv_fit scalar f
    real matrix K, Y
    real colvector gv, s, w, start, thu, th, t0, t1, off, r, d
    real rowvector pr, gg
    real matrix H
    real scalar G, g, N, i, fu, iu, fm, it, conv, nf, rel

    nf = 0
    K = st_matrix("e(K)")
    G = rows(K)
    gv = uniqrows(st_data(., "g"))
    sts = dwlsmv_stage1(G, 1)
    maps = dwlsmv_statmap(G, 1)
    for (g = 1; g <= G; g++) {
        Y = select(st_data(., ("y1", "y2", "y3", "y4", "y5")), st_data(., "g") :== gv[g])
        sts[g] = dwls_sample_stats(Y, K[g, .]')
        maps[g] = sts[g].map
    }
    par = dwls_identify(dwlsmv_levelgen(st_global("e(canon_configural)"), K, lev), maps, sts)
    f = dwls_fit(sts, par)
    dwlsmv_fit_stack(sts, s, w, N, maps)

    // 1 wiring
    start = J(par.npar, 1, .)
    for (i = 1; i <= par.nall; i++) {
        if (par.free[i]) start[par.fidx[i]] = par.value[i]
    }
    (void) dwlsmv_minimize(s, J(rows(s), 1, 1), par, maps, start, "d2", "nr", 300, thu, fu, iu)
    conv = dwlsmv_minimize(s, w, par, maps, thu, "d2", "nr", 300, th, fm, it)
    pr = dwlsmv_polish(s, w, par, maps, th)
    th = dwlsmv_signcanon(th, par)
    if (th == f.theta & it == f.iterations & conv == f.converged & pr[1] == 0) {
        printf("  1. %s: dwls_fit = ULS, minimize, polish (%f steps), signcanon, bitwise; iterations %f\n", lev, pr[2], it)
    }
    else {
        printf("{err}  1. %s FAILED: replication differs (status %f, iterations %f vs %f)\n", lev, pr[1], it, f.iterations)
        nf++
    }

    // 2 fixed point
    t0 = f.theta
    pr = dwlsmv_polish(s, w, par, maps, t0)
    if (pr[1] == 0 & pr[2] == 1) {
        printf("  2. %s: theta-hat is a fixed point (one step, %9.2e)\n", lev, pr[3])
    }
    else {
        printf("{err}  2. %s FAILED: status %f, steps %f, last %9.2e\n", lev, pr[1], pr[2], pr[3])
        nf++
    }

    // 3 contraction from a planted 1e-7 offset
    off = 1e-7 :* (1 :+ abs(f.theta)) :* (mod(1::rows(f.theta), 2) :* 2 :- 1)
    t1 = f.theta + off
    pr = dwlsmv_polish(s, w, par, maps, t1)
    if (pr[1] == 0 & tp_rel(t1, f.theta) <= 1e-10) {
        printf("  3. %s: 1e-7 offset contracts to %9.2e of theta-hat in %f steps\n", lev, tp_rel(t1, f.theta), pr[2])
    }
    else {
        printf("{err}  3. %s FAILED: status %f, distance %9.2e\n", lev, pr[1], tp_rel(t1, f.theta))
        nf++
    }

    // 4 abandonment: first step too large
    t1 = f.theta + 1e-3 :* (1 :+ abs(f.theta))
    t0 = t1
    pr = dwlsmv_polish(s, w, par, maps, t1)
    if (pr[1] == -2 & t1 == t0) {
        printf("  4. %s: a 1e-3 offset is abandoned (first step %9.2e), theta untouched\n", lev, pr[3])
    }
    else {
        printf("{err}  4. %s FAILED: status %f, theta changed %f\n", lev, pr[1], t1 != t0)
        nf++
    }
    t1 = f.theta + 2e-5 :* (1 :+ abs(f.theta)) :* (mod(1::rows(f.theta), 2) :* 2 :- 1)
    t0 = t1
    pr = dwlsmv_polish(s, w, par, maps, t1)
    if (pr[1] == -2 & t1 == t0 & pr[3] > 1e-5 & pr[3] < 1e-4) {
        printf("  4. %s: a first step of %9.2e is above the limit, theta untouched\n", lev, pr[3])
    }
    else {
        printf("{err}  4. %s FAILED at the limit: status %f, first step %9.2e, theta changed %f\n", lev, pr[1], pr[3], t1 != t0)
        nf++
    }

    // 5 abandonment: a missing step
    t1 = f.theta
    pr = dwlsmv_polish(s, J(rows(w), 1, 0), par, maps, t1)
    if (pr[1] == -1 & t1 == f.theta) {
        printf("  5. %s: w = 0 gives a missing step; abandoned, theta untouched\n", lev)
    }
    else {
        printf("{err}  5. %s FAILED: status %f\n", lev, pr[1])
        nf++
    }

    // 6 a first step above 1e-6 and below the limit goes on, and comes back to theta-hat
    t1 = f.theta + 3e-6 :* (1 :+ abs(f.theta)) :* (mod(1::rows(f.theta), 2) :* 2 :- 1)
    dwlsmv_fdwls(2, t1', s, w, par, maps, fm, gg, H)
    rel = max(abs(cholsolve(H, -gg')) :/ (1 :+ abs(t1)))
    pr = dwlsmv_polish(s, w, par, maps, t1)
    if (rel > 1e-6 & rel < 1e-5 & pr[1] == 0 & tp_rel(t1, f.theta) <= 1e-10) {
        printf("  6. %s: a first step of %9.2e goes on, to %9.2e of theta-hat in %f steps\n", lev, rel, tp_rel(t1, f.theta), pr[2])
    }
    else {
        printf("{err}  6. %s FAILED: first step %9.2e, status %f, distance %9.2e\n", lev, rel, pr[1], tp_rel(t1, f.theta))
        nf++
    }

    // 7 a step grows. s + m r keeps theta-hat stationary and scales
    // R by 1 + m, so the contraction rate by 1 + m; m chosen after measuring
    r = s - dwls_model(f.theta, par, maps)
    off = (1 :+ abs(f.theta)) :* (mod(1::rows(f.theta), 2) :* 2 :- 1)
    nf = nf + tp_grow(lev + " a", s + 127 :* r, w, par, maps, f.theta + 1e-7 :* off, -3, 1, 1e-7, 1e-6)
    nf = nf + tp_grow(lev + " b", s + 127 :* r, w, par, maps, f.theta + 1e-6 :* off, -2, 1, 1e-6, 1e-5)
    nf = nf + tp_grow(lev + " c", s + 60 :* r, w, par, maps, f.theta + 1e-8 :* off, -3, 2, 0, 1e-6)
    nf = nf + tp_grow(lev + " d", s + (lev == "scalar" ? 31 : 60) :* r, w, par, maps, f.theta + 3e-6 :* off, -3, 2, 1e-6, 1e-5)
    off = 1e-8 :* off

    // 8 the cap, configural only: m = 31 chosen after measuring; at scalar it grows
    if (lev == "configural") {
        t1 = f.theta + off
        t0 = t1
        pr = dwlsmv_polish(s + 31 :* r, w, par, maps, t1)
        th = t0
        for (i = 1; i <= 20; i++) {
            dwlsmv_fdwls(2, th', s + 31 :* r, w, par, maps, fm, gg, H)
            th = th + cholsolve(H, -gg')
        }
        if (pr[1] == 2 & pr[2] == 20 & t1 == th & pr[3] > 1e-11) {
            printf("  8. %s: stops at the cap of 20, theta kept, last step %9.2e\n", lev, pr[3])
        }
        else {
            printf("{err}  8. %s FAILED: status %f, steps %f, theta changed %f\n", lev, pr[1], pr[2], t1 != t0)
            nf++
        }
    }

    // 9 the loop against a hand-written one: same steps, the threshold step applied
    t1 = f.theta + off
    pr = dwlsmv_polish(s + 7 :* r, w, par, maps, t1)
    th = f.theta + off
    for (i = 1; i <= 20; i++) {
        dwlsmv_fdwls(2, th', s + 7 :* r, w, par, maps, fm, gg, H)
        d = cholsolve(H, -gg')
        rel = max(abs(d) :/ (1 :+ abs(th)))
        th = th + d
        if (rel <= 1e-11) break
    }
    if (pr[1] == 0 & pr[2] == i & pr[3] == rel & pr[3] <= 1e-11 & t1 == th) {
        printf("  9. %s: hand-written loop matches bitwise, %f steps\n", lev, i)
    }
    else {
        printf("{err}  9. %s FAILED: status %f, steps %f vs %f, last %9.2e\n", lev, pr[1], pr[2], i, pr[3])
        nf++
    }
    return(nf)
}

// 10 G = 1: dwls_fit's theta is ULS, minimize, polish, signcanon, as in check 1;
// 11 a saturated fit stops by the threshold
real scalar tp_single(string scalar canon, real rowvector K, string rowvector vars, real scalar chk)
{
    struct dwlsmv_stage1 vector sts
    struct dwlsmv_statmap vector maps
    struct dwlsmv_parmap scalar par
    struct dwlsmv_fit scalar f
    real colvector s, w, start, thu, th
    real rowvector pr
    real scalar i, N, fu, iu, fm, it, conv

    sts = dwlsmv_stage1(1, 1)
    maps = dwlsmv_statmap(1, 1)
    sts[1] = dwls_sample_stats(select(st_data(., vars), st_data(., "g") :== 1), K')
    maps[1] = sts[1].map
    par = dwls_identify(subinstr(canon, ";", char(10)), maps, sts)
    f = dwls_fit(sts, par)
    dwlsmv_fit_stack(sts, s, w, N, maps)
    start = J(par.npar, 1, .)
    for (i = 1; i <= par.nall; i++) {
        if (par.free[i]) start[par.fidx[i]] = par.value[i]
    }
    (void) dwlsmv_minimize(s, J(rows(s), 1, 1), par, maps, start, "d2", "nr", 300, thu, fu, iu)
    conv = dwlsmv_minimize(s, w, par, maps, thu, "d2", "nr", 300, th, fm, it)
    pr = dwlsmv_polish(s, w, par, maps, th)
    th = dwlsmv_signcanon(th, par)
    if (th == f.theta & pr[1] == 0 & it == f.iterations & conv == f.converged) {
        printf("  %f. G = 1: dwls_fit is polished (%f steps), bitwise\n", chk, pr[2])
        return(0)
    }
    printf("{err}  %f. G = 1 FAILED: status %f\n", chk, pr[1])
    return(1)
}
end

mata:
// theta-hat of the one-group fit, for check 13, before its stub exists
void tp_sol(string scalar canon, real rowvector K, string rowvector vars)
{
    external real colvector TPSOL
    struct dwlsmv_stage1 scalar st
    struct dwlsmv_parmap scalar par
    struct dwlsmv_fit scalar f

    st    = dwls_sample_stats(select(st_data(., vars), st_data(., "g") :== 1), K')
    par   = dwls_identify(subinstr(canon, ";", char(10)), st.map, st)
    f     = dwls_fit(st, par)
    TPSOL = f.theta
}
end

mata: st_local("nfail", strofreal(tp_level("configural") + tp_level("scalar")))
mata: TPK = st_matrix("e(K)")
quietly dwlsmv (F -> y1 y2 y3 y4 y5) if g == 1, metric(unitvariance)
mata: st_local("nfail", strofreal(`nfail' + tp_single(st_global("e(canon)"), TPK[1, .], ("y1", "y2", "y3", "y4", "y5"), 10)))
quietly dwlsmv (F -> y1 y2 y3) if g == 1, metric(unitvariance)
if e(df_T3) != 0 {
    display as error "  11 precondition FAILED: df " e(df_T3)
    local ++nfail
}
mata: st_local("nfail", strofreal(`nfail' + tp_single(st_global("e(canon)"), TPK[1, 1..3], ("y1", "y2", "y3"), 11)))

* 13 (D15b review): only a converged run is polished. dwlsmv_minimize() is a stub that returns the solution moved by
* 1e-7 and a chosen convergence flag: unconverged, theta is the stub's; converged (the control), it moves back
quietly dwlsmv (F -> y1 y2 y3 y4 y5) if g == 1, metric(unitvariance)
global TPCANON "`e(canon)'"
mata: tp_sol(st_global("TPCANON"), TPK[1, .], ("y1", "y2", "y3", "y4", "y5"))
foreach f in dwlsmv_minimize dwlsmv_fit_from dwls_fit {
    capture mata: mata drop `f'()
}
mata:
TPC = .
TPT = .
real scalar dwlsmv_minimize(real colvector s, real colvector w, struct dwlsmv_parmap scalar par,
                            struct dwlsmv_statmap vector maps, real colvector start, string scalar ev,
                            string scalar tech, real scalar maxit, real colvector theta, real scalar fm, real scalar it)
{
    external real scalar TPC
    external real colvector TPT

    theta = start :+ 1e-7
    TPT   = theta
    fm    = 1
    it    = 5
    return(TPC)
}

real scalar tp_unconv(string scalar canon, real rowvector K, string rowvector vars, real colvector sol, real scalar conv)
{
    external real scalar TPC
    external real colvector TPT
    struct dwlsmv_stage1 scalar st
    struct dwlsmv_parmap scalar par
    struct dwlsmv_fit scalar f
    real scalar ok

    TPC = conv
    st  = dwls_sample_stats(select(st_data(., vars), st_data(., "g") :== 1), K')
    par = dwls_identify(subinstr(canon, ";", char(10)), st.map, st)
    f   = dwlsmv_fit_from(st, par, sol)
    ok  = (f.converged == conv) & (conv ? max(abs(f.theta - sol)) < 1e-9 : f.theta == TPT & max(abs(f.theta - sol)) > 5e-8)
    printf((ok ? "  13. " : "{err}  13. FAILED: ") + "converged %f: theta is %s\n", conv,
           (f.theta == TPT ? "optimize()'s, unpolished" : "polished"))
    return(!ok)
}
end
capture noisily mata: st_local("nf13", strofreal(tp_unconv(st_global("TPCANON"), TPK[1, .], ("y1", "y2", "y3", "y4", "y5"), TPSOL, 0) + tp_unconv(st_global("TPCANON"), TPK[1, .], ("y1", "y2", "y3", "y4", "y5"), TPSOL, 1)))
if _rc {
    display as error "  13. FAILED: the stubbed run aborted, rc " _rc
    local nf13 1
}
local nfail = `nfail' + `nf13'
foreach f in dwlsmv_minimize dwlsmv_fit_from dwls_fit {
    capture mata: mata drop `f'()
}
mata: mata mlib index

* 12: the stub is defined last; nothing after it may call the real evaluator
capture mata: mata drop dwlsmv_fdwls()
mata:
void dwlsmv_fdwls(real scalar todo, real rowvector p, real colvector s, real colvector w,
                  struct dwlsmv_parmap scalar par, struct dwlsmv_statmap vector maps,
                  real scalar v, real rowvector g, real matrix H)
{
    real scalar k

    // the steps are s; the k-th call moves entry k, so 1 + |theta_k| is 1 and the relative step is s[k]
    k    = w[1] + 1
    w[1] = k
    v    = (rows(w) > 1 ? (k == w[2] ? . : 1) : 1)
    H    = I(cols(p))
    g    = J(1, cols(p), 0)
    g[k] = -s[k]
}

// steps: the script; want: status; n: the number of steps in the theta returned; last: the third returned entry
real scalar tp_script(string scalar lbl, real rowvector steps, real scalar want, real scalar nret, real scalar n, real scalar last)
{
    struct dwlsmv_parmap scalar par
    struct dwlsmv_statmap vector maps
    real colvector th, ex, calls
    real rowvector pr
    real scalar i

    maps  = dwlsmv_statmap(1, 1)
    th    = J(25, 1, 0)
    ex    = th
    calls = 0
    for (i = 1; i <= n; i++) {
        ex[i] = steps[i]
    }
    pr = dwlsmv_polish((steps, J(1, 25 - cols(steps), 1e-3))', calls, par, maps, th)
    if (pr[1] == want & pr[2] == nret & pr[3] == last & th == ex) {
        printf("  12. %s: status %f, %f step(s) kept\n", lbl, pr[1], n)
        return(0)
    }
    printf("{err}  12. %s FAILED: status %f, steps %f, last %9.2e, theta as expected %f\n", lbl, pr[1], pr[2], pr[3], th == ex)
    return(1)
}

// F missing at the second step although the step is finite: no step is kept
real scalar tp_missf()
{
    struct dwlsmv_parmap scalar par
    struct dwlsmv_statmap vector maps
    real colvector th
    real rowvector pr

    maps = dwlsmv_statmap(1, 1)
    th   = J(25, 1, 0)
    pr   = dwlsmv_polish((1e-7 \ 1e-8 \ J(23, 1, 1e-12)), (0 \ 2), par, maps, th)
    if (pr == (-1, 1, 1e-7) & th == J(25, 1, 0)) {
        printf("  12. F missing after progress: status -1, theta as passed\n")
        return(0)
    }
    printf("{err}  12. F missing after progress FAILED: status %f, steps %f\n", pr[1], pr[2])
    return(1)
}

real scalar tp_scripts()
{
    real scalar nf

    nf = 0
    nf = nf + tp_script("normal", (1e-6, 1e-8, 1e-11), 0, 3, 3, 1e-11)
    nf = nf + tp_script("first step just below the limit", (9.9e-6, 1e-7, 1e-12), 0, 3, 3, 1e-12)
    nf = nf + tp_script("first step just above the limit", (1.01e-5, 1e-7, 1e-12), -2, 0, 0, 1.01e-5)
    nf = nf + tp_script("a tie above 1e-6", (2e-6, 2e-6, 1e-12), -2, 0, 0, 2e-6)
    nf = nf + tp_script("a tie below 1e-6 is not growth", (2e-7, 2e-7, 1e-12), 0, 3, 3, 1e-12)
    nf = nf + tp_script("growth after four steps", (3e-6, 1e-7, 1e-8, 1e-9, 1e-10, 2e-10), -3, 4, 4, 1e-10)
    nf = nf + tp_script("growth just above 1e-11", (1e-8, 1.1e-11, 1.2e-11), -3, 1, 1, 1.1e-11)
    nf = nf + tp_script("no step at the start", (.), -1, 0, 0, .)
    nf = nf + tp_script("no step after progress", (1e-7, 1e-8, .), -1, 2, 0, 1e-8)
    nf = nf + tp_script("the cap", 1e-7 :* .7 :^ (0..19), 2, 20, 20, 1e-7 * .7 ^ 19)
    nf = nf + tp_missf()
    return(nf)
}
end
mata: st_local("nfail", strofreal(`nfail' + tp_scripts()))
adopath - "`here'/src/ado"
adopath - "`here'/build"
if `nfail' {
    display as error "test_polish: `nfail' failure(s)"
    exit 9
}
display as result "test_polish: dwls_fit polishes after convergence, theta-hat is the polish's fixed point, a 1e-7 offset contracts back, and a polish that cannot finish keeps its best iterate or leaves theta untouched"
exit 0
