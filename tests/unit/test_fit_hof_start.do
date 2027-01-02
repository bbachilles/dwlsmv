*! Module 7: the start of a one-item outside factor's paths, dwlsmv_hof_start(), its covariances dwlsmv_hof_c(),
*! and the effect on the fit.
*!
*! Rewritten for the data-based signs of 0.11.0 and executed under StataMP 18 on 2026-12-29; the version for the
*! fixed 0.7 ran through 0.10.0.
*!
*! WHAT. A factor G with exactly one lambda row and two or more free paths out, and a free psi or a free loading,
*! gets its paths started at 0.7 with the sign of c_k, y0's covariance with F_k as read off Stage 1's
*! correlations (spec Module 7; E-135). WHY: @sec-so-hof SO7, hof-start-sign.qmd HS1-HS8.
*!
*! Checks.
*!  1. c_k on Case H against R (E-135, hof_ref.R, written before the Mata code, own Stage 1), both
*!     metrics, with no item, y13, y1 and y13, and y4 y8 y9 reversed. Bound 1e-6, chosen before running.
*!  2. The rule on Case H, G declared first and last, both metrics: four rows, the signs of 1, nothing else moved.
*!  3. Negative controls, 0 rows and nothing moved: two items on G; no item on G; psi and loading both fixed (a
*!     known reliability); three items (Case E); one path out (table edited by hand).
*!  4. Constructed Stage 1 results whose y0 correlations are exactly Lambda c, so c is known: recovered (1e-12);
*!     a free residual covariance with y0 leaves the item out, on either side; a negative loading of y0 flips c;
*!     linearly dependent columns give the column sums; all-zero correlations give +0.7.
*!  5. Two such factors on the same factors: +0.7 for all eight paths (psi free), nothing moved (psi fixed);
*!     sharing one factor only: signed.
*!  6. Groups (tables doubled by hand): each group its own signs; a tied path the N-weighted sign, both ways; a
*!     group with both fixed is left alone; psi and loading both free (a later group under unit variance) fires;
*!     a wrong number of Stage 1 results is rc 3498.
*!  7. (hs_h8, added after the review of 2026-12-29) Loadings read from the row's own group; a negative marker; two fixed
*!     loadings; a fixed residual covariance; a covariate's slopes; an itemless factor; one free path beside fixed ones; a
*!     three-item factor beside G; exactly two shared factors; sharing with all free; sharing judged by group.
*!  8. The fit on Case H: as is and with y13 reversed, both orders, metric V and U: the fit converges, ULS from this
*!     start takes at most 100 iterations (chosen after measuring 8 with the 0.7 start; the cap is 300), fmin agrees over the V runs of
*!     one coding to 1e-12 and over codings and metrics to 1e-9 relative (reversing an item changes no
*!     correlation's size), theta over processor counts to 1e-8.
*!
*! Mutants to run: drop the call in dwlsmv_fit_start() (8); in dwlsmv_hof_start() drop the sign, the N weight, the
*! shared-factors block, the kind-2 skip; in dwlsmv_hof_c() drop the marker step, the residual-covariance exclusion
*! (each side), the rank test, the sign of lam0, the group filter; in dwlsmv_hof_shape() each condition.
*!
*! Return codes: pass 0; failure 9 after the failures are printed; no skips.
*! Error paths do not arise here (an abort inside a Mata function reaches the
*! caller's capture noisily, which reports the rc and counts one failure).
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16
clear all
set more off
set linesize 255

local srcs : dir "src/mata" files "*.mata"
local srcs : list clean srcs
local types dwlsmv_types.mata
local srcs : list srcs - types
local load src/mata/dwlsmv_types.mata
foreach f of local srcs {
    local load `load' src/mata/`f'
}
foreach f of local load {
    quietly do "`f'"
}

import delimited using "fixtures/data/case_H.csv", clear varnames(1) delimiters(",")
mata: YH = st_data(., .)

mata:

// Four first-order factors F1..F4 (items y1..y12, three each, loading on G),
// and G, in the stated declaration order. fmet: "V" (item marker on each F_k,
// psi_k free) or "U" (all loadings free, unitvariance). gkind:
//   "V1" one item y13 on G, metric marker G y13, psi_GG free   (MD, metric V)
//   "V2" two items y13, y14 on G, marker on y13, psi_GG free   (control a)
//   "N"  no item on G, metric unitvariance G                   (control b)
//   "U1" one item y13 on G, free, metric unitvariance G         (MD, metric U)
string scalar hs_canon(real scalar gfirst, string scalar fmet, string scalar gkind)
{
    string scalar L, fl, f
    real scalar k, j, y, nitems

    nitems = 12
    if (gkind == "V1" | gkind == "U1") {
        nitems = 13
    }
    if (gkind == "V2") {
        nitems = 14
    }
    fl = " F1 F2 F3 F4"
    if (gfirst) {
        fl = " G" + fl
    }
    else {
        fl = fl + " G"
    }
    L = "factor" + fl + char(10) + "ind"
    for (y = 1; y <= nitems; y++) {
        L = L + " y" + strofreal(y)
    }
    L = L + char(10)
    y = 0
    for (k = 1; k <= 4; k++) {
        f = "F" + strofreal(k)
        for (j = 1; j <= 3; j++) {
            y++
            if (fmet == "V" & j == 1) {
                L = L + "metric marker " + f + " y" + strofreal(y) + char(10)
            }
            else {
                L = L + "lambda " + f + " y" + strofreal(y) + " free" + char(10)
            }
        }
        if (fmet == "V") {
            L = L + "psi " + f + " " + f + " free" + char(10)
        }
        else {
            L = L + "metric unitvariance " + f + char(10)
        }
        L = L + "beta " + f + " G free" + char(10)
    }
    if (gkind == "V1") {
        L = L + "metric marker G y13" + char(10) + "psi G G free" + char(10)
    }
    else if (gkind == "V2") {
        L = L + "metric marker G y13" + char(10) + "lambda G y14 free" + char(10)
        L = L + "psi G G free" + char(10)
    }
    else if (gkind == "U1") {
        L = L + "lambda G y13 free" + char(10) + "metric unitvariance G" + char(10)
    }
    else {
        L = L + "metric unitvariance G" + char(10)
    }
    return(L)
}

// Case E (6 items, 3 categories), marker metric: F1 = y1..y3, F2 = y4..y6,
// beta F2 F1 free.
string scalar hs_caseE()
{
    string scalar L

    L = "factor F1 F2" + char(10) + "ind y1 y2 y3 y4 y5 y6" + char(10)
    L = L + "metric marker F1 y1" + char(10) + "lambda F1 y2 free" + char(10)
    L = L + "lambda F1 y3 free" + char(10)
    L = L + "metric marker F2 y4" + char(10) + "lambda F2 y5 free" + char(10)
    L = L + "lambda F2 y6 free" + char(10)
    L = L + "psi F1 F1 free" + char(10) + "psi F2 F2 free" + char(10)
    return(L + "beta F2 F1 free" + char(10))
}

// theta start as dwlsmv_fit_uls() builds it, from par.value.
real colvector hs_start(struct dwlsmv_parmap scalar par)
{
    real colvector start
    real scalar i

    start = J(par.npar, 1, .)
    for (i = 1; i <= par.nall; i++) {
        if (par.free[i]) {
            start[par.fidx[i]] = par.value[i]
        }
    }
    return(start)
}

// Table-level case. expect = the theta positions that must become vals (0.7 if omitted; empty
// for a negative control); every other entry must equal its pre-call value.
// Returns the number of failed assertions.
real scalar hs_table(string scalar tag, struct dwlsmv_stage1 vector sts, struct dwlsmv_parmap scalar par,
                     real colvector expect, | real colvector vals)
{
    real colvector start, before, want
    real scalar nfail, ret, i

    start  = hs_start(par)
    before = start
    want   = before
    for (i = 1; i <= rows(expect); i++) {
        want[expect[i]] = (args() >= 5 ? vals[i] : 0.7)
    }
    ret   = dwlsmv_hof_start(sts, par, start)
    nfail = 0
    if (ret != rows(expect)) {
        printf("{err}  %s: helper returned %f, expected %f\n", tag, ret, rows(expect))
        nfail++
    }
    if (any(start :!= want)) {
        printf("{err}  %s: start differs from the expected start in %f entries\n",
               tag, sum(start :!= want))
        nfail++
    }
    printf("{txt}  %s: returned %f, %f starts changed\n", tag, ret,
           sum(start :!= before))
    return(nfail)
}

// theta positions of the free betas whose col is the factor index gcol.
real colvector hs_betas_out(struct dwlsmv_parmap scalar par, real scalar gcol)
{
    real colvector out
    real scalar i

    out = J(0, 1, .)
    for (i = 1; i <= par.nall; i++) {
        if (par.ptype[i] == 3 & par.free[i] & par.col[i] == gcol) {
            out = out \ par.fidx[i]
        }
    }
    return(out)
}

// Case H with the items in rev reversed (0..3 -> 3..0).
struct dwlsmv_stage1 scalar hs_stH(real rowvector rev)
{
    external real matrix YH
    real matrix Y
    real scalar j

    Y = YH
    for (j = 1; j <= cols(rev); j++) {
        Y[., rev[j]] = 3 :- Y[., rev[j]]
    }
    return(dwls_sample_stats(Y, J(cols(Y), 1, 4)))
}

// A constructed Stage 1 result: p items with K categories, correlations R, N = n. Only what the rule reads is
// meaningful; nothing is fitted from it.
struct dwlsmv_stage1 scalar hs_syn(real matrix R, real scalar K, real scalar n)
{
    struct dwlsmv_stage1 scalar st
    real scalar i

    st.map = dwlsmv_statmap_build(J(rows(R), 1, K))
    st.s   = J(st.map.D, 1, 0)
    st.N   = n
    for (i = 1; i <= st.map.D; i++) {
        if (st.map.stat_type[i] == 2) {
            st.s[i] = R[st.map.var_i[i], st.map.var_j[i]]
        }
    }
    return(st)
}

real matrix hs_flat(real scalar p, real scalar r)
{
    return(J(p, p, r) + (1 - r) * I(p))
}

struct dwlsmv_parmap scalar hs_par(string scalar canon, real scalar p, real scalar K)
{
    return(dwls_identify(canon, dwlsmv_statmap_build(J(p, 1, K))))
}

// 1. c_k against R, G last (E-135)
real scalar hs_c1(string scalar tag, string scalar fmet, real rowvector rev, real colvector want)
{
    struct dwlsmv_stage1 scalar st
    struct dwlsmv_parmap scalar par
    real colvector c

    st  = hs_stH(rev)
    par = dwls_identify(hs_canon(0, fmet, fmet + "1"), st.map)
    c   = dwlsmv_hof_c(st, par, 1, 5, 13, 5)
    printf("{txt}  %s: largest difference from R %9.2e\n", tag, max(abs(c - (want \ 0))))
    if (missing(c) | max(abs(c - (want \ 0))) > 1e-6) {
        printf("{err}  %s: c_k differs from R\n", tag)
        return(1)
    }
    return(0)
}

real scalar hs_h1()
{
    real scalar n
    real colvector v, u

    v = (0.4156077539 \ 0.3795247670 \ 0.2828227716 \ 0.4020169145)
    u = (0.4725891153 \ 0.4451268199 \ 0.3318801694 \ 0.4536893762)
    n = hs_c1("h1 V", "V", J(1, 0, .), v)
    n = n + hs_c1("h1 V, y13", "V", 13, -v)
    n = n + hs_c1("h1 V, y1 y13", "V", (1, 13), (v[1] \ -v[2] \ -v[3] \ -v[4]))
    n = n + hs_c1("h1 V, y4 y8 y9", "V", (4, 8, 9), (v[1] \ -v[2] \ v[3] \ v[4]))
    n = n + hs_c1("h1 U", "U", J(1, 0, .), u)
    n = n + hs_c1("h1 U, y13", "U", 13, -u)
    n = n + hs_c1("h1 U, y1 y13", "U", (1, 13), (-0.1237909500 \ -u[2] \ -u[3] \ -u[4]))
    n = n + hs_c1("h1 U, y4 y8 y9", "U", (4, 8, 9), (u[1] \ 0.1103935414 \ -0.0699173237 \ u[4]))
    return(n)
}

// 2. the rule on Case H; sgn in F1..F4's order, which is the beta rows' order in both declaration orders
real scalar hs_md(string scalar tag, string scalar fmet, real scalar gfirst, real rowvector rev, real colvector sgn)
{
    struct dwlsmv_stage1 scalar st
    struct dwlsmv_parmap scalar par
    real colvector e

    st  = hs_stH(rev)
    par = dwls_identify(hs_canon(gfirst, fmet, fmet + "1"), st.map)
    e   = hs_betas_out(par, (gfirst ? 1 : 5))
    if (rows(e) != 4) {
        printf("{err}  %s: %f free betas out of G, expected 4 (table not as built)\n", tag, rows(e))
        return(1)
    }
    return(hs_table(tag, st, par, e, 0.7 * sgn))
}

real scalar hs_h2()
{
    real scalar n, o

    n = 0
    for (o = 0; o <= 1; o++) {
        n = n + hs_md("h2 V", "V", o, J(1, 0, .), (1 \ 1 \ 1 \ 1))
        n = n + hs_md("h2 V, y13", "V", o, 13, (-1 \ -1 \ -1 \ -1))
        n = n + hs_md("h2 V, y1 y13", "V", o, (1, 13), (1 \ -1 \ -1 \ -1))
        n = n + hs_md("h2 U, y13", "U", o, 13, (-1 \ -1 \ -1 \ -1))
        n = n + hs_md("h2 U, y4 y8 y9", "U", o, (4, 8, 9), (1 \ 1 \ -1 \ 1))
    }
    return(n)
}

// 3. negative controls. Every correlation is -.05, so a rule that fired would be seen
real scalar hs_neg(string scalar tag, real scalar p, string scalar canon, real scalar K)
{
    return(hs_table(tag, hs_syn(hs_flat(p, -.05), K, 1000), hs_par(canon, p, K), J(0, 1, .)))
}

real scalar hs_h3()
{
    real scalar n
    string scalar both

    n = hs_neg("h3 two items on G", 14, hs_canon(0, "V", "V2"), 4)
    n = n + hs_neg("h3 no item on G", 12, hs_canon(0, "V", "N"), 4)
    both = subinstr(hs_canon(0, "V", "V1"), "psi G G free", "psi G G fixed 0.8")
    if (strpos(both, "psi G G fixed 0.8") == 0) {
        printf("{err}  h3: the text for a known reliability was not built\n")
        n++
    }
    n = n + hs_neg("h3 psi and loading fixed", 13, both, 4)
    n = n + hs_neg("h3 Case E marker metric", 6, hs_caseE(), 3)
    return(n)
}

real scalar hs_h4()
{
    // one lambda row, free psi, ONE outgoing beta: Case E with F1's lambda rows for items 2 and 3 moved to column
    // F2 (table surgery on a copy; the model is deficient and is never fitted or identified).
    struct dwlsmv_parmap scalar par
    real scalar i, nlam, nbeta, npsi, nfail

    par  = hs_par(hs_caseE(), 6, 3)
    nlam = nbeta = npsi = nfail = 0
    for (i = 1; i <= par.nall; i++) {
        if (par.ptype[i] == 1 & par.col[i] == 1 & (par.row[i] == 2 | par.row[i] == 3)) {
            par.col[i] = 2
        }
        nlam  = nlam  + (par.ptype[i] == 1 & par.col[i] == 1)
        nbeta = nbeta + (par.ptype[i] == 3 & par.free[i] & par.col[i] == 1)
        npsi  = npsi  + (par.ptype[i] == 2 & par.free[i] & par.row[i] == 1 & par.col[i] == 1)
    }
    if (nlam != 1 | nbeta != 1 | npsi != 1) {
        printf("{err}  h4: surgery left %f lambda rows, %f free betas, %f free psi on F1; expected 1, 1, 1\n",
               nlam, nbeta, npsi)
        nfail++
    }
    return(nfail + hs_table("h4 one lambda, one beta (edited table)", hs_syn(hs_flat(6, -.05), 3, 1000), par, J(0, 1, .)))
}

// 4. constructed correlations. MD, V, G last; F1..F4 on y1-y12 in threes, y13 on G (col 5)
real matrix hs_Lam(struct dwlsmv_parmap scalar par)
{
    real matrix L
    real scalar i

    L = J(13, 5, 0)
    for (i = 1; i <= par.nall; i++) {
        if (par.ptype[i] == 1) {
            L[par.row[i], par.col[i]] = par.value[i]
        }
    }
    return(L)
}

// all correlations .2, but y13's with the others: r
real matrix hs_R0(real colvector r)
{
    real matrix R

    R = hs_flat(13, .2)
    R[|1, 13 \ 12, 13|] = r
    R[|13, 1 \ 13, 12|] = r'
    return(R)
}

real scalar hs_near(string scalar tag, real colvector c, real colvector want, real scalar tol)
{
    if (missing(c) | rows(c) != rows(want)) {
        printf("{err}  %s: missing or misshapen\n", tag)
        return(1)
    }
    printf("{txt}  %s: largest difference %9.2e\n", tag, max(abs(c - want)))
    if (max(abs(c - want)) > tol) {
        printf("{err}  %s: not as constructed\n", tag)
        return(1)
    }
    return(0)
}

real scalar hs_h5()
{
    struct dwlsmv_parmap scalar par, q
    struct dwlsmv_stage1 scalar st
    real matrix L
    real colvector c0, r, want
    real scalar n, i, k

    par = hs_par(hs_canon(0, "V", "V1"), 13, 4)
    L   = hs_Lam(par)
    c0  = (.3 \ -.2 \ .1 \ -.4 \ 0)
    r   = L[|1, 1 \ 12, 4|] * c0[|1 \ 4|]
    n   = hs_near("h5 c recovered", dwlsmv_hof_c(hs_syn(hs_R0(r), 4, 1000), par, 1, 5, 13, 5), c0, 1e-12)

    // y1 and y2 get a far-off correlation, and a free residual covariance with y13, one on each side
    r[1] = -.9
    r[2] = -.9
    st   = hs_syn(hs_R0(r), 4, 1000)
    n    = n + (max(abs(dwlsmv_hof_c(st, par, 1, 5, 13, 5) - c0)) < .1)      // premise: they matter while in
    q       = par
    q.nall  = par.nall + 2
    q.name  = par.name  \ "rescov1" \ "rescov2"
    q.ptype = par.ptype \ 10 \ 10
    q.row   = par.row   \ 13 \ 2
    q.col   = par.col   \ 1 \ 13
    q.free  = par.free  \ 1 \ 1
    q.value = par.value \ 0 \ 0
    q.fidx  = par.fidx  \ par.npar + 1 \ par.npar + 2
    q.grp   = par.grp   \ 1 \ 1
    q.npar  = par.npar + 2
    n = n + hs_near("h5 residual covariances", dwlsmv_hof_c(st, q, 1, 5, 13, 5), c0, 1e-12)

    // y13's loading negative
    r = L[|1, 1 \ 12, 4|] * c0[|1 \ 4|]
    q = par
    k = 0
    for (i = 1; i <= q.nall; i++) {
        if (q.ptype[i] == 1 & q.col[i] == 5) {
            q.value[i] = -1
            k++
        }
    }
    n = n + (k != 1) + hs_near("h5 negative loading", dwlsmv_hof_c(hs_syn(hs_R0(r), 4, 1000), q, 1, 5, 13, 5), -c0, 1e-12)

    // F2's rows moved onto F1's items with the same values: dependent columns, so the sums
    q = par
    for (i = 1; i <= q.nall; i++) {
        if (q.ptype[i] == 1 & q.col[i] == 2) {
            q.row[i] = q.row[i] - 3
        }
        if (q.ptype[i] == 1 & q.col[i] <= 2 & q.free[i]) {
            q.value[i] = .7
        }
    }
    L    = hs_Lam(q)
    want = L[|1, 1 \ 12, 4|]' * r \ 0
    n    = n + (max(abs(L[., 1] - L[., 2])) != 0)
    n    = n + hs_near("h5 dependent columns", dwlsmv_hof_c(hs_syn(hs_R0(r), 4, 1000), q, 1, 5, 13, 5), want, 1e-12)

    // an exact 0 keeps +0.7
    return(n + hs_table("h5 all zero", hs_syn(hs_R0(J(12, 1, 0)), 4, 1000), par, hs_betas_out(par, 5)))
}

// 5. a second one-item factor H on y14, on the same four factors
string scalar hs_two(string scalar fmet)
{
    string scalar L
    real scalar k

    L = hs_canon(0, fmet, fmet + "1")
    L = subinstr(subinstr(L, "F4 G" + char(10), "F4 G H" + char(10), 1), " y13" + char(10), " y13 y14" + char(10), 1)
    for (k = 1; k <= 4; k++) {
        L = L + "beta F" + strofreal(k) + " H free" + char(10)
    }
    if (fmet == "V") {
        L = L + "metric marker H y14" + char(10) + "psi H H free" + char(10)
    }
    else {
        L = L + "lambda H y14 free" + char(10) + "metric unitvariance H" + char(10)
    }
    return(L + "psi H G free" + char(10))
}

// fidx 1..npar again after rows were fixed by hand (no ties in the tables used here)
struct dwlsmv_parmap scalar hs_renum(struct dwlsmv_parmap scalar par)
{
    struct dwlsmv_parmap scalar q
    real scalar i, k

    q = par
    k = 0
    for (i = 1; i <= q.nall; i++) {
        q.fidx[i] = 0
        if (q.free[i]) {
            k++
            q.fidx[i] = k
        }
    }
    q.npar = k
    return(q)
}

real scalar hs_h6()
{
    struct dwlsmv_parmap scalar par
    struct dwlsmv_stage1 scalar st
    real matrix R
    real scalar n, i, k

    // negative correlations of y13 and y14 with the rest: a signed start would show
    R = hs_flat(14, .2)
    R[|1, 13 \ 12, 14|] = J(12, 2, -.2)
    R[|13, 1 \ 14, 12|] = J(2, 12, -.2)
    st  = hs_syn(R, 4, 1000)
    par = hs_par(hs_two("U"), 14, 4)
    n   = hs_table("h6 two factors, U", st, par, J(0, 1, .))
    par = hs_par(hs_two("V"), 14, 4)
    n   = n + hs_table("h6 two factors, V", st, par, hs_betas_out(par, 5) \ hs_betas_out(par, 6))
    // G keeps F1, F2 and H keeps F2, F3 (paths fixed at 0 by hand; not identified again): one shared factor
    k = 0
    for (i = 1; i <= par.nall; i++) {
        if (par.ptype[i] == 3 & ((par.col[i] == 5 & par.row[i] > 2) | (par.col[i] == 6 & (par.row[i] == 1 | par.row[i] == 4)))) {
            par.free[i] = 0
            k++
        }
    }
    if (k != 4) {
        printf("{err}  h6: %f paths fixed, expected 4\n", k)
        n++
    }
    par = hs_renum(par)
    return(n + hs_table("h6 one factor shared", st, par, hs_betas_out(par, 5) \ hs_betas_out(par, 6), J(4, 1, -0.7)))
}

// 6. two groups: the MD, V table twice. tie = 1: the paths are one theta element in both groups
struct dwlsmv_parmap scalar hs_dbl(struct dwlsmv_parmap scalar par, real scalar tie)
{
    struct dwlsmv_parmap scalar q
    real scalar i

    q       = par
    q.nall  = 2 * par.nall
    q.npar  = 2 * par.npar
    q.name  = par.name  \ par.name
    q.ptype = par.ptype \ par.ptype
    q.row   = par.row   \ par.row
    q.col   = par.col   \ par.col
    q.free  = par.free  \ par.free
    q.value = par.value \ par.value
    q.fidx  = par.fidx  \ (par.fidx + par.npar * par.free)
    q.grp   = par.grp   \ J(par.nall, 1, 2)
    if (tie) {
        for (i = 1; i <= par.nall; i++) {
            if (par.ptype[i] == 3 & par.free[i]) {
                q.fidx[par.nall + i] = par.fidx[i]
            }
        }
    }
    return(q)
}

// start of the doubled table: theta elements no row points at (after a tie) are set to 0 in both copies
real scalar hs_grp(string scalar tag, struct dwlsmv_stage1 vector sts, struct dwlsmv_parmap scalar q,
                   real colvector pos, real colvector vals, real scalar nrow)
{
    real colvector start, want
    real scalar ret, i

    start = J(q.npar, 1, 0)
    for (i = 1; i <= q.nall; i++) {
        if (q.free[i]) {
            start[q.fidx[i]] = q.value[i]
        }
    }
    want = start
    for (i = 1; i <= rows(pos); i++) {
        want[pos[i]] = vals[i]
    }
    ret = dwlsmv_hof_start(sts, q, start)
    printf("{txt}  %s: returned %f\n", tag, ret)
    if (ret != nrow | start != want) {
        printf("{err}  %s: returned %f (expected %f), %f entries differ\n", tag, ret, nrow, sum(start :!= want))
        return(1)
    }
    return(0)
}

real scalar hs_h7()
{
    struct dwlsmv_parmap scalar par, q
    struct dwlsmv_stage1 vector sts
    real matrix L
    real colvector e, c1, c2, r1, r2
    real scalar n, i, k

    par = hs_par(hs_canon(0, "V", "V1"), 13, 4)
    e   = hs_betas_out(par, 5)
    L   = hs_Lam(par)
    L   = L[|1, 1 \ 12, 4|]
    c1  = (.3 \ -.3 \  .1 \  .2)
    c2  = (-.4 \ .4 \ .1 \ -.2)
    r1  = L * c1
    r2  = L * c2
    sts = dwlsmv_stage1(2, 1)
    // 500 and 300: 500 (.3) + 300 (-.4) > 0, though .3 - .4 < 0; the fourth: 500 (.2) + 300 (-.2) > 0
    sts[1] = hs_syn(hs_R0(r1), 4, 500)
    sts[2] = hs_syn(hs_R0(r2), 4, 300)
    q = hs_dbl(par, 0)
    n = hs_grp("h7 untied", sts, q, e \ (e :+ par.npar), 0.7 * (1 \ -1 \ 1 \ 1 \ -1 \ 1 \ 1 \ -1), 8)
    q = hs_dbl(par, 1)
    n = n + hs_grp("h7 tied, 500 and 300", sts, q, e, 0.7 * (1 \ -1 \ 1 \ 1), 8)
    sts[1].N = 300
    sts[2].N = 500
    n = n + hs_grp("h7 tied, 300 and 500", sts, q, e, 0.7 * (-1 \ 1 \ 1 \ -1), 8)
    // group 2's G with a known reliability
    q = hs_dbl(par, 0)
    k = 0
    for (i = par.nall + 1; i <= q.nall; i++) {
        if (q.ptype[i] == 2 & q.row[i] == 5 & q.col[i] == 5) {
            q.free[i]  = 0
            q.value[i] = .8
            k++
        }
    }
    n = n + (k != 1) + hs_grp("h7 group 2 fixed", sts, q, e, 0.7 * (1 \ -1 \ 1 \ 1), 4)
    // a later group under unit variance: psi and the loading both free
    q = hs_dbl(par, 0)
    k = 0
    for (i = par.nall + 1; i <= q.nall; i++) {
        if (q.ptype[i] == 1 & q.col[i] == 5) {
            q.free[i] = 1
            q.fidx[i] = q.npar + 1
            k++
        }
    }
    q.npar = q.npar + 1
    return(n + (k != 1) + hs_grp("h7 group 2 all free", sts, q, e \ (e :+ par.npar), 0.7 * (1 \ -1 \ 1 \ 1 \ -1 \ 1 \ 1 \ -1), 8))
}

// 7. shapes and rows the checks above cannot tell apart (review of 2026-12-29). Tables built by hand; no fit
// c with both groups' rows in the table, one group at a time: group 2's free loadings are half of group 1's
real scalar hs_h8c()
{
    struct dwlsmv_parmap scalar par, q
    struct dwlsmv_stage1 scalar st, sx
    real matrix L, R
    real colvector c0, r, a, b
    real scalar n, i, k, m

    par = hs_par(hs_canon(0, "V", "V1"), 13, 4)
    L   = hs_Lam(par)
    c0  = (.3 \ -.2 \ .1 \ -.4 \ 0)
    r   = L[|1, 1 \ 12, 4|] * c0[|1 \ 4|]
    st  = hs_syn(hs_R0(r), 4, 1000)
    q   = hs_dbl(par, 0)
    for (i = par.nall + 1; i <= q.nall; i++) {
        if (q.ptype[i] == 1 & q.free[i]) {
            q.value[i] = q.value[i] / 2
        }
    }
    a = dwlsmv_hof_c(st, q, 1, 5, 13, 5)
    b = dwlsmv_hof_c(st, q, 2, 5, 13, 5)
    n = hs_near("h8 group 1's loadings", a, c0, 1e-12) + (max(abs(b - c0)) < .01)

    // F2's marker y4 loads -1: y5 and y6, positively correlated with it, count as negative
    q = par
    for (i = 1; i <= q.nall; i++) {
        if (q.ptype[i] == 1 & q.row[i] == 4) {
            q.value[i] = -1
        }
    }
    L        = hs_Lam(par)
    L[., 2]  = -L[., 2]
    r        = L[|1, 1 \ 12, 4|] * c0[|1 \ 4|]
    n = n + hs_near("h8 negative marker", dwlsmv_hof_c(hs_syn(hs_R0(r), 4, 1000), q, 1, 5, 13, 5), c0, 1e-12)

    // y4 (1) and y5 (.5) both fixed on F2; y6 correlates -.1 with y4 and .2 with y5: the first, y4, decides
    q = par
    k = 0
    for (i = 1; i <= q.nall; i++) {
        if (q.ptype[i] == 1 & q.row[i] == 5) {
            q.free[i]  = 0
            q.value[i] = .5
            k++
        }
    }
    L       = hs_Lam(q)
    L[6, 2] = -abs(L[6, 2])
    r       = L[|1, 1 \ 12, 4|] * c0[|1 \ 4|]
    R       = hs_R0(r)
    R[4, 6] = R[6, 4] = -.1
    n = n + (k != 1) + hs_near("h8 two fixed loadings", dwlsmv_hof_c(hs_syn(R, 4, 1000), q, 1, 5, 13, 5), c0, 1e-12)

    // a fixed residual covariance of y1 with y13: y1 stays in
    L    = hs_Lam(par)
    r    = L[|1, 1 \ 12, 4|] * c0[|1 \ 4|]
    r[1] = -.9
    st   = hs_syn(hs_R0(r), 4, 1000)
    a    = dwlsmv_hof_c(st, par, 1, 5, 13, 5)
    n    = n + (max(abs(a - c0)) < .1)
    q       = par
    q.nall  = par.nall + 1
    q.name  = par.name  \ "rescov1"
    q.ptype = par.ptype \ 10
    q.row   = par.row   \ 13
    q.col   = par.col   \ 1
    q.free  = par.free  \ 0
    q.value = par.value \ .3
    q.fidx  = par.fidx  \ 0
    q.grp   = par.grp   \ 1
    n = n + hs_near("h8 fixed residual covariance", dwlsmv_hof_c(st, q, 1, 5, 13, 5), a, 1e-12)

    // one covariate: the slopes, all -.9, are not correlations
    sx     = st
    sx.map = dwlsmv_statmap_build(J(13, 1, 4), 1)
    sx.s   = J(sx.map.D, 1, 0)
    m = 0
    for (i = 1; i <= st.map.D; i++) {
        if (st.map.stat_type[i] == 2) {
            m = m + 1
            sx.s[sx.map.T + 13 + m] = st.s[i]
        }
    }
    sx.s[|sx.map.T + 1 \ sx.map.T + 13|] = J(13, 1, -.9)
    return(n + (m != sx.map.P) + hs_near("h8 covariate", dwlsmv_hof_c(sx, par, 1, 5, 13, 5), a, 1e-12))
}

// free betas of table par fixed at 0: those with (row, col) in the rows of rc, group g; returns how many
real scalar hs_fix(struct dwlsmv_parmap scalar par, real scalar g, real matrix rc)
{
    real scalar i, j, k

    k = 0
    for (i = 1; i <= par.nall; i++) {
        for (j = 1; j <= rows(rc); j++) {
            if (par.grp[i] == g & par.ptype[i] == 3 & par.free[i] & par.row[i] == rc[j, 1] & par.col[i] == rc[j, 2]) {
                par.free[i] = 0
                k++
            }
        }
    }
    return(k)
}

real scalar hs_h8()
{
    struct dwlsmv_parmap scalar par, q
    struct dwlsmv_stage1 scalar st
    struct dwlsmv_stage1 vector sts
    string scalar L
    real matrix R
    real colvector e, v
    real scalar n, i, k

    n = hs_h8c()

    // no item on G, psi free, one path fixed at 1 and three free: not of the shape
    // (the canonical form wants a metric line for G, so psi is freed in the table)
    L   = subinstr(hs_canon(0, "V", "N"), "beta F1 G free", "beta F1 G fixed 1")
    par = hs_par(L, 12, 4)
    k   = 0
    for (i = 1; i <= par.nall; i++) {
        if (par.ptype[i] == 2 & par.row[i] == 5 & par.col[i] == 5 & !par.free[i]) {
            par.free[i] = 1
            k++
        }
    }
    n   = n + (k != 1)
    par = hs_renum(par)
    n = n + (rows(hs_betas_out(par, 5)) != 3)
    if (dwlsmv_hof_shape(par, 1, 5) != (0, 0)) {
        printf("{err}  h8: a factor without items has the shape of a one-item factor\n")
        return(n + 1)
    }
    n = n + hs_table("h8 no item, psi free", hs_syn(hs_flat(12, -.05), 4, 1000), par, J(0, 1, .))

    // one free path and three fixed: one path does not make the shape
    par = hs_par(hs_canon(0, "V", "V1"), 13, 4)
    n   = n + (hs_fix(par, 1, (2, 5 \ 3, 5 \ 4, 5)) != 3)
    par = hs_renum(par)
    n   = n + hs_table("h8 one free path, three fixed", hs_syn(hs_flat(13, -.05), 4, 1000), par, J(0, 1, .))

    // a factor X with three items beside G, predicting the same four: G is signed
    L = subinstr(hs_canon(0, "V", "V1"), "F4 G" + char(10), "F4 G X" + char(10), 1)
    L = subinstr(L, " y13" + char(10), " y13 y14 y15 y16" + char(10), 1)
    L = L + "metric marker X y14" + char(10) + "lambda X y15 free" + char(10) + "lambda X y16 free" + char(10)
    L = L + "psi X X free" + char(10) + "psi X G free" + char(10)
    for (k = 1; k <= 4; k++) {
        L = L + "beta F" + strofreal(k) + " X free" + char(10)
    }
    R = hs_flat(16, .2)
    R[|1, 13 \ 12, 13|] = J(12, 1, -.2)
    R[|13, 1 \ 13, 12|] = J(1, 12, -.2)
    par = hs_par(L, 16, 4)
    n   = n + hs_table("h8 beside a three-item factor", hs_syn(R, 4, 1000), par, hs_betas_out(par, 5), J(4, 1, -0.7))

    // G on F1, F2, F3 and H on F2, F3, F4: exactly two shared, so plain +0.7
    R = hs_flat(14, .2)
    R[|1, 13 \ 12, 14|] = J(12, 2, -.2)
    R[|13, 1 \ 14, 12|] = J(2, 12, -.2)
    st  = hs_syn(R, 4, 1000)
    par = hs_par(hs_two("V"), 14, 4)
    q   = par
    n   = n + (hs_fix(q, 1, (4, 5 \ 1, 6)) != 2)
    q   = hs_renum(q)
    n   = n + hs_table("h8 two factors shared", st, q, hs_betas_out(q, 5) \ hs_betas_out(q, 6))

    // all four shared, psi and the loading free for both: +0.7
    q = par
    k = 0
    for (i = 1; i <= q.nall; i++) {
        if (q.ptype[i] == 1 & q.col[i] >= 5) {
            q.free[i] = 1
            k++
        }
    }
    q = hs_renum(q)
    n = n + (k != 2) + hs_table("h8 shared, all free", st, q, hs_betas_out(q, 5) \ hs_betas_out(q, 6))

    // group 1 shares one factor (signed), group 2 all four (plain): sharing is judged within a group
    q = hs_dbl(par, 0)
    n = n + (hs_fix(q, 1, (3, 5 \ 4, 5 \ 1, 6 \ 4, 6)) != 4)
    q = hs_renum(q)
    e = v = J(0, 1, .)
    for (i = 1; i <= q.nall; i++) {
        if (q.ptype[i] == 3 & q.free[i]) {
            e = e \ q.fidx[i]
            v = v \ (q.grp[i] == 1 ? -0.7 : 0.7)
        }
    }
    sts    = dwlsmv_stage1(2, 1)
    sts[1] = st
    sts[2] = st
    return(n + hs_grp("h8 sharing by group", sts, q, e, v, 12))
}

// one Stage 1 result for a two-group table; ok = 1 is the control
void hs_guard(real scalar ok)
{
    struct dwlsmv_parmap scalar par, q
    struct dwlsmv_stage1 vector sts
    real colvector start

    par    = hs_par(hs_canon(0, "V", "V1"), 13, 4)
    q      = hs_dbl(par, 0)
    sts    = dwlsmv_stage1(1 + ok, 1)
    sts[1] = hs_syn(hs_flat(13, .2), 4, 500)
    if (ok) {
        sts[2] = sts[1]
    }
    start = J(q.npar, 1, 0)
    st_local("reached", "1")
    (void) dwlsmv_hof_start(sts, q, start)
}

// One fit-level run; rev = 1: y13 reversed. Appends a column (run key \ fmin \ theta) to the external
// HS and returns the number of failed assertions for this run.
real scalar hs_fit(string scalar tag, string scalar fmet, real scalar gfirst, real scalar rev, real scalar p)
{
    external real matrix HS
    struct dwlsmv_stage1 scalar st
    struct dwlsmv_stage1 vector sts
    struct dwlsmv_statmap vector maps
    struct dwlsmv_parmap scalar par
    struct dwlsmv_fit scalar f
    real colvector s, w, start, thu, col
    real scalar N, nfail, cu, fu, iu, nch

    nfail = 0
    st  = hs_stH((rev ? 13 : J(1, 0, .)))
    sts = dwlsmv_stage1(1, 1)
    sts[1] = st
    par = dwls_identify(hs_canon(gfirst, fmet, fmet + "1"), st.map)
    dwlsmv_fit_stack(sts, s, w, N, maps, 1)
    start = hs_start(par)
    nch   = dwlsmv_hof_start(sts, par, start)
    if (nch != 4) {
        printf("{err}  %s p=%f: helper returned %f on Case H, expected 4\n", tag, p, nch)
        nfail++
    }
    cu = dwlsmv_minimize(s, J(rows(s), 1, 1), par, maps, start, "d2", "nr", 300, thu, fu, iu)
    // 100 chosen after measuring 8 iterations with the prototype
    // (E-114, the prototype's log); the cap is 300.
    if (cu != 1 | iu > 100) {
        printf("{err}  %s p=%f: ULS from the helper start: converged %f, iterations %f (want 1 and <= 100)\n",
               tag, p, cu, iu)
        nfail++
    }
    f = dwls_fit(sts, par)
    if (f.converged != 1) {
        printf("{err}  %s p=%f: dwls_fit did not converge (iterations %f)\n", tag, p, f.iterations)
        nfail++
    }
    printf("{txt}  %s p=%f: ULS converged %f in %3.0f iterations; fit converged %f, %3.0f iterations, fmin %15.10g\n",
           tag, p, cu, iu, f.converged, f.iterations, f.fmin)
    if (start != dwlsmv_fit_start(sts, par)) {
        printf("{err}  %s p=%f: dwlsmv_fit_start() does not return this start\n", tag, p)
        nfail++
    }
    // the key: metric, coding, order. The two metrics' theta have different meanings but the same length here
    col = (4 * (fmet == "U") + 2 * rev + gfirst \ f.fmin \ f.theta)
    if (cols(HS) == 0) {
        HS = col
    }
    else {
        HS = HS, col
    }
    return(nfail)
}

// Agreement across the stored runs. The key is 4 (U) + 2 (y13 reversed) + (G first). fmin: 1e-12 relative within
// one metric and coding, 1e-9 over all; theta: 1e-8 absolute within a key, and across the two orders of one metric and
// coding after sorting (the parameter order depends on the declaration order).
real scalar hs_compare()
{
    external real matrix HS
    real scalar j, a, nfail, d, ref
    real colvector t0, t1

    nfail = 0
    if (cols(HS) < 2) {
        printf("{err}  hs_compare: %f runs stored\n", cols(HS))
        return(1)
    }
    ref = HS[2, 1]
    for (j = 2; j <= cols(HS); j++) {
        d = abs(HS[2, j] - ref) / abs(ref)
        if (missing(d) | d > 1e-9) {
            printf("{err}  fmin run %f differs from run 1 by %9.2e relative\n", j, d)
            nfail++
        }
        t1 = HS[|3, j \ ., j|]
        for (a = 1; a < j; a++) {
            if (floor(HS[1, a] / 2) == floor(HS[1, j] / 2)) {
                t0 = HS[|3, a \ ., a|]
                d  = abs(HS[2, j] - HS[2, a]) / abs(ref)
                if (missing(d) | d > 1e-12) {
                    printf("{err}  fmin run %f differs from run %f by %9.2e relative\n", j, a, d)
                    nfail++
                }
                d = max(abs(sort(t1, 1) - sort(t0, 1)))
                if (HS[1, a] == HS[1, j]) {
                    d = max(abs(t1 - t0))
                }
                if (missing(d) | d > 1e-8) {
                    printf("{err}  theta run %f differs from run %f by %9.2e\n", j, a, d)
                    nfail++
                }
            }
        }
    }
    printf("{txt}  %f runs compared; fmin spread %9.2e relative\n", cols(HS),
           (max(HS[2, .]) - min(HS[2, .])) / abs(ref))
    return(nfail)
}

end

local nfail 0

* ---------------------------------------------------------------------------
* 1 to 7. Table level, no fit.
* ---------------------------------------------------------------------------
forvalues j = 1/8 {
    capture noisily mata: st_local("nf", strofreal(hs_h`j'()))
    if _rc {
        display as error "  h`j': aborted with rc " _rc
        local ++nfail
    }
    else if `nf' {
        local nfail = `nfail' + `nf'
    }
}

* ---------------------------------------------------------------------------
* 6, the guard: exactly one Stage 1 result per group
* ---------------------------------------------------------------------------
foreach ok in 1 0 {
    local reached
    capture mata: hs_guard(`ok')
    local rc = _rc
    if `rc' != cond(`ok', 0, 3498) | "`reached'" != "1" {
        display as error "  guard (control `ok'): rc `rc', reached `reached'"
        local ++nfail
    }
}

* ---------------------------------------------------------------------------
* 8. Fit level: MD on Case H, both declaration orders, both codings of y13.
* ---------------------------------------------------------------------------
mata: HS = J(0, 0, .)
local c0 = c(processors)
foreach p in 1 4 `c0' {
    set processors `p'
    foreach m in V U {
        foreach r in 0 1 {
            foreach o in 1 0 {
                local tag "MD `m' G-first `o' reversed `r'"
                capture noisily mata: st_local("nf", strofreal(hs_fit("`tag'", "`m'", `o', `r', `p')))
                if _rc {
                    display as error "  `tag' p=`p': aborted with rc " _rc
                    local ++nfail
                }
                else if `nf' {
                    local nfail = `nfail' + `nf'
                }
            }
        }
    }
}
set processors `c0'
capture noisily mata: st_local("nf", strofreal(hs_compare()))
if _rc {
    display as error "  hs_compare aborted with rc " _rc
    local ++nfail
}
else if `nf' {
    local nfail = `nfail' + `nf'
}

if `nfail' {
    display as error "test_fit_hof_start: `nfail' failure(s)"
    exit 9
}
display "test_fit_hof_start: pass"
