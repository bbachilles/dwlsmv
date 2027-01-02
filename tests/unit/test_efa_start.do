*! The start of an efa() block (0.10.0, D14e): dwlsmv_efa_pf(), dwlsmv_efa_ech(), dwlsmv_efa_start(),
*! and what the command does with it. Spec 4.8, "The start of an efa() block"; Module 7, "Optimization
*! recovery"; Module 12, "No usable start"; derivation @sec-efa-start.
*!
*! Written and executed under StataMP 18 on 2026-12-24.
*! Part 5 and the calls of dwlsmv_fit_start() adapted to the data-based signs of 0.11.0, executed 2026-12-29.
*!
*!   1  start loadings against fixtures/expected/efa_start_ref.csv (Jacobi, determinants, Gram-Schmidt in
*!      R): both branches of h, m = 1, 2, 3, and a case where the .01 floor is active; the echelon zeros
*!      are exactly 0. Bound 1e-12: both sides hold about 1e-15 and the smallest eigenvalue gap is .018.
*!      1c: just above the 1e-8 cut the squared multiple correlations are still used (D15c)
*!   2  the sign rule: every sign pattern of the eigenvectors gives the same loadings, each anchor > 0;
*!      an anchor that is exactly 0 is left and the column kept
*!   3  the FULL start vector is unchanged when an eigenvector is negated, on an ESEM model whose outside
*!      starts are not 0 (premise asserted)
*!   4  models: per block the start equals this file's own route (determinants, Gram-Schmidt) on the items
*!      named by hand; every other table value is Module 3's, exactly; ULS starts from the vector the rank
*!      was checked at, exactly; the fit converges to the solution the old start and dwls_fit() reach.
*!      A shared item, an item in two blocks, residual covariances, marker outside factors, a predicted
*!      block, two blocks, pure blocks of one and two factors
*!   5  the start of a one-item factor's paths (dwlsmv_hof_start()) with a block: .7 with the data's signs, the
*!      block's loadings read at their new start, the rank checked after it, and the
*!      optimizer starts from that same vector (owner, 2026-12-24)
*!   6  efa(F2 F1) and efa(F1 F2) give the same start, exactly, and the same fit
*!   7  both failure causes through the routine that holds the guard, each with a valid input as control;
*!      7b the two internal guards of dwlsmv_efa_start() (D15c)
*!   8  both causes through the command: rc 3498, nothing posted, dwlsmv_startfail 1 or 2, dwlsmv_rotfail
*!      absent, a message that does not say "not identified"; both marks dropped on entry, kept by a
*!      replay; a rotation failure sets only its own mark
*!   9  efacompare: status 4 at m >= 2 with m = 1 fitted (data), and at m = 1 with m = 2 fitted (stub);
*!      a different rc 3498 still stops it, also with a mark left behind; r(Ev), r(R) and r(Rstatus) when
*!      m = 1 fails, and when every row does (D15c)
*!  10  no retry with efa(), the retry still there without it; no marker recovery with efa(); the
*!      command's own fit is given the new start (D15c)
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16
clear all
set more off
set linesize 120

quietly do tools/build_mlib.do
local here `c(pwd)'
adopath ++ "`here'/build"
adopath ++ "`here'/src/ado"
mata: mata mlib index

global TE_NF 0
global TE_N 0

capture program drop te_ok
program te_ok
    args cond label
    global TE_N = $TE_N + 1
    if !(`cond') {
        display as error "test_efa_start: `label'"
        global TE_NF = $TE_NF + 1
    }
end

* the start-failure mark's value and whether the rotation-failure mark exists: r(sf) (0 absent), r(rf)
capture program drop te_marks
program te_marks, rclass
    mata: st_local("sf", strofreal(te_ext("dwlsmv_startfail")))
    mata: st_local("rf", strofreal(findexternal("dwlsmv_rotfail") != NULL))
    return scalar sf = `sf'
    return scalar rf = `rf'
end

* run a command with its output logged; r(rc), and the lines joined in the Mata string TE_LG
capture program drop te_run
program te_run, rclass
    tempfile lg
    quietly log using "`lg'", text replace name(telog)
    capture noisily `0'
    local rc = _rc
    quietly log close telog
    mata: TE_LG = te_join(cat("`lg'"))
    return scalar rc = `rc'
end
capture program drop te_has
program te_has
    args want phrase label
    mata: st_local("got", strofreal(strpos(TE_LG, st_local("phrase")) > 0))
    te_ok "`got' == `want'" "`label' (phrase [`phrase'] found `got', expected `want')"
end

* the canonical text and Stage 1 of a model, as dwlsmv.ado builds them: global TE_CANON, external dwlsmv_m11_st
capture program drop te_model
program te_model
    args paths opts metric efa
    capture noisily _dwlsmv_translate , paths(`paths') semopts(`opts') metric(`metric') efa(`efa')
    local rc = _rc
    te_ok "`rc' == 0" "te_model: _dwlsmv_translate rc `rc' for `paths'"
    if `rc' exit
    local canon `"`r(canon)'"'
    local ind `r(ind)'
    mata: st_global("TE_CANON", dwlsmv_m11_efa_canon(st_local("canon"), st_local("efa")))
    te_ok `""`efamsg'" == """' "te_model: efa canon refused: `efamsg'"
    tempvar touse
    generate byte `touse' = 1
    mata: dwlsmv_m11_stage1("`touse'", "`ind'", 0)
end

mata:
real scalar te_ext(string scalar nm)
{
    pointer(real scalar) scalar p
    p = findexternal(nm)
    if (p == NULL) {
        return(0)
    }
    return(*p)
}

string scalar te_join(string colvector L)
{
    return(strtrim(stritrim(invtokens(L', " "))))
}

void te_ck(real scalar ok, string scalar label)
{
    st_global("TE_N", strofreal(strtoreal(st_global("TE_N")) + 1))
    if (ok != 1) {
        errprintf("test_efa_start: %s\n", label)
        st_global("TE_NF", strofreal(strtoreal(st_global("TE_NF")) + 1))
    }
}

// largest absolute difference; missing when a value is missing or the shapes differ
real scalar te_max(real matrix A, real matrix B)
{
    if (rows(A) != rows(B) | cols(A) != cols(B)) {
        return(.)
    }
    if (missing(A) | missing(B)) {
        return(.)
    }
    return(max(abs(A - B)))
}

// this file's own route to a block's start: determinants for h, Gram-Schmidt on the anchor rows
real matrix te_own(real matrix R, real scalar m)
{
    real matrix X, V, A, Q
    real rowvector ev, v
    real scalar j, i, k, pass
    real colvector ix

    k = rows(R)
    X = R
    for (j = 1; j <= k; j++) {
        ix = selectindex((1::k) :!= j)
        X[j, j] = 1 - det(R) / det(R[ix, ix])
    }
    V  = J(0, 0, .)
    ev = J(1, 0, .)
    symeigensystem(X, V, ev)
    A = J(k, m, .)
    for (j = 1; j <= m; j++) {
        A[., j] = V[., j] * sqrt(ev[j] < .01 ? .01 : ev[j])
    }
    Q = J(m, m, 0)
    for (j = 1; j <= m; j++) {
        v = A[j, .]
        for (pass = 1; pass <= 2; pass++) {
            for (i = 1; i < j; i++) {
                v = v - (v * Q[., i]) * Q[., i]'
            }
        }
        Q[., j] = v' / sqrt(v * v')
    }
    return(A * Q)
}

real matrix te_R(struct dwlsmv_stage1 scalar st)
{
    real matrix R
    real scalar i
    R = I(st.map.p)
    for (i = st.map.T + 1; i <= st.map.D; i++) {
        R[st.map.var_i[i], st.map.var_j[i]] = st.s[i]
        R[st.map.var_j[i], st.map.var_i[i]] = st.s[i]
    }
    return(R)
}

// check 4 (and the start of 5). blocks: "1 2: 1 2 3 4 5 6 | 3: 7 8 9", factor numbers (the canonical
// factor line's) and item numbers per block, written by hand
void te_case(string scalar tag, string scalar efa, string scalar blocks, real scalar wantout)
{
    struct dwlsmv_stage1 scalar st
    struct dwlsmv_parmap scalar p0, par
    struct dwlsmv_fit scalar fa, fb
    string rowvector t
    string scalar canon
    real colvector start, s2, thu, it, isbl
    real rowvector fc
    real matrix R, L
    real scalar b, i, j, k, sf, worst, n, bad, nout, pos

    st    = *findexternal("dwlsmv_m11_st")
    canon = st_global("TE_CANON")
    p0    = dwls_identify(subinstr(canon, ";", char(10)), st.map)
    par   = p0
    start = J(0, 1, .)
    sf    = dwlsmv_efa_start(st, par, canon, efa, start)
    te_ck(sf == 0, tag + ": status 0 (" + strofreal(sf) + ")")
    if (sf) {
        return
    }
    R     = te_R(st)
    isbl  = J(par.nall, 1, 0)
    worst = 0
    n     = 0
    t     = tokens(blocks, "|")
    t     = select(t, t :!= "|")
    for (b = 1; b <= cols(t); b++) {
        pos = strpos(t[b], ":")
        fc  = strtoreal(tokens(substr(t[b], 1, pos - 1)))
        it  = strtoreal(tokens(substr(t[b], pos + 1, .)))'
        L   = te_own(R[it, it], cols(fc))
        for (i = 1; i <= par.nall; i++) {
            if (par.ptype[i] == 1 & anyof(fc, par.col[i]) & anyof(it, par.row[i])) {
                k = selectindex(it :== par.row[i])[1]
                j = selectindex(fc :== par.col[i])[1]
                if (par.free[i]) {
                    isbl[i] = 1
                    n++
                    worst = max((worst, (missing(L[k, j]) ? 1e9 : abs(par.value[i] - L[k, j]))))
                }
                else {
                    te_ck(par.value[i] == 0 & k < j, tag + ": a fixed block loading is an echelon zero")
                }
            }
        }
        te_ck(sum(isbl) == n, tag + ": no loading in two blocks' columns")
    }
    k = 0
    for (b = 1; b <= cols(t); b++) {
        pos = strpos(t[b], ":")
        j   = cols(tokens(substr(t[b], 1, pos - 1)))
        k   = k + cols(tokens(substr(t[b], pos + 1, .))) * j - j * (j - 1) / 2
    }
    te_ck(n == k, tag + ": " + strofreal(k) + " free block loadings expected, " + strofreal(n) + " found")
    te_ck(worst <= 1e-12, tag + ": block loadings equal this file's own route (worst " + strofreal(worst, "%9.2e") + ")")
    te_ck(par.value != p0.value, tag + ": the block's values are not Module 3's (not vacuous)")
    // everything else is what Module 3 left, bit for bit
    bad  = 0
    nout = 0
    for (i = 1; i <= par.nall; i++) {
        if (!isbl[i]) {
            bad = bad + (par.value[i] != p0.value[i])
            if (par.free[i] & par.ptype[i] != 4 & par.value[i] != 0) {
                nout++
            }
        }
    }
    te_ck(bad == 0, tag + ": every value outside the blocks is Module 3's (" + strofreal(bad) + " differ)")
    te_ck((nout > 0) == wantout, tag + ": premise, non-zero outside starts (" + strofreal(nout) + ")")
    te_ck(par.free == p0.free & par.fidx == p0.fidx, tag + ": the table is otherwise unchanged")
    // the rank was checked at the vector ULS starts from
    s2 = thu = J(0, 1, .)
    dwlsmv_fit_uls(st, par, s2, thu)
    te_ck(rows(start) == par.npar & s2 == start, tag + ": ULS starts from the vector the rank was checked at")
    // the same solution as from the old start, through dwls_fit()
    fa = dwlsmv_fit_noretry(st, par)
    fb = dwls_fit(st, p0)
    te_ck(fa.converged == 1 & fb.converged == 1, tag + ": both starts converge")
    worst = mreldif(fa.theta, fb.theta)
    te_ck(worst <= 1e-8, tag + ": the same solution as from the old start (mreldif " + strofreal(worst, "%9.2e") + ")")
    printf("{txt}  %s: %g block loadings, %g non-zero outside starts, iterations %g (old start %g), theta mreldif %9.2e\n",
           tag, n, nout, fa.iterations, fb.iterations, worst)
}
end

* ---- 1  reference values ----
import delimited using "fixtures/expected/efa_start_ref.csv", clear varnames(1) delimiters(",") stringcols(_all)
mata:
void te_ref()
{
    string colvector C, Q, cs
    real matrix V, R, L, A, X
    real rowvector ev
    real colvector k, h
    real scalar i, p, m, d, a

    C  = st_sdata(., "case")
    Q  = st_sdata(., "quantity")
    V  = strtoreal(st_sdata(., ("row", "col", "value")))
    cs = uniqrows(C)
    te_ck(rows(cs) == 5 & !missing(V), "1: five cases read, no missing value")
    for (i = 1; i <= rows(cs); i++) {
        k = selectindex((C :== cs[i]) :& (Q :== "dim"))
        p = V[k, 1]
        m = V[k, 2]
        R = I(p)
        k = selectindex((C :== cs[i]) :& (Q :== "r"))
        for (a = 1; a <= rows(k); a++) {
            R[V[k[a], 1], V[k[a], 2]] = V[k[a], 3]
            R[V[k[a], 2], V[k[a], 1]] = V[k[a], 3]
        }
        L = J(p, m, .)
        k = selectindex((C :== cs[i]) :& (Q :== "lambda"))
        for (a = 1; a <= rows(k); a++) {
            L[V[k[a], 1], V[k[a], 2]] = V[k[a], 3]
        }
        A = dwlsmv_efa_ech(dwlsmv_efa_pf(R, m))
        d = te_max(A, L)
        printf("{txt}  1 %s: p %g, m %g, smallest eigenvalue %9.2e, worst difference %9.2e\n", cs[i], p, m, min(symeigenvalues(R)), d)
        te_ck(d <= 1e-12, "1 " + cs[i] + ": start loadings equal the reference (" + strofreal(d, "%9.2e") + ")")
        if (m > 1) {
            te_ck(sum(abs(uppertriangle(A[1..m, .], 0))) == 0, "1 " + cs[i] + ": the echelon zeros are exactly 0")
        }
        // the branch and the floor are what the case is there for
        te_ck((min(symeigenvalues(R)) <= 1e-8) == (cs[i] == "max_m2"), "1 " + cs[i] + ": premise, branch of h")
        if (cs[i] == "floor_m3") {
            h = 1 :- 1 :/ diagonal(invsym(R))
            X = R - I(p) + diag(h)
            ev = symeigenvalues(X)
            te_ck(ev[2] < .01 & ev[3] < .01, "1 floor_m3: premise, the floor is active for two factors")
            te_ck(te_max(symeigenvalues(A' * A), (ev[1], .01, .01)) <= 1e-12, "1 floor_m3: the two factors have squared length .01")
        }
    }
}
te_ref()

// 1c  the cut between the two choices of h is 1e-8: item 2 is item 1 up to 1e-6, so R's smallest eigenvalue is
// 1e-6. te_own() takes the squared multiple correlations by determinants, whose error here is about 1e-16/1e-6
void te_cut()
{
    real matrix R, A, B, X, V
    real rowvector ev
    real colvector l, h

    l = (.8 \ .8 \ .7 \ .6 \ .5 \ .4)
    R = l * l' + diag(1 :- l:^2)
    R[1, 2] = R[2, 1] = 1 - 1e-6
    ev = symeigenvalues(R)
    te_ck(min(ev) > 1e-8 & min(ev) < 1e-5, "1c: premise, the smallest eigenvalue is just above the cut")
    A = dwlsmv_efa_ech(dwlsmv_efa_pf(R, 1))
    te_ck(te_max(A, te_own(R, 1)) <= 1e-8, "1c: squared multiple correlations above the cut")
    // premise: the other choice of h gives other loadings
    h = rowmax(abs(R - I(6)))
    X = R - I(6) + diag(h)
    V = J(0, 0, .)
    symeigensystem(X, V, ev)
    B = abs(V[., 1] * sqrt(ev[1]))
    te_ck(te_max(A, B) > 1e-3, "1c: premise, the largest correlations would give another start")
}
te_cut()
end

* ---- 2  the sign rule ----
mata:
void te_sign()
{
    real matrix A, L, L0
    real rowvector d
    real scalar a, b, c, n, worst

    A  = (.6, .3, -.2 \ .5, -.4, .3 \ .7, .2, .4 \ .4, .5, -.1 \ .3, -.6, .2)
    L0 = dwlsmv_efa_ech(A)
    te_ck(min(diagonal(L0[1..3, .])) > 0, "2: every anchor is positive")
    te_ck(te_max(L0 * L0', A * A') <= 1e-14, "2: the rotation is orthogonal")
    worst = 0
    n = 0
    for (a = -1; a <= 1; a = a + 2) {
        for (b = -1; b <= 1; b = b + 2) {
            for (c = -1; c <= 1; c = c + 2) {
                d = (a, b, c)
                L = dwlsmv_efa_ech(A :* d)
                worst = max((worst, (te_max(L, L0) == . ? 1e9 : te_max(L, L0))))
                n++
            }
        }
    }
    te_ck(n == 8 & worst <= 1e-14, "2: all 8 sign patterns give the same loadings (" + strofreal(worst, "%9.2e") + ")")
    L = dwlsmv_efa_ech((-.5 \ .4 \ .3))
    te_ck(L == (.5 \ -.4 \ -.3), "2: one factor, the direction of the rule")
    L = dwlsmv_efa_ech((0 \ .5 \ -.6))
    te_ck(abs(L) == (0 \ .5 \ .6) & L[2] * L[3] < 0, "2: an anchor that is exactly 0 is left, the column is kept")
}
te_sign()
end

* ---- 3 and 4  models ----
import delimited using "fixtures/data/esem_i.csv", clear varnames(1) delimiters(",")
te_model "(F1 F2 -> y1-y6) (G -> y7-y9) (G <- F1 F2)" "" unitvariance "F1 F2"
mata: te_case("4 i, G <- F1 F2", "F1 F2", "1 2: 1 2 3 4 5 6", 1)

* 3: dwlsmv_efa_pf() is replaced by a stub that returns the real loadings with chosen signs
mata:
void te_neg0()
{
    struct dwlsmv_stage1 scalar st
    external real matrix TE_A
    st   = *findexternal("dwlsmv_m11_st")
    TE_A = dwlsmv_efa_pf(te_R(st)[1..6, 1..6], 2)
}
te_neg0()
mata drop dwlsmv_efa_pf()
real matrix dwlsmv_efa_pf(real matrix R, real scalar m)
{
    external real matrix TE_A
    external real rowvector TE_D
    return(TE_A[1..rows(R), 1..m] :* TE_D)
}
void te_neg()
{
    struct dwlsmv_stage1 scalar st
    struct dwlsmv_parmap scalar par
    external real rowvector TE_D
    real matrix D
    real colvector s0, s
    real scalar i, j, sf, worst, out

    st = *findexternal("dwlsmv_m11_st")
    D  = (1, 1 \ -1, 1 \ 1, -1 \ -1, -1)
    s0 = J(0, 1, .)
    worst = 0
    for (i = 1; i <= 4; i++) {
        TE_D = D[i, .]
        par  = dwls_identify(subinstr(st_global("TE_CANON"), ";", char(10)), st.map)
        s    = J(0, 1, .)
        sf   = dwlsmv_efa_start(st, par, st_global("TE_CANON"), "F1 F2", s)
        te_ck(sf == 0 & rows(s) == par.npar, "3: a start for sign pattern " + strofreal(i))
        if (i == 1) {
            s0  = s
            out = 0
            for (j = 1; j <= par.nall; j++) {
                if (par.free[j] & (par.ptype[j] == 2 | par.ptype[j] == 3)) {
                    out = out + (abs(par.value[j]) > 1e-4)
                }
            }
            te_ck(out == 2, "3: premise, both outside paths start off 0 (" + strofreal(out) + ")")
        }
        worst = max((worst, (te_max(s, s0) == . ? 1e9 : te_max(s, s0))))
    }
    te_ck(worst <= 1e-14, "3: negated eigenvectors leave the full start vector unchanged (" + strofreal(worst, "%9.2e") + ")")
}
te_neg()
mata drop dwlsmv_efa_pf()
mata mlib index
end

import delimited using "fixtures/data/esem_sh.csv", clear varnames(1) delimiters(",")
te_model "(F1 F2 -> y1-y6) (G -> y7 y8 y9 y4) (G <- F1 F2)" "" unitvariance "F1 F2"
mata: te_case("4 shared item y4", "F1 F2", "1 2: 1 2 3 4 5 6", 1)
capture quietly dwlsmv (F1 F2 -> y1-y6) (G -> y7 y8 y9 y4) (G <- F1 F2), efa(F1 F2)
te_ok "_rc == 0 & e(converged) == 1" "4 shared item: the command converges"

import delimited using "fixtures/data/esem_mb_mbi.csv", clear varnames(1) delimiters(",")
te_model "(F1 F2 -> y1-y6) (F3 F4 -> y4 y7-y12)" "" unitvariance "F1 F2 | F3 F4"
* the ind line's order is y1-y12 (sem's), so the second block's first item is y4
mata: te_case("4 item y4 in two blocks", "F1 F2 | F3 F4", "1 2: 1 2 3 4 5 6 | 3 4: 4 7 8 9 10 11 12", 1)
capture quietly dwlsmv (F1 F2 -> y1-y6) (F3 F4 -> y4 y7-y12), efa(F1 F2) efa(F3 F4)
te_ok "_rc == 0 & e(converged) == 1" "4 item in two blocks: the command converges"

import delimited using "fixtures/data/esem_rc.csv", clear varnames(1) delimiters(",")
te_model "(F1 F2 -> y1-y6) (G -> y7-y9)" "cov(e.y2*e.y5 e.y3*e.y8)" unitvariance "F1 F2"
mata: te_case("4 rescov y2-y5, y3-y8", "F1 F2", "1 2: 1 2 3 4 5 6", 1)
capture quietly dwlsmv (F1 F2 -> y1-y6) (G -> y7-y9), cov(e.y2*e.y5 e.y3*e.y8) efa(F1 F2)
te_ok "_rc == 0 & e(converged) == 1" "4 rescov: the command converges"

import delimited using "fixtures/data/esem_mb_mbp.csv", clear varnames(1) delimiters(",")
te_model "(F1 F2 -> y1-y6) (F3 F4 -> y7-y12) (F3 F4 <- F1 F2)" "" unitvariance "F1 F2 | F3 F4"
mata: te_case("4 predicted block", "F1 F2 | F3 F4", "1 2: 1 2 3 4 5 6 | 3 4: 7 8 9 10 11 12", 1)

import delimited using "fixtures/data/esem_i.csv", clear varnames(1) delimiters(",")
te_model "(F1 F2 -> y1-y6) (G -> y7-y9) (G <- F1 F2)" "" marker "F1 F2"
mata: te_case("4 metric(marker) outside factor", "F1 F2", "1 2: 1 2 3 4 5 6", 1)
tempname bm
quietly dwlsmv (F1 F2 -> y1-y6) (G -> y7-y9) (G <- F1 F2), efa(F1 F2) metric(marker)
te_ok "e(converged) == 1 & _b[y7:G] == 1" "4 metric(marker): the command converges, y7 is G's marker"

import delimited using "fixtures/data/case_E.csv", clear varnames(1) delimiters(",")
te_model "(F1 -> y1-y6)" "" unitvariance "F1"
mata: te_case("4 pure block, one factor", "F1", "1: 1 2 3 4 5 6", 0)
te_model "(F1 F2 -> y1-y6)" "" unitvariance "F1 F2"
mata: te_case("4 pure block, two factors", "F1 F2", "1 2: 1 2 3 4 5 6", 0)

* ---- 6  the order inside efa() ----
mata:
void te_order()
{
    struct dwlsmv_stage1 scalar st
    struct dwlsmv_parmap scalar p1, p2
    real colvector s1, s2
    real scalar a, b
    st = *findexternal("dwlsmv_m11_st")
    p1 = dwls_identify(subinstr(st_global("TE_CANON"), ";", char(10)), st.map)
    p2 = p1
    s1 = s2 = J(0, 1, .)
    a  = dwlsmv_efa_start(st, p1, st_global("TE_CANON"), "F1 F2", s1)
    b  = dwlsmv_efa_start(st, p2, st_global("TE_CANON"), "F2 F1", s2)
    te_ck(a == 0 & b == 0, "6: both orders give a start (" + strofreal(a) + ", " + strofreal(b) + ")")
    te_ck(rows(s1) == p1.npar & s1 == s2, "6: efa(F2 F1) starts where efa(F1 F2) does, exactly")
}
end
* captured, so that an order the routine refuses fails here and not by an abort
capture noisily mata: te_order()
te_ok "_rc == 0" "6: both orders are accepted"
* T3 in a scalar: a local holds decimal text and can lose the last bit (seen at 6 processors)
tempname L12 L21 t12
quietly dwlsmv (F1 F2 -> y1-y6), efa(F1 F2)
scalar `t12' = e(T3)
local i12 = e(iterations)
matrix `L12' = e(Lambda_b1)
ereturn clear
capture quietly dwlsmv (F1 F2 -> y1-y6), efa(F2 F1)
matrix `L21' = e(Lambda_b1)
te_ok "_rc == 0 & e(T3) == scalar(`t12') & e(iterations) == `i12' & mreldif(`L12', `L21') == 0" "6: the same fit through the command"

* ---- 5  the start of a one-item factor's paths, with a block ----
* a one-item outside factor G under metric(marker), predicting the block and an outside factor H; g is negatively
* related to f2 and to h. The echelon sets F2's direction by y2, which hardly loads on it, so F2's sign in the table
* is chance and the path's sign must follow it: opposite to the start loading of y5
clear
set seed 11
quietly set obs 2000
quietly {
    generate double g  = rnormal()
    generate double f1 = .5*g + rnormal()
    generate double f2 = -.5*g + rnormal()
    generate double h  = -.6*g + .8*rnormal()
    forvalues j = 1/8 {
        generate double l = cond(`j' <= 4, .8*f1 + .1*f2, .1*f1 + .8*f2) + .7*rnormal()
        generate byte y`j' = (l > 0) + (l > .8)
        drop l
    }
    forvalues j = 9/11 {
        generate byte y`j' = (.8*h + .6*rnormal() > 0)
    }
    generate double l = .8*g + .6*rnormal()
    generate byte y12 = (l > 0) + (l > .7)
}
local hof (F1 F2 -> y1-y8) (H -> y9-y11) (G -> y12) (F1 F2 H <- G)
te_model "`hof'" "" marker "F1 F2"
mata:
void te_hof(string scalar blk)
{
    struct dwlsmv_stage1 scalar st
    struct dwlsmv_parmap scalar par
    real colvector start, s2, thu, tab
    string rowvector fac
    real scalar i, sf, n7, nt, l5, k1, k2, kh
    st    = *findexternal("dwlsmv_m11_st")
    par   = dwls_identify(subinstr(st_global("TE_CANON"), ";", char(10)), st.map)
    start = s2 = thu = J(0, 1, .)
    sf    = dwlsmv_efa_start(st, par, st_global("TE_CANON"), blk, start)
    te_ck(sf == 0, "5: status 0")
    // a factor's number is its place on the canonical factor line, where G comes first here
    fac = tokens(substr(st_global("TE_CANON"), 1, strpos(st_global("TE_CANON"), ";") - 1))
    k1  = k2 = kh = 0
    for (i = 2; i <= cols(fac); i++) {
        if (fac[i] == "F1") {
            k1 = i - 1
        }
        if (fac[i] == "F2") {
            k2 = i - 1
        }
        if (fac[i] == "H") {
            kh = i - 1
        }
    }
    te_ck(fac[1] == "factor" & k1 > 0 & k2 > 0 & kh > 0, "5: premise, F1, F2 and H are on the factor line")
    tab = J(par.npar, 1, .)
    n7  = nt = 0
    l5  = .
    for (i = 1; i <= par.nall; i++) {
        if (par.ptype[i] == 1 & par.row[i] == 5 & par.col[i] == k2) {
            l5 = par.value[i]
        }
    }
    // negative with this seed (seen before asserting): from Module 3's positive default loadings F2's sign would be wrong
    te_ck(l5 < -.3, "5: premise, y5 loads negatively on F2 in the start (" + strofreal(l5) + ")")
    for (i = 1; i <= par.nall; i++) {
        if (par.free[i]) {
            tab[par.fidx[i]] = par.value[i]
            if (par.ptype[i] == 3) {
                // F1 +, F2 against y5's loading, H -
                if (par.row[i] == k1) {
                    n7 = n7 + (start[par.fidx[i]] == .7)
                }
                else if (par.row[i] == k2) {
                    n7 = n7 + (start[par.fidx[i]] == (l5 > 0 ? -.7 : .7))
                }
                else if (par.row[i] == kh) {
                    n7 = n7 + (start[par.fidx[i]] == -.7)
                }
                nt = nt + (abs(par.value[i]) == .7)
            }
        }
    }
    te_ck(n7 == 3 & nt == 0, "5: G's three paths start at .7 with the data's signs (" + strofreal(n7) + " do), and the table does not hold the .7")
    te_ck(sum(start :!= tab) == 3, "5: nothing else differs from the table")
    dwlsmv_fit_uls(st, par, s2, thu)
    te_ck(rows(s2) == par.npar & s2 == start, "5: the optimizer starts from the vector the rank was checked at")
}
te_hof("F1 F2")

// the vector handed to the optimizer itself, not the one dwlsmv_fit_uls() returns: dwlsmv_minimize() is
// replaced by a stub that records its start argument (D15c)
mata drop dwlsmv_minimize()
real scalar dwlsmv_minimize(real colvector s, real colvector w, struct dwlsmv_parmap scalar par,
                            struct dwlsmv_statmap vector maps, real colvector start,
                            string scalar evaltype, string scalar technique, real scalar maxiter,
                            real colvector theta, real scalar fmin, real scalar iter)
{
    external real colvector TE_S0
    TE_S0 = start
    theta = start
    fmin  = iter = 0
    return(1)
}
void te_hof1()
{
    struct dwlsmv_stage1 scalar st
    struct dwlsmv_parmap scalar par
    external real colvector TE_S0
    real colvector start, s2, thu
    real scalar sf
    st    = *findexternal("dwlsmv_m11_st")
    par   = dwls_identify(subinstr(st_global("TE_CANON"), ";", char(10)), st.map)
    start = s2 = thu = TE_S0 = J(0, 1, .)
    sf    = dwlsmv_efa_start(st, par, st_global("TE_CANON"), "F1 F2", start)
    dwlsmv_fit_uls(st, par, s2, thu)
    te_ck(sf == 0 & rows(TE_S0) == par.npar & TE_S0 == start, "5: the optimizer is handed the vector the rank was checked at")
}
te_hof1()
mata drop dwlsmv_minimize()
mata mlib index
end
quietly dwlsmv `hof', efa(F1 F2) metric(marker)
te_ok "e(converged) == 1" "5: the command converges"
* the rank check reads the vector AFTER the rule: a stub of the rule sets every path to 0 there, which makes
* Delta deficient (psi_GG and G's paths have no effect on any correlation), and the check must see it
te_model "`hof'" "" marker "F1 F2"
mata:
mata drop dwlsmv_hof_start()
real scalar dwlsmv_hof_start(struct dwlsmv_stage1 vector sts, struct dwlsmv_parmap scalar par, real colvector start)
{
    real scalar i
    for (i = 1; i <= par.nall; i++) {
        if (par.ptype[i] == 3 & par.free[i]) {
            start[par.fidx[i]] = 0
        }
    }
    return(3)
}
void te_hof0()
{
    struct dwlsmv_stage1 scalar st
    struct dwlsmv_parmap scalar par
    real colvector start
    real scalar sf
    st    = *findexternal("dwlsmv_m11_st")
    par   = dwls_identify(subinstr(st_global("TE_CANON"), ";", char(10)), st.map)
    start = J(0, 1, .)
    sf    = dwlsmv_efa_start(st, par, st_global("TE_CANON"), "F1 F2", start)
    te_ck(sf == 2, "5: a start made deficient by the rule's step is caught (status " + strofreal(sf) + ")")
}
te_hof0()
mata drop dwlsmv_hof_start()
mata mlib index
end

* ---- 7  the guards, called directly ----
import delimited using "fixtures/data/case_E.csv", clear varnames(1) delimiters(",")
te_model "(F1 F2 -> y1-y6)" "" unitvariance "F1 F2"
mata:
real scalar te_status(struct dwlsmv_stage1 scalar st)
{
    struct dwlsmv_parmap scalar par
    real colvector start
    par   = dwls_identify(subinstr(st_global("TE_CANON"), ";", char(10)), st.map)
    start = J(0, 1, .)
    return(dwlsmv_efa_start(st, par, st_global("TE_CANON"), "F1 F2", start))
}
void te_guards()
{
    struct dwlsmv_stage1 scalar st, sx
    real matrix R, A
    real scalar i
    st = *findexternal("dwlsmv_m11_st")
    te_ck(te_status(st) == 0, "7: control, status 0")
    // cause 1: a correlation that is missing
    sx = st
    sx.s[sx.map.T + 3] = .
    te_ck(te_status(sx) == 1, "7: a missing correlation is status 1")
    // cause 2: item 1 uncorrelated with every other item
    sx = st
    for (i = sx.map.T + 1; i <= sx.map.D; i++) {
        if (sx.map.var_i[i] == 1 | sx.map.var_j[i] == 1) {
            sx.s[i] = 0
        }
    }
    te_ck(te_status(sx) == 2, "7: an item uncorrelated with the others is status 2")
    // the parts: missing in, all missing out, no abort
    R = te_R(st)
    A = dwlsmv_efa_pf(R, 2)
    te_ck(rows(A) == 6 & cols(A) == 2 & !missing(A), "7: control, dwlsmv_efa_pf()")
    te_ck(!missing(dwlsmv_efa_ech(A)), "7: control, dwlsmv_efa_ech()")
    A[2, 1] = .
    te_ck(missing(dwlsmv_efa_ech(A)) == 12, "7: dwlsmv_efa_ech() with a missing value: all missing")
    R[4, 2] = R[2, 4] = .
    te_ck(missing(dwlsmv_efa_pf(R, 2)) == 12, "7: dwlsmv_efa_pf() with a missing value: all missing")
}
te_guards()

// 7b  the two internal guards of dwlsmv_efa_start(). They share rc 3498 with dwls_identify(), so that is run
// first and apart; which: 0 the control, 1 a list with a name that is no factor, 2 a table that is not echelon
void te_guard2(real scalar which)
{
    struct dwlsmv_stage1 scalar st
    struct dwlsmv_parmap scalar par
    real colvector start
    real scalar i
    st  = *findexternal("dwlsmv_m11_st")
    par = dwls_identify(subinstr(st_global("TE_CANON"), ";", char(10)), st.map)
    if (which == 2) {
        for (i = 1; i <= par.nall; i++) {
            if (par.ptype[i] == 1 & par.row[i] == 1 & par.col[i] == 2) {
                par.free[i] = 1
                par.fidx[i] = 1
            }
        }
    }
    start = J(0, 1, .)
    st_local("g2", "reached")
    (void) dwlsmv_efa_start(st, par, st_global("TE_CANON"), (which == 1 ? "F1 F9" : "F1 F2"), start)
}
end
forvalues g = 0/2 {
    local g2
    capture mata: te_guard2(`g')
    local rc = _rc
    te_ok `"`rc' == cond(`g' == 0, 0, 3498) & "`g2'" == "reached""' "7b: guard `g' (0 the control): rc `rc'"
}

* ---- 8  through the command ----
* item 1 exactly independent of the other six: each row of y2-y7 is paired with y1 = 0 and y1 = 1
clear
set seed 4
quietly {
    set obs 300
    generate double z = rnormal()
    forvalues j = 2/7 {
        generate byte y`j' = (.7*z + .7*rnormal() > 0)
    }
    expand 2
    sort z, stable
    by z: generate byte y1 = _n - 1
    drop z
    order y1 y2 y3 y4 y5 y6 y7
}
ereturn clear
te_run dwlsmv (F1 F2 -> y1-y7), efa(F1 F2)
te_ok "r(rc) == 3498" "8: rank deficient at the start is rc 3498 (rc `r(rc)')"
te_ok `""`e(cmd)'" == """' "8: nothing is posted"
te_marks
te_ok "r(sf) == 2 & r(rf) == 0" "8: dwlsmv_startfail is 2, dwlsmv_rotfail absent"
te_has 1 "cannot be used: at them the model's parameters cannot be told apart" "8: the message names the cause"
te_has 1 "This concerns the starting values, not whether the model is identified." "8: and what it is not"
te_has 0 "not identified" "8: the message does not say not identified"
te_has 0 "No starting values could be computed" "8: nor the other cause"
capture mata: st_local("left", strofreal(findexternal("dwlsmv_m11_st") != NULL))
te_ok "`left' == 0" "8: Module 11's externals are cleared"
* one factor fits on the same data, and entry drops both marks
mata: dwlsmv_rotfail = 1
te_marks
te_ok "r(sf) == 2 & r(rf) == 1" "8: premise, both marks set by hand"
quietly dwlsmv (F1 -> y1-y7), efa(F1)
te_ok "e(converged) == 1" "8: one factor fits these data"
te_marks
te_ok "r(sf) == 0 & r(rf) == 0" "8: an estimation call drops both marks on entry"
* a failed start leaves the earlier results in e() (no ereturn clear here, on purpose; D15c)
tempname t1 b1
scalar `t1' = e(T3)
matrix `b1' = e(b)
capture dwlsmv (F1 F2 -> y1-y7), efa(F1 F2)
local rc = _rc
te_marks
te_ok "`rc' == 3498 & r(sf) == 2" "8: premise, the second fit has no usable start (rc `rc')"
te_ok `""`e(cmd)'" == "dwlsmv" & "`e(efa_b1)'" == "F1" & e(T3) == scalar(`t1') & !missing(e(T3))"' "8: the earlier fit is still in e()"
local ok 0
capture local ok = (mreldif(`b1', e(b)) == 0)
te_ok "`ok'" "8: with its e(b)"
quietly dwlsmv (F1 -> y1-y7), efa(F1)
mata: dwlsmv_startfail = 2
quietly dwlsmv
te_marks
te_ok "r(sf) == 2" "8: a replay leaves the mark alone"
* also a fit without efa() drops it
quietly dwlsmv (F1 -> y1-y7), metric(unitvariance)
te_marks
te_ok "r(sf) == 0" "8: a fit without efa() drops it too"
* every item exactly uncorrelated: m = 1 stops too (built as specified; owner, 2026-12-24)
preserve
clear
quietly set obs 160
forvalues j = 1/5 {
    generate byte y`j' = mod(floor((_n - 1) / 2^(`j' - 1)), 2)
}
capture dwlsmv (F1 -> y1-y5), efa(F1)
local rc = _rc
te_marks
te_ok "`rc' == 3498 & r(sf) == 2" "8: all items uncorrelated, m = 1: rc 3498, dwlsmv_startfail 2 (rc `rc')"
* the same data through efacompare: every row fails, and no matrix but the table is returned (D15c)
return clear
capture quietly efacompare y1-y5, maxfactors(1)
local rc = _rc
local rm : r(matrices)
tempname TA
capture matrix `TA' = r(table)
te_ok "`rc' == 0 & el(`TA',1,3) == 4" "9: efacompare with no usable start in any row (rc `rc')"
te_ok `""`: list clean rm'" == "table""' "9: then r(Ev), r(R) and r(Rstatus) are not returned (`rm')"
restore
* a rotation failure sets its own mark only
import delimited using "fixtures/data/case_G.csv", clear varnames(1) delimiters(",")
quietly keep in 1/500
capture dwlsmv (F1 F2 F3 -> y1-y6), efa(F1 F2 F3)
local rc = _rc
te_marks
te_ok "`rc' == 3498 & r(sf) == 0 & r(rf) == 1" "8: a rotation failure sets dwlsmv_rotfail only (rc `rc')"

* ---- 9  efacompare ----
clear
set seed 4
quietly {
    set obs 300
    generate double z = rnormal()
    forvalues j = 2/7 {
        generate byte y`j' = (.7*z + .7*rnormal() > 0)
    }
    expand 2
    sort z, stable
    by z: generate byte y1 = _n - 1
    drop z
    order y1 y2 y3 y4 y5 y6 y7
}
tempname T
te_run efacompare y1-y7, maxfactors(2)
te_ok "r(rc) == 0" "9: efacompare continues past m = 2"
return clear
capture quietly efacompare y1-y7, maxfactors(2)
matrix `T' = r(table)
te_ok "el(`T',1,3) == 1 & el(`T',2,3) == 4" "9: m = 1 fitted, m = 2 status 4"
te_ok "el(`T',2,1) == 2 & el(`T',2,2) == 8 & missing(el(`T',2,4))" "9: m and df set, conv missing"
forvalues c = 5/16 {
    te_ok "missing(el(`T',2,`c'))" "9: column `c' is missing"
}
te_ok "!missing(el(`T',1,5)) & !missing(el(`T',1,7))" "9: the m = 1 row is shown in full"
te_has 1 "no start" "9: the row's label"
te_has 1 "No start (m = 2): no usable starting values could be computed" "9: the footnote"
te_has 1 "Largest residuals: m = 2 left out because they did not converge, rotation failed or there was no usable start." "9: the residual footnote"
te_has 0 "Rotation failed (m" "9: not the rotation footnote"
te_has 0 "Not converged (m" "9: not the convergence footnote"
te_has 0 "not identified" "9: does not say not identified"
* a different rc 3498 still stops the command, also with the mark left by an earlier call (the row program
* is private to efacompare.ado: drop the autoloaded copy and run the file)
capture program drop efacompare
capture program drop _efacompare_row
capture program drop _efacompare_show
quietly run src/ado/efacompare.ado
generate byte cst = 1
mata: dwlsmv_startfail = 2
capture _efacompare_row y2-y6 cst if 1, m(1) matname(`T')
te_ok "_rc == 3498" "9: a Stage 1 abort is not shown as a row"
drop cst
* m = 1 fails and m = 2 is fitted: dwlsmv_efa_pf() gives missing at m = 1 (cause 1, through the command)
import delimited using "fixtures/data/case_E.csv", clear varnames(1) delimiters(",")
mata:
void te_keep()
{
    external real matrix TE_A
    struct dwlsmv_stage1 scalar st
    st   = *findexternal("dwlsmv_m11_st")
    TE_A = dwlsmv_efa_pf(te_R(st), 2)
}
end
te_model "(F1 F2 -> y1-y6)" "" unitvariance "F1 F2"
mata:
te_keep()
mata drop dwlsmv_efa_pf()
real matrix dwlsmv_efa_pf(real matrix R, real scalar m)
{
    external real matrix TE_A
    return(m == 1 ? J(rows(R), 1, .) : TE_A)
}
end
ereturn clear
te_run dwlsmv (F1 -> y1-y6), efa(F1)
te_ok "r(rc) == 3498" "9: cause 1 is rc 3498 (rc `r(rc)')"
te_ok `""`e(cmd)'" == """' "9: cause 1 posts nothing"
te_marks
te_ok "r(sf) == 1 & r(rf) == 0" "9: cause 1 sets dwlsmv_startfail to 1"
te_has 1 "No starting values could be computed for the efa() loadings" "9: cause 1's message"
te_has 0 "cannot be used" "9: not cause 2's"
te_has 0 "not identified" "9: cause 1's message does not say not identified"
return clear
capture quietly efacompare y1-y6
local rc = _rc
matrix `T' = r(table)
te_ok "`rc' == 0" "9: efacompare continues past m = 1 (rc `rc')"
te_ok "el(`T',1,3) == 4 & el(`T',1,2) == 9 & el(`T',2,3) == 1 & !missing(el(`T',2,5))" "9: m = 1 status 4, m = 2 fitted"
* r(Ev), r(R) and r(Rstatus) then come from the m = 2 fit; the names are asserted before the values (D15c)
local rm : r(matrices)
local ok = `: list posof "Ev" in rm' & `: list posof "R" in rm' & `: list posof "Rstatus" in rm'
te_ok "`ok'" "9: r(Ev), r(R) and r(Rstatus) are returned when m = 1 fails (`rm')"
if `ok' {
    tempname V1 R1
    matrix `V1' = r(Ev)
    matrix `R1' = r(R)
    quietly dwlsmv (F1 F2 -> y1-y6), efa(F1 F2)
    te_ok "colsof(`V1') == 6 & mreldif(`V1', e(Ev)) == 0" "9: r(Ev) is the m = 2 fit's e(Ev)"
    te_ok "rowsof(`R1') == 6 & el(`R1', 1, 1) == 1 & !missing(el(`R1', 2, 1))" "9: r(R) is filled"
}
mata: mata drop dwlsmv_efa_pf()
mata: mata mlib index

* ---- 10  no retry with efa() ----
* natural: Case F, four factors, does not converge; the retry would have printed one of its two notes
import delimited using "fixtures/data/case_F.csv", clear varnames(1) delimiters(",")
te_run dwlsmv (F1 F2 F3 F4 -> y1-y9), efa(F1 F2 F3 F4)
te_ok "r(rc) == 0 & e(converged) == 0" "10: premise, Case F m = 4 does not converge"
te_has 0 "ULS starting values" "10: no retry note"
* metric() is marker by default, and marker recovery is never attempted with a block (Gate C; ledger C6-M48)
te_ok `""`e(recovery)'" == "none""' "10: no marker recovery with efa() (e(recovery) `e(recovery)')"
te_has 0 "recovery" "10: and no note on it"
* the advice of every efa() fit that does not converge, before the line that was there (owner, 2026-12-25)
te_has 1 "With efa(), this can mean more factors than the data support: try fewer factors. dwlsmv has no option for other starting values." "10: the message suggests fewer factors"
te_has 0 "Refit with" "10: no metric() advice when every factor is in the block"
te_ok `""`e(metric)'" == "unitvariance""' "10: e(metric) is unitvariance under the default metric(marker) (`e(metric)')"
* counted: a stub of dwlsmv_fit_retry()
mata:
mata drop dwlsmv_fit_retry()
struct dwlsmv_fit scalar dwlsmv_fit_retry(struct dwlsmv_stage1 vector sts, struct dwlsmv_parmap scalar par,
                                          real colvector first, real colvector second)
{
    external real scalar TE_K
    TE_K = TE_K + 1
    return(dwlsmv_fit_from(sts, par, first))
}
TE_K = 0
end
import delimited using "fixtures/data/esem_i.csv", clear varnames(1) delimiters(",")
quietly dwlsmv (F1 F2 -> y1-y6) (G -> y7-y9) (G <- F1 F2), efa(F1 F2)
quietly dwlsmv (F1 F2 -> y1-y6), efa(F1 F2)
mata: st_local("k", strofreal(TE_K))
te_ok "`k' == 0" "10: an efa() fit never reaches the retry (`k')"
quietly dwlsmv (F1 -> y1-y3) (F2 -> y4-y6), metric(unitvariance)
mata: st_local("k", strofreal(TE_K))
te_ok "`k' == 1" "10: a fit without efa() still does (`k')"
mata: mata drop dwlsmv_fit_retry()
mata: mata mlib index
* the command's own fit is given the new start: a stub of dwlsmv_fit_noretry() records the start of the table it
* is passed, then does what the routine does (D15c)
te_model "(F1 F2 -> y1-y6) (G -> y7-y9) (G <- F1 F2)" "" marker "F1 F2"
mata:
mata drop dwlsmv_fit_noretry()
struct dwlsmv_fit scalar dwlsmv_fit_noretry(struct dwlsmv_stage1 vector sts, struct dwlsmv_parmap scalar par)
{
    external real colvector TE_S1
    real colvector start, thu
    TE_S1 = dwlsmv_fit_start(sts, par)
    start = thu = J(0, 1, .)
    dwlsmv_fit_uls(sts, par, start, thu)
    return(dwlsmv_fit_from(sts, par, thu))
}
void te_want()
{
    struct dwlsmv_stage1 scalar st
    struct dwlsmv_parmap scalar par
    external real colvector TE_W1, TE_W0, TE_S1
    st    = *findexternal("dwlsmv_m11_st")
    par   = dwls_identify(subinstr(st_global("TE_CANON"), ";", char(10)), st.map)
    TE_W0 = dwlsmv_fit_start(st, par)
    TE_W1 = TE_S1 = J(0, 1, .)
    te_ck(dwlsmv_efa_start(st, par, st_global("TE_CANON"), "F1 F2", TE_W1) == 0, "10: a start for the comparison")
}
void te_got()
{
    external real colvector TE_W1, TE_W0, TE_S1
    te_ck(rows(TE_W1) > 0 & TE_W1 != TE_W0, "10: premise, the new start is not Module 3's")
    te_ck(rows(TE_S1) == rows(TE_W1) & TE_S1 == TE_W1, "10: the command's fit starts from the new start")
}
te_want()
end
capture quietly dwlsmv (F1 F2 -> y1-y6) (G -> y7-y9) (G <- F1 F2), efa(F1 F2)
te_ok "_rc == 0 & e(converged) == 1" "10: the command fits through the stub"
mata:
te_got()
mata drop dwlsmv_fit_noretry()
mata mlib index
end

adopath - "`here'/src/ado"
adopath - "`here'/build"
if $TE_NF {
    display as error _n "test_efa_start: $TE_NF of $TE_N check(s) failed"
    exit 9
}
display as result "test_efa_start: $TE_N checks passed: the start of an efa() block, its sign rule, its two failure causes, efacompare's status 4, and no retry"
exit 0
