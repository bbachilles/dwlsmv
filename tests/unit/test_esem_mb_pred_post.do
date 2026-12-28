*! Executed under StataMP 18 on 2026-12-21 and it passes (drafted by a read-only agent, reviewed, corrected and run by
*! the main session). After the first run: five checks read a local inside a helper program, where it does not exist
*! (fixed), and T2 to T4 were added. No tolerance was changed.
*!
*! Release D, session D13c: posting, display, replay and standardization of a fit with PREDICTED efa() blocks, through
*! the command (src/ado/dwlsmv.ado, dwlsmv_m11_efa_total.mata, dwlsmv_m11_std.mata).
*!
*! Checks (a fit that does not run counts ONE failure and its dependent checks are skipped):
*!   A  mbp mbc mbo mbg: posted e(b), e(V) against lavaan (tier 2) and Mplus (tier 3) by NAME, after each block's signed
*!      permutation: the comparison, alignment, tolerances and counts of tests/unit/test_esem_mb_pred.do check A
*!      (Q read from e(rot); "se_mb returns 0" is replaced by "e(V) posted, every nose 0").
*!   N  roles; which e(Psi_b<k>) exist; e(Psi_b<k>) against e(b)'s cov(e.,e.); e(Phi_b<k>) against the test's own
*!      total matrix (I-B)^-1 Psi (I-B)^-T built from e(b) by name with luinv.
*!   S  standardized: the test's own map (var(e.F) rows of predicted factors included), J V J' against Richardson
*!      central differences, exogenous blocks' loadings exactly raw, predicted ones not, the replayed table.
*!   D  display of mbp ("", se, ci), a K = 1 predicted block, a one-factor predicted block.
*!   R  replay after estimates save / ereturn clear / estimates use.
*!   P  the path model against the two-exogenous-block covariance model (the same fit; b2 rotates differently).
*!   Z  paths all fixed at 0; a feedback loop; error paths of dwlsmv_m11_efa_total().
*!   T  results set by hand, then replayed: the tie note of a predicted block (e(Lambda_b2) with identical columns); T2, the
*!      tie's key read from e(Psi_b3), not e(Phi_b3) (m = 3); T3, the note on an interval crossing 1; T4, the reason of
*!      code 4 (critical) in the predicted block.
*!
*! TOLERANCES, stated before any run:
*!   A   as test_esem_mb_pred.do: lavaan estimates 1e-5 + 1e-4 |b|, SEs 1e-8 + 1e-5 SE, covariances
*!       1e-8 + 1e-5 sqrt(V_ii V_jj); Mplus 1e-4 + 1e-3 |b| for all three; Q as an estimate; alignment second best > .1.
*!   N   e(Phi_b<k>): 1e-12 (1 + |Phi|) (two ways of inverting a unipotent I - B). e(Psi_b<k>): unit diagonal and lower
*!       triangle within 100 epsilon(1) (it is T'T), upper triangle EXACTLY e(b)'s. Non-vacuity of a predicted block:
*!       max |Phi - Psi| > .01, CHOSEN BEFORE THE RUN, not derived.
*!   S   estimates 1e-12 (1 + |g|); exogenous loadings ==; within-block covariances 1e-15 relative; predicted loadings:
*!       some |g - b| > 1e-3 (chosen before the run). J V J': the bound of test_esem_mb_post.do check E, unchanged
*!       (h = 1e-3, B_c = 10 (1.5 dg/h + T_c); floors max B_c <= 1e-6, tol_ii <= 1e-6 V*_ii, control > 10 tol).
*!   P   reldif / mreldif < 1e-6: test_esem_pathcov.do's tolerance and reason (one model in two parameterizations,
*!       two optimizer stopping points). b2's loadings differ by > 1e-3 after the best signed permutation (chosen
*!       before the run). rmsea_s identically 0 in both, or cfi_s identically 1 in both, is not checked (cannot fail).
*!   Z   e(Phi_b2) against e(Psi_b2): upper triangle exact, diagonal and lower triangle within 100 epsilon(1)
*!       (Psi's diagonal is T'T's, 1 to rounding; Phi's is set to 1).
*!
*! Exit 8 only if dwlsmv_m11_efa_total() is absent from the library; exit 9 on any failure; exit 0 on a pass.
*! Helpers copied from tests/unit/test_esem_mb_pred.do (tp_*) and test_esem_mb_post.do (tp_*), renamed tr_*.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16
clear all
set more off
set linesize 255

quietly do tools/build_mlib.do
local here `c(pwd)'
adopath ++ "`here'/build"
adopath ++ "`here'/src/ado"
mata: mata mlib index

capture mata: mata which dwlsmv_m11_efa_total()
if _rc {
    display as text "test_esem_mb_pred_post: dwlsmv_m11_efa_total() is not in the library; skipped"
    adopath - "`here'/src/ado"
    adopath - "`here'/build"
    exit 8
}

global TRM_mbp "(F1 F2 -> y1-y6) (F3 F4 -> y7-y12) (F3 F4 <- F1 F2), efa(F1 F2) efa(F3 F4) metric(unitvariance)"
global TRM_mbc "(F1 F2 -> y1-y6) (F3 F4 -> y7-y12) (F5 F6 F7 -> y13-y21) (F3 F4 <- F1 F2) (F5 F6 F7 <- F3 F4), efa(F1 F2) efa(F3 F4) efa(F5 F6 F7) epsilon(.001) metric(unitvariance)"
global TRM_mbo "(F1 F2 -> y1-y6) (F3 F4 -> y7-y12) (G -> y13-y15) (F1 F2 <- G) (F3 F4 <- F1 F2), efa(F1 F2) efa(F3 F4) metric(unitvariance)"
global TRM_mbg "(F1 F2 -> y1-y6) (G -> y7-y9) (F3 F4 -> y10-y15) (G <- F1 F2) (F3 F4 <- G), efa(F1 F2) efa(F3 F4) metric(unitvariance)"
global TRM_cov "(F1 F2 -> y1-y6) (F3 F4 -> y7-y12), efa(F1 F2) efa(F3 F4) metric(unitvariance)"
global TRM_k1  "(F1 F2 -> y1-y6) (G -> y13-y15) (F1 F2 <- G), efa(F1 F2)"
global TRM_one "(F1 F2 -> y1-y6) (F3 -> y7-y12) (F3 <- F1 F2), efa(F1 F2) efa(F3)"
global TRM_zero "(F1 F2 -> y1-y6) (F3 F4 -> y7-y12) (F3 F4 <- F1@0 F2@0), efa(F1 F2) efa(F3 F4) metric(unitvariance)"
global TRM_loop "(F1 F2 -> y1-y6) (F3 F4 -> y7-y12) (F3 F4 <- F1 F2) (F1 F2 <- F3 F4), efa(F1 F2) efa(F3 F4) metric(unitvariance)"

mata: TR_N = 0
mata: TR_NF = 0
mata: TR_CONDIB = 1
foreach s in lavaan mplus {
    foreach q in "" _vcov {
        import delimited using "fixtures/expected/`s'_esem_mb`q'.csv", ///
            clear varnames(1) delimiters(",") stringcols(_all)
        mata: TR_`s'`q' = st_sdata(., .)
    }
}

mata:

void tr_ok(string scalar lbl, real scalar cond)
{
    external real scalar TR_N, TR_NF

    TR_N = TR_N + 1
    // a missing cond is a failure (a missing is non-zero in Mata)
    if (!missing(cond) & cond != 0) {
        printf("{txt}  %s: ok\n", lbl)
    }
    else {
        printf("{err}  %s: FAILED\n", lbl)
        TR_NF = TR_NF + 1
    }
}

real scalar tr_same(real matrix x, real matrix y)
{
    if (rows(x) != rows(y) | cols(x) != cols(y)) {
        return(0)
    }
    if (rows(x) == 0 | cols(x) == 0) {
        return(1)
    }
    return(all((x :== y) :| ((x :>= .) :& (y :>= .))))
}

real scalar tr_pos(string rowvector v, string scalar x)
{
    real rowvector k

    k = selectindex(v :== x)
    if (length(k) == 0) {
        return(0)
    }
    return(k[1])
}

real scalar tr_col(string matrix stp, string scalar eq, string scalar nm)
{
    real colvector k

    k = selectindex((stp[., 1] :== eq) :& (stp[., 2] :== nm))
    if (rows(k) != 1) {
        return(0)
    }
    return(k)
}

string rowvector tr_ends(string scalar nm)
{
    string scalar inner, a, z
    real scalar c

    inner = substr(nm, 5, strlen(nm) - 5)
    c     = strpos(inner, ",")
    if (c == 0) {
        a = inner
        z = inner
    }
    else {
        a = substr(inner, 1, c - 1)
        z = substr(inner, c + 1, .)
    }
    if (substr(a, 1, 2) == "e.") {
        a = substr(a, 3, .)
    }
    if (substr(z, 1, 2) == "e.") {
        z = substr(z, 3, .)
    }
    return((a, z))
}

void tr_align(real matrix Lam, real matrix Lref, real matrix mL, real rowvector bc,
              real rowvector bperm, real rowvector bsg, real scalar dbest, real scalar dsec)
{
    real scalar m, ib, k, i, d, x, nc
    real colvector pc
    real rowvector s
    transmorphic info

    m     = cols(bc)
    dbest = .
    dsec  = .
    bperm = 1..m
    bsg   = J(1, m, 1)
    info  = cvpermutesetup((1::m))
    while ((pc = cvpermute(info)) != J(0, 1, .)) {
        for (ib = 0; ib < 2^m; ib++) {
            s = J(1, m, 1)
            for (k = 1; k <= m; k++) {
                s[k] = 1 - 2 * mod(floor(ib / 2^(k - 1)), 2)
            }
            d  = 0
            nc = 0
            for (k = 1; k <= m; k++) {
                for (i = 1; i <= rows(Lam); i++) {
                    if (mL[i, bc[k]]) {
                        x = abs(s[k] * Lam[i, bc[pc[k]]] - Lref[i, bc[k]])
                        nc++
                        if (x > d) {
                            d = x
                        }
                    }
                }
            }
            if (nc == 0) {
                continue
            }
            if (missing(dbest)) {
                dbest = d
                bperm = pc'
                bsg   = s
            }
            else if (d < dbest) {
                dsec  = dbest
                dbest = d
                bperm = pc'
                bsg   = s
            }
            else if (missing(dsec)) {
                dsec = d
            }
            else if (d < dsec) {
                dsec = d
            }
        }
    }
}

// each factor's block number, 0 for none
real rowvector tr_blkof(string rowvector fac, string rowvector blkl)
{
    real rowvector bo
    real scalar f, k

    bo = J(1, cols(fac), 0)
    for (f = 1; f <= cols(fac); f++) {
        for (k = 1; k <= cols(blkl); k++) {
            if (anyof(tokens(blkl[k]), fac[f])) {
                bo[f] = k
            }
        }
    }
    return(bo)
}

// the column of a covariance of two factors, either order, with or without "e."
real scalar tr_covcol(string matrix stp, string scalar a, string scalar z)
{
    real scalar c, r

    r = 0
    c = tr_col(stp, "/", "cov(" + a + "," + z + ")")
    r = r + c
    c = tr_col(stp, "/", "cov(" + z + "," + a + ")")
    r = r + c
    c = tr_col(stp, "/", "cov(e." + a + ",e." + z + ")")
    r = r + c
    c = tr_col(stp, "/", "cov(e." + z + ",e." + a + ")")
    return(r + c)
}

// Lambda, B, Psi of a table (b, stp) that holds every row; a factor without a variance row has psi_ff = 1
void tr_read(real rowvector b, string matrix stp, string rowvector ind, string rowvector fac,
             real matrix Lam, real matrix Bm, real matrix Psi)
{
    string rowvector pe
    real scalar i, r, c

    Lam = J(cols(ind), cols(fac), 0)
    Bm  = J(cols(fac), cols(fac), 0)
    Psi = I(cols(fac))
    for (i = 1; i <= cols(b); i++) {
        if (stp[i, 1] == "/") {
            pe = tr_ends(stp[i, 2])
            r  = tr_pos(fac, pe[1])
            c  = tr_pos(fac, pe[2])
            if (r > 0 & c > 0) {
                Psi[r, c] = b[i]
                Psi[c, r] = b[i]
            }
        }
        else if (tr_pos(ind, stp[i, 1]) > 0) {
            Lam[tr_pos(ind, stp[i, 1]), tr_pos(fac, stp[i, 2])] = b[i]
        }
        else if (tr_pos(fac, stp[i, 1]) > 0) {
            Bm[tr_pos(fac, stp[i, 1]), tr_pos(fac, stp[i, 2])] = b[i]
        }
    }
}
// the class of a column, from its names: "tau", "lam" (block loading), "pass", "phi" (within a block), "Boe", "Beo",
// "V" (path between blocks), "Peo", "Pkl", "var". k: its block (Boe: the predictor; V: the predicted); l: V's and
// Pkl's other block; o: the outside factor of Boe, Beo, Peo
string scalar tr_cls(string scalar e1, string scalar e2, string rowvector ind, string rowvector fac,
                     real rowvector bo, real scalar k, real scalar l, string scalar o)
{
    string rowvector pe
    real scalar a, z

    k = 0
    l = 0
    o = ""
    if (e1 != "/" & substr(e1, 1, 1) == "/") {
        return("tau")
    }
    if (tr_pos(ind, e1) > 0) {
        k = bo[tr_pos(fac, e2)]
        return(k > 0 ? "lam" : "pass")
    }
    if (e1 == "/") {
        pe = tr_ends(e2)
        if (tr_pos(ind, pe[1]) > 0) {
            return("pass")
        }
    }
    else {
        pe = (e1, e2)
    }
    a = bo[tr_pos(fac, pe[1])]
    z = bo[tr_pos(fac, pe[2])]
    if (e1 == "/" & pe[1] == pe[2]) {
        return("var")
    }
    if (a == 0 & z == 0) {
        return("pass")
    }
    k = a
    l = z
    if (a > 0 & z > 0) {
        return(e1 != "/" ? "V" : (a == z ? "phi" : "Pkl"))
    }
    l = 0
    if (a == 0) {
        k = z
        o = pe[1]
        return(e1 == "/" ? "Peo" : "Boe")
    }
    o = pe[2]
    return(e1 == "/" ? "Peo" : "Beo")
}

// ---- check A -----------------------------------------------------------------------------------------------
// a fixture label -> the column of nst and the sign (reference = sign x ours); pf[f], sg[f]: reference factor f is
// our factor pf[f] with sign sg[f]
void tr_lab(string scalar lab, string rowvector ind, string rowvector fac, real rowvector pf, real rowvector sg,
            string matrix nst, real scalar col, real scalar sgn)
{
    string scalar op, a, z
    real scalar c, ra, rz

    col = 0
    sgn = 1
    c   = strpos(lab, "|t")
    if (c > 0) {
        col = tr_col(nst, "/" + substr(lab, 1, c - 1), "cut" + substr(lab, c + 2, .))
        return
    }
    op = (strpos(lab, "=~") > 0 ? "=~" : (strpos(lab, "~~") > 0 ? "~~" : "~"))
    c  = strpos(lab, op)
    a  = substr(lab, 1, c - 1)
    z  = substr(lab, c + strlen(op), .)
    ra = tr_pos(fac, a)
    rz = tr_pos(fac, z)
    if (op == "=~" & ra > 0) {
        col = tr_col(nst, z, fac[pf[ra]])
        sgn = sg[ra]
    }
    else if (ra > 0 & rz > 0) {
        col = (op == "~" ? tr_col(nst, fac[pf[ra]], fac[pf[rz]]) : tr_covcol(nst, fac[pf[ra]], fac[pf[rz]]))
        sgn = sg[ra] * sg[rz]
    }
}

// ---- check A (test_esem_mb_pred.do's tp_checkA, fed the POSTED matrices) ------------------------------------------
string rowvector tr_blocks()
{
    string rowvector blk
    real scalar k

    blk = J(1, 0, "")
    for (k = 1; k <= st_numscalar("e(n_efa)"); k++) {
        blk = blk, st_global("e(efa_b" + strofreal(k) + ")")
    }
    return(blk)
}

string rowvector tr_fac()
{
    return(tokens(substr(tokens(st_global("e(canon)"), ";")[1], 8, .)))
}

// a column of e(rot) by name; 0 x 1 when absent
real colvector tr_rotv(string scalar nm)
{
    string matrix cs
    real scalar j

    cs = st_matrixcolstripe("e(rot)")
    j  = tr_pos(cs[., 2]', nm)
    if (j == 0) {
        return(J(0, 1, .))
    }
    return(st_matrix("e(rot)")[., j])
}

void tr_checkA(string scalar c)
{
    external string matrix TR_lavaan, TR_mplus, TR_lavaan_vcov, TR_mplus_vcov
    string matrix R, Z, nst
    string scalar tag, src, cl
    string rowvector ind, fac, blkl
    string colvector lb
    real matrix V, Lam, Bm, Psi, Lr, mL
    real rowvector rb, bo, pf, sg, bc, bp, bs, nz
    real colvector ix, col, sgn, est, se, vv, iv, jv, d, tol, touched, Qv, nose
    real scalar s, k, j, i, r, ta, tr, sa, sr, db, ds, cc, sc, w, n, q, kk, ll, okz
    string scalar o

    tag  = "A " + c
    fac  = tr_fac()
    ind  = tokens(st_global("e(indicators)"))
    blkl = tr_blocks()
    bo   = tr_blkof(fac, blkl)
    rb   = st_matrix("e(b)")
    nst  = st_matrixcolstripe("e(b)")
    V    = st_matrix("e(V)")
    Qv   = tr_rotv("Q")
    nose = tr_rotv("nose")
    tr_ok(tag + ": e(rot) has a Q and a nose per block, every nose 0",
          rows(Qv) == cols(blkl) & rows(nose) == cols(blkl) & all(nose :== 0))
    if (rows(Qv) != cols(blkl)) {
        return
    }
    tr_ok(tag + ": e(V) has e(b)'s size and stripes, exactly symmetric, no missing value",
          rows(V) == cols(rb) & cols(V) == cols(rb) & all(st_matrixcolstripe("e(V)") :== nst) &
          all(st_matrixrowstripe("e(V)") :== nst) & tr_same(V, V') & !missing(V))
    if (rows(V) != cols(rb) | cols(V) != cols(rb)) {
        return
    }
    tr_read(rb, nst, ind, fac, Lam, Bm, Psi)
    for (s = 1; s <= 2; s++) {
        src = (s == 1 ? "lavaan" : "Mplus")
        R   = (s == 1 ? TR_lavaan : TR_mplus)
        Z   = (s == 1 ? TR_lavaan_vcov : TR_mplus_vcov)
        R   = select(R, R[., 1] :== c)
        Z   = select(Z, Z[., 1] :== c)
        ta  = (s == 1 ? 1e-5 : 1e-4)
        tr  = (s == 1 ? 1e-4 : 1e-3)
        sa  = (s == 1 ? 1e-8 : 1e-4)
        sr  = (s == 1 ? 1e-5 : 1e-3)
        lb  = select(R[., 3], R[., 2] :== "est")
        est = strtoreal(select(R[., 4], R[., 2] :== "est"))
        n   = rows(lb)
        // the signed permutation of each block, from the loadings
        Lr  = J(cols(ind), cols(fac), 0)
        mL  = Lr
        for (i = 1; i <= n; i++) {
            q = strpos(lb[i], "=~")
            if (q > 0) {
                Lr[tr_pos(ind, substr(lb[i], q + 2, .)), tr_pos(fac, substr(lb[i], 1, q - 1))] = est[i]
                mL[tr_pos(ind, substr(lb[i], q + 2, .)), tr_pos(fac, substr(lb[i], 1, q - 1))] = 1
            }
        }
        pf = 1..cols(fac)
        sg = J(1, cols(fac), 1)
        for (k = 1; k <= cols(blkl); k++) {
            bc = selectindex(bo :== k)
            tr_align(Lam, Lr, mL, bc, bp, bs, db, ds)
            for (j = 1; j <= cols(bc); j++) {
                pf[bc[j]] = bc[bp[j]]
                sg[bc[j]] = bs[j]
            }
            tr_ok(tag + " " + src + " block " + strofreal(k) + ": alignment within the estimate row and unambiguous (" +
                  strofreal(db, "%9.2e") + ", second " + strofreal(ds, "%9.2e") + ")", db <= ta + tr & ds > .1)
            ix = selectindex((R[., 2] :== "rot") :& (R[., 3] :== "Q_b" + strofreal(k)))
            w  = strtoreal(R[ix[1], 4])
            tr_ok(tag + " " + src + " block " + strofreal(k) + ": Q agrees", abs(Qv[k] - w) <= ta + tr * w)
        }
        // estimates and SEs
        col = J(n, 1, 0)
        sgn = J(n, 1, 1)
        for (i = 1; i <= n; i++) {
            tr_lab(lb[i], ind, fac, pf, sg, nst, cc, sc)
            col[i] = cc
            sgn[i] = sc
        }
        tr_ok(tag + " " + src + ": every one of the " + strofreal(n) + " fixture parameters is a distinct column of e(b), and no free column is left over",
              all(col :> 0) & rows(uniqrows(col)) == n & n == sum(diagonal(V) :> 0))
        if (any(col :== 0)) {
            continue
        }
        d   = abs(rb[col]' :* sgn - est) :/ (ta :+ tr * abs(est))
        tr_ok(tag + " " + src + ": every estimate within the tier (worst ratio " + strofreal(max(d), "%9.2e") + ")",
              !missing(d) & max(d) <= 1)
        se = J(n, 1, .)
        for (i = 1; i <= n; i++) {
            ix    = selectindex((R[., 2] :== "se") :& (R[., 3] :== lb[i]))
            se[i] = strtoreal(R[ix[1], 4])
        }
        d = abs(sqrt(diagonal(V)[col]) - se) :/ (sa :+ sr * se)
        tr_ok(tag + " " + src + ": every SE within the tier's SE row (worst ratio " + strofreal(max(d), "%9.2e") + ")",
              !missing(d) & max(d) <= 1)
        // the covariance elements
        iv = J(rows(Z), 1, 0)
        jv = J(rows(Z), 1, 0)
        for (i = 1; i <= n; i++) {
            ix = selectindex(Z[., 2] :== lb[i])
            if (rows(ix) > 0) {
                iv[ix] = J(rows(ix), 1, i)
            }
            ix = selectindex(Z[., 3] :== lb[i])
            if (rows(ix) > 0) {
                jv[ix] = J(rows(ix), 1, i)
            }
        }
        vv = strtoreal(Z[., 4])
        okz = all(iv :> 0) & all(jv :> 0) & rows(Z) == n * (n + 1) / 2
        tr_ok(tag + " " + src + ": the covariance fixture is the whole lower triangle (" + strofreal(rows(Z)) + " elements)", okz)
        if (!okz) {
            continue
        }
        d   = J(rows(Z), 1, .)
        tol = (s == 1 ? 1e-8 :+ 1e-5 * (se[iv] :* se[jv]) : 1e-4 :+ 1e-3 * abs(vv))
        for (i = 1; i <= rows(Z); i++) {
            d[i] = abs(V[col[iv[i]], col[jv[i]]] * sgn[iv[i]] * sgn[jv[i]] - vv[i]) / tol[i]
        }
        tr_ok(tag + " " + src + ": every covariance element within the tier (worst ratio " + strofreal(max(d), "%9.2e") + ")",
              !missing(d) & max(d) <= 1)
        if (s == 2) {
            continue
        }
        // non-vacuity: path x loading elements above 100 tol, per block a path touches (nz: per block)
        nz      = J(1, cols(blkl), 0)
        touched = J(cols(blkl), 1, 0)
        for (i = 1; i <= rows(Z); i++) {
            for (q = 1; q <= 2; q++) {
                j  = (q == 1 ? iv[i] : jv[i])
                r  = (q == 1 ? jv[i] : iv[i])
                cl = tr_cls(nst[col[j], 1], nst[col[j], 2], ind, fac, bo, kk, ll, o)
                if (cl == "V" | cl == "Beo" | cl == "Boe") {
                    touched[kk] = 1
                    if (ll > 0) {
                        touched[ll] = 1
                    }
                    if (tr_cls(nst[col[r], 1], nst[col[r], 2], ind, fac, bo, k, cc, o) == "lam") {
                        if ((k == kk | k == ll) & abs(vv[i]) > 100 * tol[i]) {
                            nz[k] = nz[k] + 1
                        }
                    }
                }
            }
        }
        tr_ok(tag + " lavaan: non-vacuity, path x loading elements above 100 tol per block: " + invtokens(strofreal(nz)) + " (each >= 10)",
              all(touched) & all(nz :>= 10))
    }
}

// ---- check N ---------------------------------------------------------------------------------------------------------
// the test's own total matrix (I-B)^-1 Psi (I-B)^-T from e(b), by name. Every variance starts at missing: a block
// factor's is 1 (its psi_ff, not in e(b)), every other factor's must be in e(b). 0 x 0 when one is left missing
real matrix tr_total(string rowvector fac, string rowvector blkl)
{
    string matrix stp
    string rowvector pe
    real rowvector b
    real matrix B, Psi, Ai
    real scalar i, k, j, r, c
    string rowvector lab

    b   = st_matrix("e(b)")
    stp = st_matrixcolstripe("e(b)")
    B   = J(cols(fac), cols(fac), 0)
    Psi = J(cols(fac), cols(fac), 0)
    for (j = 1; j <= cols(fac); j++) {
        Psi[j, j] = .
    }
    for (k = 1; k <= cols(blkl); k++) {
        lab = tokens(blkl[k])
        for (j = 1; j <= cols(lab); j++) {
            r = tr_pos(fac, lab[j])
            if (r > 0) {
                Psi[r, r] = 1
            }
        }
    }
    for (i = 1; i <= cols(b); i++) {
        if (stp[i, 1] == "/") {
            pe = tr_ends(stp[i, 2])
            r  = tr_pos(fac, pe[1])
            c  = tr_pos(fac, pe[2])
            if (r > 0 & c > 0) {
                Psi[r, c] = b[i]
                Psi[c, r] = b[i]
            }
        }
        else {
            r = tr_pos(fac, stp[i, 1])
            c = tr_pos(fac, stp[i, 2])
            if (r > 0 & c > 0) {
                B[r, c] = b[i]
            }
        }
    }
    if (missing(Psi) | missing(B)) {
        return(J(0, 0, .))
    }
    Ai = luinv(I(cols(fac)) - B)
    return(Ai * Psi * Ai')
}

void tr_names(string scalar tag, string scalar roles)
{
    string matrix nst
    string rowvector fac, blkl, role, lab
    real rowvector b, ix
    real matrix Tot, Phi, P
    real scalar k, i, j, c, m, ok, nvar, nph

    fac  = tr_fac()
    blkl = tr_blocks()
    role = tokens(roles)
    b    = st_matrix("e(b)")
    nst  = st_matrixcolstripe("e(b)")
    tr_ok(tag + ": " + strofreal(cols(role)) + " blocks", cols(blkl) == cols(role))
    if (cols(blkl) != cols(role)) {
        return
    }
    nvar = 0
    for (k = 1; k <= cols(blkl); k++) {
        lab = tokens(blkl[k])
        for (j = 1; j <= cols(lab); j++) {
            nvar = nvar + (tr_col(nst, "/", "var(" + lab[j] + ")") > 0) + (tr_col(nst, "/", "var(e." + lab[j] + ")") > 0)
        }
    }
    tr_ok(tag + ": no block factor's variance is in e(b)", nvar == 0)
    Tot = tr_total(fac, blkl)
    tr_ok(tag + ": every factor's variance is filled in the test's own Psi", rows(Tot) == cols(fac))
    if (rows(Tot) != cols(fac)) {
        return
    }
    for (k = 1; k <= cols(blkl); k++) {
        lab = tokens(blkl[k])
        m   = cols(lab)
        ix  = J(1, m, 0)
        for (j = 1; j <= m; j++) {
            ix[j] = tr_pos(fac, lab[j])
        }
        Phi = st_matrix("e(Phi_b" + strofreal(k) + ")")
        ok  = 0
        if (rows(Phi) == m & cols(Phi) == m) {
            ok = all(st_matrixrowstripe("e(Phi_b" + strofreal(k) + ")")[., 2] :== lab') &
                 all(st_matrixcolstripe("e(Phi_b" + strofreal(k) + ")")[., 2] :== lab')
        }
        tr_ok(tag + " b" + strofreal(k) + ": e(Phi) is m x m with the efa() names on both stripes", ok)
        if (!ok) {
            continue
        }
        tr_ok(tag + " b" + strofreal(k) + " (" + role[k] + "): e(Phi) is the test's own total matrix, 1e-12 (1 + |Phi|)",
              !missing(Phi) & all(abs(Phi - Tot[ix, ix]) :<= 1e-12 :* (1 :+ abs(Phi))))
        if (role[k] != "predicted") {
            continue
        }
        P  = st_matrix("e(Psi_b" + strofreal(k) + ")")
        ok = 0
        if (rows(P) == m & cols(P) == m) {
            ok = all(st_matrixrowstripe("e(Psi_b" + strofreal(k) + ")")[., 2] :== lab') &
                 all(st_matrixcolstripe("e(Psi_b" + strofreal(k) + ")")[., 2] :== lab')
        }
        tr_ok(tag + " b" + strofreal(k) + ": e(Psi) is m x m with the efa() names on both stripes", ok)
        if (!ok) {
            continue
        }
        ok  = 1
        nph = 0
        for (i = 1; i <= m; i++) {
            if (abs(P[i, i] - 1) > 100 * epsilon(1)) {
                ok = 0
            }
            for (j = i + 1; j <= m; j++) {
                c = tr_col(nst, "/", "cov(e." + lab[i] + ",e." + lab[j] + ")") + tr_col(nst, "/", "cov(e." + lab[j] + ",e." + lab[i] + ")")
                if (c == 0) {
                    ok = 0
                }
                else {
                    nph++
                    if (P[i, j] != b[c]) {
                        ok = 0
                    }
                    if (abs(P[j, i] - b[c]) > 100 * epsilon(1)) {
                        ok = 0
                    }
                }
            }
        }
        tr_ok(tag + " b" + strofreal(k) + ": e(Psi) has unit diagonal and e(b)'s cov(e.,e.) exactly (" + strofreal(nph) + " of " + strofreal(m * (m - 1) / 2) + ")",
              !missing(P) & ok & nph == m * (m - 1) / 2)
        tr_ok(tag + " b" + strofreal(k) + ": non-vacuity, max |Phi - Psi| " + strofreal(max(abs(Phi - P)), "%9.2e") + " > .01 (chosen before the run)",
              !missing(Phi) & !missing(P) & max(abs(Phi - P)) > .01)
    }
}

// ---- check S: the test's own standardization map, with the var(e.F) rows -------------------------------------------
// (tp_smap, tp_cd, tp_fdj of test_esem_mb_post.do.) unitv: the block factors (psi_ff = 1, not posted); pv: the
// predicted blocks' factors, blocks in order, efa() order
real rowvector tr_smap(real rowvector b, string matrix stp, string rowvector ind, string rowvector fac,
                       string rowvector unitv, string rowvector pv, string matrix outst)
{
    external real scalar TR_CONDIB
    real matrix Lam, Bm, Ps, A, Phi
    real rowvector g, hasv, typ, r1, r2
    real colvector s, th
    string scalar eq, nm, inner, a, z
    real scalar q, nI, nF, c, i, j, p, f, np

    q    = cols(b)
    nI   = cols(ind)
    nF   = cols(fac)
    Lam  = J(nI, nF, 0)
    Bm   = J(nF, nF, 0)
    Ps   = J(nF, nF, 0)
    hasv = J(1, nF, 0)
    typ  = J(1, q, 0)
    r1   = J(1, q, 0)
    r2   = J(1, q, 0)
    outst = J(0, 2, "")
    for (c = 1; c <= q; c++) {
        eq = stp[c, 1]
        nm = stp[c, 2]
        if (eq == "/") {
            inner = substr(nm, 5, strlen(nm) - 5)
            p     = strpos(inner, ",")
            if (p == 0) {
                a = inner
                z = inner
            }
            else {
                a = substr(inner, 1, p - 1)
                z = substr(inner, p + 1, .)
            }
            if (substr(a, 1, 2) == "e.") {
                a = substr(a, 3, .)
            }
            if (substr(z, 1, 2) == "e.") {
                z = substr(z, 3, .)
            }
            if (anyof(ind, a)) {
                typ[c] = 5
                r1[c]  = tr_pos(ind, a)
                r2[c]  = tr_pos(ind, z)
                if (r1[c] == 0 | r2[c] == 0) {
                    return(J(1, 0, .))
                }
            }
            else {
                typ[c] = 3
                r1[c]  = tr_pos(fac, a)
                r2[c]  = tr_pos(fac, z)
                if (r1[c] == 0 | r2[c] == 0) {
                    return(J(1, 0, .))
                }
                Ps[r1[c], r2[c]] = b[c]
                Ps[r2[c], r1[c]] = b[c]
                if (r1[c] == r2[c]) {
                    hasv[r1[c]] = 1
                }
            }
        }
        else if (substr(eq, 1, 1) == "/") {
            typ[c] = 4
        }
        else if (anyof(ind, eq)) {
            typ[c] = 1
            r1[c]  = tr_pos(ind, eq)
            r2[c]  = tr_pos(fac, nm)
            if (r2[c] == 0) {
                return(J(1, 0, .))
            }
            Lam[r1[c], r2[c]] = b[c]
        }
        else {
            typ[c] = 2
            r1[c]  = tr_pos(fac, eq)
            r2[c]  = tr_pos(fac, nm)
            if (r1[c] == 0 | r2[c] == 0) {
                return(J(1, 0, .))
            }
            Bm[r1[c], r2[c]] = b[c]
        }
    }
    for (f = 1; f <= nF; f++) {
        if (!hasv[f]) {
            if (!anyof(unitv, fac[f])) {
                return(J(1, 0, .))
            }
            Ps[f, f] = 1
        }
    }
    A   = luinv(I(nF) - Bm)
    Phi = A * Ps * A'
    s   = sqrt(diagonal(Phi))
    th  = 1 :- rowsum((Lam * Phi) :* Lam)
    TR_CONDIB = cond(I(nF) - Bm)
    np = cols(pv)
    g  = J(1, q + np + nI, .)
    for (c = 1; c <= q; c++) {
        if (typ[c] == 1) {
            g[c] = b[c] * s[r2[c]]
        }
        else if (typ[c] == 2) {
            g[c] = b[c] * s[r2[c]] / s[r1[c]]
        }
        else if (typ[c] == 3) {
            if (r1[c] == r2[c]) {
                g[c] = Ps[r1[c], r1[c]] / Phi[r1[c], r1[c]]
            }
            else {
                g[c] = b[c] / sqrt(Ps[r1[c], r1[c]] * Ps[r2[c], r2[c]])
            }
        }
        else if (typ[c] == 4) {
            g[c] = b[c]
        }
        else {
            g[c] = b[c] / sqrt(th[r1[c]] * th[r2[c]])
        }
    }
    for (j = 1; j <= nI; j++) {
        g[q + np + j] = th[j]
    }
    for (j = 1; j <= np; j++) {
        f        = tr_pos(fac, pv[j])
        g[q + j] = 1 / Phi[f, f]
    }
    outst = stp \ J(np + nI, 2, "/")
    for (j = 1; j <= np; j++) {
        outst[q + j, 2] = "var(e." + pv[j] + ")"
    }
    for (j = 1; j <= nI; j++) {
        outst[q + np + j, 2] = "var(e." + ind[j] + ")"
    }
    return(g)
}

real rowvector tr_cd(real rowvector b, real scalar c, real scalar d, string matrix stp, string rowvector ind,
                     string rowvector fac, string rowvector unitv, string rowvector pv)
{
    real rowvector bp, bm, gp, gm
    string matrix st0

    bp    = b
    bm    = b
    bp[c] = b[c] + d
    bm[c] = b[c] - d
    gp    = tr_smap(bp, stp, ind, fac, unitv, pv, st0)
    gm    = tr_smap(bm, stp, ind, fac, unitv, pv, st0)
    return((gp - gm) / (2 * d))
}

real matrix tr_fdj(real rowvector b, string matrix stp, string rowvector ind, string rowvector fac,
                   string rowvector unitv, string rowvector pv, real matrix V, real scalar h, real rowvector Bc, real scalar dg)
{
    external real scalar TR_CONDIB
    real matrix Jm
    real rowvector g0, D1, D2, DR, Q1, DRq
    string matrix st0
    real scalar q, m, c

    g0 = tr_smap(b, stp, ind, fac, unitv, pv, st0)
    q  = cols(b)
    m  = cols(g0)
    Jm = J(m, q, 0)
    Bc = J(1, q, 0)
    dg = 100 * epsilon(1) * max((1, max(abs(g0)))) * max((1, TR_CONDIB))
    for (c = 1; c <= q; c++) {
        if (!(any(V[c, .] :!= 0) | any(V[., c] :!= 0))) {
            continue
        }
        D1  = tr_cd(b, c, h, stp, ind, fac, unitv, pv)
        D2  = tr_cd(b, c, 2 * h, stp, ind, fac, unitv, pv)
        Q1  = tr_cd(b, c, h / 2, stp, ind, fac, unitv, pv)
        DR  = (4 * D1 - D2) / 3
        DRq = (4 * Q1 - D1) / 3
        Jm[., c] = DR'
        Bc[c]    = 10 * (1.5 * dg / h + (16 / 15) * max(abs(DR - DRq)))
    }
    return(Jm)
}

// the posted e() and the matrices tr_bs, tr_Vs written by dwlsmv_m11_std()
void tr_stdcheck(string scalar tag)
{
    external real scalar TR_CONDIB
    string rowvector ind, fac, unitv, pv, blkl, bk, ee
    string matrix stp, sst, myst
    string scalar role
    real rowvector b, g, SB, Bc, ex
    real matrix V, SV, Jm, Ja, Va, Ba, tol, SVf, Jp, SVp, Rt, Phik
    real scalar q, nI, np, nq, K, k, c, i, j, r, ok, dg, h, worstg, worstv, nonv, cstar, best, ctrl, m, mt

    b    = st_matrix("e(b)")
    V    = st_matrix("e(V)")
    stp  = st_matrixcolstripe("e(b)")
    ind  = tokens(st_global("e(indicators)"))
    q    = cols(b)
    nI   = cols(ind)
    blkl = tr_blocks()
    K    = cols(blkl)
    fac  = tr_fac()
    unitv = J(1, 0, "")
    pv    = J(1, 0, "")
    for (k = 1; k <= K; k++) {
        unitv = unitv, tokens(blkl[k])
        if (st_global("e(efa_role_b" + strofreal(k) + ")") == "predicted") {
            pv = pv, tokens(blkl[k])
        }
    }
    np = cols(pv)
    nq = q + np + nI
    g  = tr_smap(b, stp, ind, fac, unitv, pv, myst)
    tr_ok(tag + ": the test's map reads every e(b) column; " + strofreal(np) + " predicted factors", cols(g) == nq & np > 0)
    if (cols(g) != nq) {
        return
    }
    SB  = st_matrix("tr_bs")
    sst = st_matrixcolstripe("tr_bs")
    SV  = st_matrix("tr_Vs")
    ok  = (cols(SB) == nq & rows(SV) == nq & cols(SV) == nq)
    if (ok) {
        ok = all(sst :== myst)
    }
    tr_ok(tag + ": e(b)'s columns, then var(e.F) of the predicted factors in order, then var(e.y), stripe exact", ok)
    if (!ok) {
        return
    }
    worstg = max(abs(g - SB) :/ (1 :+ abs(g)))
    tr_ok(tag + ": standardized estimates equal the test's own map, worst " + strofreal(worstg, "%9.2e") + " <= 1e-12",
          !missing(g) & !missing(SB) & worstg <= 1e-12)
    r = q
    for (k = 1; k <= K; k++) {
        bk   = tokens(blkl[k])
        role = st_global("e(efa_role_b" + strofreal(k) + ")")
        ex   = J(1, 0, .)
        for (c = 1; c <= q; c++) {
            if (anyof(ind, stp[c, 1]) & anyof(bk, stp[c, 2])) {
                ex = ex, c
            }
        }
        if (role == "exogenous") {
            tr_ok(tag + ": b" + strofreal(k) + " exogenous, " + strofreal(cols(ex)) + " standardized loadings equal e(b) EXACTLY",
                  cols(ex) > 0 & all(SB[ex] :== b[ex]))
        }
        else {
            tr_ok(tag + ": b" + strofreal(k) + " predicted, the standardized loadings are not the raw ones (some |diff| > 1e-3)",
                  cols(ex) > 0 & !missing(SB[ex]) & max(abs(SB[ex] - b[ex])) > 1e-3)
            Phik = st_matrix("e(Phi_b" + strofreal(k) + ")")
            m    = cols(bk)
            for (j = 1; j <= m; j++) {
                r++
                ok = 0
                if (rows(Phik) == m & cols(Phik) == m) {
                    mt = 1 / Phik[j, j]
                    ok = (!missing(mt) & !missing(SB[r]) & !missing(SV[r, r]))
                    if (ok) {
                        ok = (abs(SB[r] - mt) <= 1e-12 * (1 + abs(mt))) & SV[r, r] > 0
                    }
                }
                tr_ok(tag + ": var(e." + bk[j] + ") = 1 / Phi_ff of e(Phi_b" + strofreal(k) + "), SE > 0", ok)
            }
        }
        ex = J(1, 0, .)
        for (c = 1; c <= q; c++) {
            if (stp[c, 1] == "/" & substr(stp[c, 2], 1, 4) == "cov(") {
                ee = tr_ends(stp[c, 2])
                if (anyof(bk, ee[1]) & anyof(bk, ee[2])) {
                    ex = ex, c
                }
            }
        }
        tr_ok(tag + ": b" + strofreal(k) + ", the " + strofreal(cols(ex)) + " within-block covariances equal the raw ones (1e-15 relative)",
              cols(ex) == cols(bk) * (cols(bk) - 1) / 2 & all(abs(SB[ex] - b[ex]) :<= 1e-15 :* abs(b[ex])))
    }
    // J V J' against finite differences of the test's own map
    h   = 1e-3
    Jm  = tr_fdj(b, stp, ind, fac, unitv, pv, V, h, Bc, dg)
    Va  = abs(V)
    Ja  = abs(Jm)
    Ba  = J(rows(Jm), 1, 1) * Bc
    SVf = Jm * V * Jm'
    SVf = (SVf + SVf') / 2
    tol = Ba * Va * (Ja + Ba)' + Ja * Va * Ba' + 1000 * epsilon(1) * (Ja * Va * Ja')
    tol = (tol + tol') / 2
    Rt  = abs(SV - SVf) :/ (tol :+ (tol :== 0))
    worstv = max(Rt)
    tr_ok(tag + ": J V J' equals the finite-difference one, worst |dV| / tol " + strofreal(worstv, "%9.2e") + " <= 1 (max B_c " + strofreal(max(Bc), "%9.2e") + ", dg " + strofreal(dg, "%9.2e") + ")",
          !missing(SV) & !missing(SVf) & worstv <= 1)
    nonv = 1
    for (i = 1; i <= rows(SV); i++) {
        if (SV[i, i] > 0) {
            if (tol[i, i] > 1e-6 * SV[i, i]) {
                nonv = 0
            }
        }
    }
    tr_ok(tag + ": non-vacuity, max B_c <= 1e-6 and tol_ii <= 1e-6 V*_ii for every non-constant diagonal",
          max(Bc) <= 1e-6 & nonv)
    cstar = 0
    best  = 0
    for (c = 1; c <= q; c++) {
        if (any(V[c, .] :!= 0) | any(V[., c] :!= 0)) {
            if (sum(Ja[., c]) * sqrt(V[c, c]) > best) {
                best  = sum(Ja[., c]) * sqrt(V[c, c])
                cstar = c
            }
        }
    }
    ctrl = 0
    if (cstar > 0) {
        Jp = Jm
        Jp[., cstar] = 1.01 * Jm[., cstar]
        SVp = Jp * V * Jp'
        SVp = (SVp + SVp') / 2
        ctrl = max(abs(SVp - SVf) :/ (tol :+ (tol :== 0)))
    }
    tr_ok(tag + ": negative control, one J column x 1.01 moves J V J' by " + strofreal(ctrl, "%9.2e") + " x tol (> 10)", ctrl > 10)
}

// ---- log text (helpers of test_esem_mb_post.do) ------------------------------------------------------------------------
string colvector tr_load(string scalar fn)
{
    string colvector L
    real scalar i, a, z

    L = cat(fn)
    a = 0
    z = 0
    for (i = 1; i <= rows(L); i++) {
        if (strpos(L[i], "TPMARK_BEGIN") & !strpos(L[i], "display") & a == 0) {
            a = i
        }
        if (strpos(L[i], "TPMARK_END") & !strpos(L[i], "display")) {
            z = i
        }
    }
    if (a == 0 | z <= a + 1) {
        return(J(0, 1, ""))
    }
    return(L[|a + 1 \ z - 1|])
}

string scalar tr_join(string colvector L)
{
    if (rows(L) == 0) {
        return("")
    }
    return(invtokens(L', char(10)))
}

real scalar tr_cnt(string colvector L, string scalar ph)
{
    string scalar t
    real scalar n, p

    if (strlen(ph) == 0) {
        return(.)
    }
    t = tr_join(L)
    n = 0
    p = strpos(t, ph)
    while (p > 0) {
        n++
        t = substr(t, p + strlen(ph), .)
        p = strpos(t, ph)
    }
    return(n)
}

real scalar tr_cntline(string colvector L, string scalar s)
{
    if (rows(L) == 0) {
        return(0)
    }
    return(sum(strtrim(L) :== s))
}

string scalar tr_flat(string colvector L)
{
    if (rows(L) == 0) {
        return("")
    }
    return(stritrim(invtokens(strtrim(L)', " ")))
}

real scalar tr_fcnt(string colvector L, string scalar ph)
{
    return(tr_cnt(tr_flat(L), ph))
}

real scalar tr_printed(string colvector L, string scalar ttl, real matrix W, string colvector rn, real scalar lower)
{
    string rowvector t
    real scalar i, j, k, r, n, hit

    if (tr_cntline(L, ttl) != 1) {
        return(-1)
    }
    i = 1
    while (strtrim(L[i]) != ttl) {
        i++
    }
    n = 0
    for (r = 1; r <= rows(W); r++) {
        hit = 0
        // the matrix ends at its third rule: stop at the next title or after 4 + rows(W) + 3 lines
        for (k = i + 1; k <= min((rows(L), i + rows(W) + 7)); k++) {
            t = tokens(subinstr(L[k], "|", " | "))
            if (cols(t) > 2 & hit == 0) {
                if (t[1] == rn[r] & t[2] == "|") {
                    hit = k
                }
            }
        }
        if (hit > 0) {
            t = tokens(subinstr(L[hit], "|", " | "))
            for (j = 1; j <= (lower ? r : cols(W)); j++) {
                if (cols(t) >= 2 + j) {
                    n = n + (t[2 + j] == strtrim(strofreal(W[r, j], "%9.3f")))
                }
            }
        }
    }
    return(n)
}

real scalar tr_first(string colvector L, string scalar ph)
{
    real scalar i

    for (i = 1; i <= rows(L); i++) {
        if (strpos(L[i], ph) > 0) {
            return(i)
        }
    }
    return(0)
}

// the replayed standardized table: a var(e.F) row per predicted factor, a section per block factor in block order
void tr_stdlog(string scalar tag, string colvector L)
{
    string rowvector blkl, lab
    real scalar k, j, p, p0, ok

    blkl = tr_blocks()
    p0   = 0
    ok   = 1
    for (k = 1; k <= cols(blkl); k++) {
        lab = tokens(blkl[k])
        for (j = 1; j <= cols(lab); j++) {
            p = tr_first(L, "Loadings on " + lab[j])
            if (p <= p0) {
                ok = 0
            }
            p0 = p
            if (st_global("e(efa_role_b" + strofreal(k) + ")") == "predicted") {
                tr_ok(tag + ": the replayed table has the row var(e." + lab[j] + "), once", tr_cnt(L, "var(e." + lab[j] + ")") == 1)
            }
        }
    }
    tr_ok(tag + ": a section 'Loadings on F' for every block factor, in the order of b1..bK", ok)
}

// ---- check D ------------------------------------------------------------------------------------------------------------
// e(Psi_b2)'s SE matrix from dwlsmv_m11_efa_semat() against e(V) read by name
void tr_sepsi()
{
    real matrix SP, V
    string matrix stp
    real scalar c

    SP  = st_matrix("tr_SP")
    V   = st_matrix("e(V)")
    stp = st_matrixcolstripe("e(V)")
    c   = tr_col(stp, "/", "cov(e.F3,e.F4)")
    tr_ok("D semat: e(V) has the column cov(e.F3,e.F4) with a positive variance", c > 0)
    if (c == 0) {
        return
    }
    tr_ok("D semat: the SE matrix of the disturbance correlations is 2 x 2", rows(SP) == 2 & cols(SP) == 2)
    if (rows(SP) != 2 | cols(SP) != 2) {
        return
    }
    tr_ok("D semat: its off-diagonal elements are sqrt of e(V)'s diagonal at cov(e.F3,e.F4), exactly; diagonal missing",
          V[c, c] > 0 & SP[1, 2] == sqrt(V[c, c]) & SP[2, 1] == sqrt(V[c, c]) & missing(SP[1, 1]) & missing(SP[2, 2]))
}

// ---- check T and P helpers ------------------------------------------------------------------------------------------------
real scalar tr_coldiff()
{
    real matrix L

    L = st_matrix("e(Lambda_b2)")
    return(max(abs(L[., 1] - L[., 2])))
}

// b2's loadings of the two fits, after the best signed permutation of the columns
void tr_b2diff()
{
    real matrix A, B, mL
    real rowvector bp, bs
    real scalar db, ds

    A  = st_matrix("tr_La")
    B  = st_matrix("tr_Lb")
    if (rows(A) != rows(B) | cols(A) != cols(B) | rows(A) == 0) {
        tr_ok("P: e(Lambda_b2) has one shape in both fits", 0)
        return
    }
    mL = J(rows(A), cols(A), 1)
    tr_align(A, B, mL, 1..cols(A), bp, bs, db, ds)
    tr_ok("P: the rotated loadings of b2 differ between the path and the covariance fit, max |diff| after the best signed permutation " +
          strofreal(db, "%9.2e") + " > 1e-3", !missing(A) & !missing(B) & !missing(db) & db > 1e-3)
}

// Z: e(Phi_b2) against e(Psi_b2)
void tr_zphi()
{
    real matrix P, Q
    real scalar ok

    P  = st_matrix("e(Phi_b2)")
    Q  = st_matrix("e(Psi_b2)")
    ok = 0
    if (rows(P) == 2 & cols(P) == 2 & rows(Q) == 2 & cols(Q) == 2) {
        ok = (!missing(P) & !missing(Q))
        if (ok) {
            ok = P[1, 2] == Q[1, 2] & abs(P[2, 1] - Q[2, 1]) <= 100 * epsilon(1) & max(abs(diagonal(P) - diagonal(Q))) <= 100 * epsilon(1)
        }
    }
    tr_ok("Z: e(Phi_b2) equals e(Psi_b2) (upper exactly, the rest to 100 u)", ok)
}

end

* ---- Stata-level helpers --------------------------------------------------------------------------------------------
capture program drop tr_note
program tr_note
    args lbl ok
    mata: tr_ok(st_local("lbl"), `ok')
end

capture program drop tr_mchk
program tr_mchk
    gettoken lbl 0 : 0
    mata: st_local("trok", strofreal((`0')))
    tr_note "`lbl'" `trok'
end

* a command with its output captured between two marker lines into the Mata external TRL_<tag>; e() is kept
capture program drop tr_rep
program tr_rep, rclass
    gettoken tag 0 : 0
    tempfile lg
    quietly log using "`lg'", text replace name(trlog)
    noisily display "TPMARK_BEGIN"
    capture noisily `0'
    local rc = _rc
    noisily display "TPMARK_END"
    quietly log close trlog
    mata: TRL_`tag' = tr_load(st_local("lg"))
    return scalar rc = `rc'
end

capture program drop tr_data
program tr_data
    args c
    import delimited using "fixtures/data/esem_mb_`c'.csv", clear varnames(1) delimiters(",")
end

* ==================================================================================================================
* A, N, S. the four predicted cases, each fitted once
* ==================================================================================================================
local hasmbp 0
foreach c in mbp mbc mbo mbg {
    display as text _n "A, N, S: case `c'"
    tr_data `c'
    ereturn clear
    capture noisily quietly dwlsmv ${TRM_`c'}
    local rc = _rc
    tr_note "`c': the fit runs, rc 0 (rc `rc')" `=(`rc' == 0)'
    if `rc' != 0 {
        continue
    }
    estimates store trF_`c'
    if "`c'" == "mbp" local hasmbp 1
    local roles "exogenous predicted"
    local n1 "F1 F2"
    local n2 "F3 F4"
    local n3 ""
    if "`c'" == "mbc" {
        local roles "exogenous predicted predicted"
        local n3 "F5 F6 F7"
    }
    if "`c'" == "mbo" local roles "predicted predicted"
    local K : word count `roles'
    tr_note "N `c': e(n_efa) is `K'" `=(e(n_efa) == `K')'
    local emats : e(matrices)
    forvalues k = 1/`K' {
        local r : word `k' of `roles'
        tr_note "N `c': e(efa_b`k') is [`n`k'']" `=("`e(efa_b`k')'" == "`n`k''")'
        tr_note "N `c': e(efa_role_b`k') is `r'" `=("`e(efa_role_b`k')'" == "`r'")'
        tr_note "N `c': e(Phi_b`k') is in e(matrices)" `=(`: list posof "Phi_b`k'" in emats' > 0)'
        local has = (`: list posof "Psi_b`k'" in emats' > 0)
        tr_note "N `c': e(Psi_b`k') exists only for a predicted block (`r', exists `has')" `=(`has' == ("`r'" == "predicted"))'
    }
    capture noisily mata: tr_names("N `c'", "`roles'")
    if _rc {
        tr_note "N `c': the Mata check runs (rc `=_rc')" 0
    }
    capture confirm matrix e(V)
    local hv = (_rc == 0)
    tr_note "`c': e(V) is posted" `hv'
    if !`hv' {
        continue
    }
    capture noisily mata: tr_checkA("`c'")
    if _rc {
        tr_note "A `c': the Mata check runs (rc `=_rc')" 0
    }
    capture noisily mata: dwlsmv_m11_std("tr_bs", "tr_Vs", "tr_Cs")
    local rc = _rc
    tr_note "S `c': dwlsmv_m11_std runs on the posted results, rc 0 (rc `rc')" `=(`rc' == 0)'
    if `rc' == 0 {
        capture noisily mata: tr_stdcheck("S `c'")
        if _rc {
            tr_note "S `c': the Mata check runs (rc `=_rc')" 0
        }
    }
    tr_rep Es`c' dwlsmv, standardized
    local rc = r(rc)
    tr_note "S `c': dwlsmv, standardized (replay) runs, rc 0 (rc `rc')" `=(`rc' == 0)'
    if `rc' == 0 {
        mata: tr_stdlog("S `c'", TRL_Es`c')
    }
}

* ==================================================================================================================
* D. display
* ==================================================================================================================
display as text _n "D. display of mbp"
if `hasmbp' {
    quietly estimates restore trF_mbp
    local para "Block b2 is predicted: its disturbance variances are fixed at 1, and the correlations shown are those of the disturbances. The total variances and covariances of its factors are in e(Phi_b2)."
    local i 0
    foreach o in "" se ci {
        local ++i
        tr_rep D`i' dwlsmv, `o'
        tr_note "D mbp [`o']: the replay runs, rc 0" `=(r(rc) == 0)'
        tr_mchk "D mbp [`o']: heading of b1, without predicted" tr_cntline(TRL_D`i', "Block b1 (F1 F2)") == 1 & tr_cnt(TRL_D`i', "Block b1 (F1 F2): predicted") == 0
        tr_mchk "D mbp [`o']: heading of b2, predicted" tr_cntline(TRL_D`i', "Block b2 (F3 F4): predicted") == 1
        tr_mchk "D mbp [`o']: Factor correlations of b1 once" tr_cnt(TRL_D`i', "Factor correlations, block b1") == 1
        tr_mchk "D mbp [`o']: Disturbance correlations of b2 once" tr_cnt(TRL_D`i', "Disturbance correlations, block b2") == 1
        tr_mchk "D mbp [`o']: never factor correlations of b2" tr_cnt(TRL_D`i', "Factor correlations, block b2") == 0 & tr_cnt(TRL_D`i', "factor correlations, block b2") == 0
        tr_mchk "D mbp [`o']: cov(e.F3,e.F4) is not listed (the outside table is printed)" tr_cnt(TRL_D`i', "Parameters outside the blocks") == 1 & tr_cnt(TRL_D`i', "cov(e.F3,e.F4)") == 0
        mata: tr_ok("D mbp [`o']: the paragraph on the predicted block b2, once, none for b1", tr_fcnt(TRL_D`i', st_local("para")) == 1 & tr_cnt(TRL_D`i', "Block b1 is predicted") == 0)
    }
    mata: tr_ok("D mbp: the printed disturbance correlations are e(Psi_b2)'s, every cell", tr_printed(TRL_D1, "Disturbance correlations, block b2", st_matrix("e(Psi_b2)"), st_matrixrowstripe("e(Psi_b2)")[., 2], 1) == 3)
    tr_mchk "D mbp se: the two SE titles of the correlations" tr_cnt(TRL_D2, "Standard errors of the disturbance correlations, block b2") == 1 & tr_cnt(TRL_D2, "Standard errors of the factor correlations, block b1") == 1
    capture matrix drop tr_SL
    capture matrix drop tr_SP
    matrix tr_b = e(b)
    matrix tr_V = e(V)
    matrix tr_L = e(Lambda_b2)
    capture noisily mata: dwlsmv_m11_efa_semat("tr_b", "tr_V", "tr_L", "tr_SL", "tr_SP")
    local rc = _rc
    tr_note "D semat: dwlsmv_m11_efa_semat runs, rc 0 (rc `rc')" `=(`rc' == 0)'
    if `rc' == 0 {
        mata: tr_sepsi()
        mata: tr_ok("D mbp se: the printed SEs of the disturbance correlations are that matrix, every cell", tr_printed(TRL_D2, "Standard errors of the disturbance correlations, block b2", st_matrix("tr_SP"), st_matrixrowstripe("tr_SP")[., 2], 1) == 3)
    }
}

display as text _n "D. one block (K = 1), predicted, default metric"
tr_data mbo
ereturn clear
tr_rep Dk dwlsmv $TRM_k1
local rc = r(rc)
tr_note "D K=1: the fit runs, rc 0 (rc `rc')" `=(`rc' == 0)'
if `rc' == 0 {
    tr_note "D K=1: e(efa_role_b1) is predicted" `=("`e(efa_role_b1)'" == "predicted")'
    tr_mchk "D K=1: title Disturbance correlations once, no factor correlations, no block named" tr_cntline(TRL_Dk, "Disturbance correlations") == 1 & tr_cnt(TRL_Dk, "Factor correlations") == 0 & tr_cnt(TRL_Dk, "Block b1") == 0
    local para "The block is predicted: its disturbance variances are fixed at 1, and the correlations shown are those of the disturbances. The total variances and covariances of its factors are in e(Phi_b1)."
    mata: tr_ok("D K=1: the paragraph, once", tr_fcnt(TRL_Dk, st_local("para")) == 1)
    tr_mchk "D K=1: the header line on the metric" tr_cntline(TRL_Dk, "Metric: block factors at unit variance (predicted: residual); others: marker") == 1
}

display as text _n "D. a one-factor predicted block"
tr_data mbp
ereturn clear
tr_rep Do dwlsmv $TRM_one
local rc = r(rc)
tr_note "D one factor: the fit runs, rc 0 (rc `rc')" `=(`rc' == 0)'
if `rc' == 0 {
    tr_note "D one factor: e(efa_role_b2) is predicted" `=("`e(efa_role_b2)'" == "predicted")'
    tr_mchk "D one factor: heading" tr_cntline(TRL_Do, "Block b2 (F3): predicted; one factor, no rotation") == 1
    local emats : e(matrices)
    local has = (`: list posof "Psi_b2" in emats' > 0 & `: list posof "Phi_b2" in emats' > 0)
    tr_note "D one factor: e(Psi_b2) and e(Phi_b2) exist" `has'
    if `has' {
        tr_mchk "D one factor: e(Psi_b2) is 1 x 1 equal to 1" rows(st_matrix("e(Psi_b2)")) == 1 & cols(st_matrix("e(Psi_b2)")) == 1 & all(st_matrix("e(Psi_b2)") :== 1)
        tr_mchk "D one factor: e(Phi_b2) is 1 x 1 above 1" rows(st_matrix("e(Phi_b2)")) == 1 & cols(st_matrix("e(Phi_b2)")) == 1 & !missing(st_matrix("e(Phi_b2)")) & all(st_matrix("e(Phi_b2)") :> 1)
    }
    local para "Block b2 is predicted: its factor's disturbance variance is fixed at 1; its total variance is in e(Phi_b2)."
    mata: tr_ok("D one factor: the paragraph, once", tr_fcnt(TRL_Do, st_local("para")) == 1)
}

* ==================================================================================================================
* R. replay after estimates save / ereturn clear / estimates use
* ==================================================================================================================
display as text _n "R. replay of mbp"
if `hasmbp' {
    local o1 ""
    local o2 "se ci"
    local o3 "standardized"
    forvalues i = 1/3 {
        local o "`o`i''"
        quietly estimates restore trF_mbp
        tr_rep Ra`i' dwlsmv, `o'
        local rc1 = r(rc)
        tempfile esf0
        local esf "`esf0'.ster"
        quietly estimates save "`esf'", replace
        ereturn clear
        quietly estimates use "`esf'"
        tr_note "R [`o']: estimates use restored a dwlsmv fit" `=("`e(cmd)'" == "dwlsmv")'
        tr_rep Rb`i' dwlsmv, `o'
        local rc2 = r(rc)
        capture erase "`esf'"
        tr_note "R [`o']: both replays run, rc 0 (`rc1', `rc2')" `=(`rc1' == 0 & `rc2' == 0)'
        if `rc1' == 0 & `rc2' == 0 {
            mata: st_local("same", strofreal(rows(TRL_Ra`i') > 20 & rows(TRL_Ra`i') == rows(TRL_Rb`i')))
            if `same' {
                mata: st_local("same", strofreal(all(TRL_Ra`i' :== TRL_Rb`i')))
            }
            tr_note "R [`o']: line for line the same, more than 20 lines" `same'
        }
    }
}

* ==================================================================================================================
* P. the path model against the covariance model
* ==================================================================================================================
display as text _n "P. path against covariance, mbp data"
if `hasmbp' {
    quietly estimates restore trF_mbp
    local scl T3 p_T3 rmsea_s cfi_s tli_s srmr
    foreach s of local scl {
        scalar tr_a_`s' = e(`s')
    }
    scalar tr_a_df = e(df_T3)
    matrix tr_Ra = e(Resid)
    matrix tr_La = e(Lambda_b2)
    local ra : rownames tr_Ra
    local role_a "`e(efa_role_b2)'"
    local emats : e(matrices)
    local psi_a = (`: list posof "Psi_b2" in emats' > 0)
    tr_data mbp
    ereturn clear
    capture noisily quietly dwlsmv $TRM_cov
    local rc = _rc
    tr_note "P: the covariance fit runs, rc 0 (rc `rc')" `=(`rc' == 0)'
    if `rc' == 0 {
        tr_note "P: the same df exactly" `=(!missing(e(df_T3)) & e(df_T3) == scalar(tr_a_df))'
        foreach s of local scl {
            if "`s'" == "rmsea_s" & scalar(tr_a_`s') == 0 & e(`s') == 0 {
                display as text "  P: e(rmsea_s) is 0 in both fits; not checked"
                continue
            }
            if "`s'" == "cfi_s" & scalar(tr_a_`s') == 1 & e(`s') == 1 {
                display as text "  P: e(cfi_s) is 1 in both fits; not checked"
                continue
            }
            local d = reldif(scalar(tr_a_`s'), e(`s'))
            tr_note "P: e(`s') equal, reldif `=strofreal(`d', "%9.2e")' < 1e-6" `=(!missing(scalar(tr_a_`s')) & !missing(e(`s')) & `d' < 1e-6)'
        }
        matrix tr_Rb = e(Resid)
        local rb : rownames tr_Rb
        local conf = (rowsof(tr_Ra) == rowsof(tr_Rb) & colsof(tr_Ra) == colsof(tr_Rb) & "`ra'" == "`rb'")
        tr_note "P: e(Resid) has one shape and names" `conf'
        if `conf' {
            local d = mreldif(tr_Ra, tr_Rb)
            tr_note "P: e(Resid) equal, mreldif `=strofreal(`d', "%9.2e")' < 1e-6" `=(matmissing(tr_Ra) == 0 & matmissing(tr_Rb) == 0 & `d' < 1e-6)'
        }
        matrix tr_Lb = e(Lambda_b2)
        mata: tr_b2diff()
        tr_note "P: b2 is predicted in the path fit and exogenous in the covariance fit" `=("`role_a'" == "predicted" & "`e(efa_role_b2)'" == "exogenous")'
        local emats : e(matrices)
        tr_note "P: e(Psi_b2) in the path fit only" `=(`psi_a' == 1 & `: list posof "Psi_b2" in emats' == 0)'
    }
}

* ==================================================================================================================
* Z. paths fixed at 0; a feedback loop; errors of dwlsmv_m11_efa_total()
* ==================================================================================================================
display as text _n "Z. fixed-zero paths, feedback loop, error paths"
tr_data mbp
ereturn clear
capture noisily quietly dwlsmv $TRM_zero
local rc = _rc
tr_note "Z: the fit with every path fixed at 0 runs, rc 0 (rc `rc')" `=(`rc' == 0)'
if `rc' == 0 {
    tr_note "Z: e(efa_role_b2) is predicted" `=("`e(efa_role_b2)'" == "predicted")'
    mata: tr_zphi()
    capture matrix drop tr_bz
    capture noisily mata: dwlsmv_m11_std("tr_bz", "tr_Vz", "tr_Cz")
    local rc2 = _rc
    tr_note "Z: dwlsmv_m11_std runs, rc 0 (rc `rc2')" `=(`rc2' == 0)'
    if `rc2' == 0 {
        local nz : colnames tr_bz
        tr_note "Z: the standardized matrix has var(e.y1) but no var(e.F3) or var(e.F4) row" `=(`: list posof "var(e.y1)" in nz' > 0 & `: list posof "var(e.F3)" in nz' == 0 & `: list posof "var(e.F4)" in nz' == 0)'
    }
}
ereturn clear
capture noisily dwlsmv $TRM_loop
local rc = _rc
tr_note "Z: a feedback loop between the blocks, rc 3498 exactly (rc `rc')" `=(`rc' == 3498)'
tr_note "Z: nothing posted after it, e(cmd) is empty" `=("`e(cmd)'" == "")'
if `hasmbp' {
    quietly estimates restore trF_mbp
    matrix tr_eb = e(b)
    matrix tr_px1 = e(Phi_b1)
    matrix tr_px2 = e(Phi_b2)
    local roles1 "exogenous predicted"
    local roles2 "predicted"
    local roles3 "exogenous weird"
    forvalues e = 1/3 {
        capture mata: dwlsmv_m11_efa_total("tr_eb", st_global("e(canon)"), "F1 F2 | F3 F4", "`roles`e''", "tr_px", "tr_qx")
        local rc = _rc
        local want = cond(`e' == 1, 0, 3498)
        tr_note "Z: dwlsmv_m11_efa_total with roles [`roles`e''], rc `want' exactly (rc `rc')" `=(`rc' == `want')'
        matrix tr_px2 = e(Phi_b2)
    }
}
capture estimates restore trF_mbo
if _rc == 0 {
    * D15b: a factor variance missing from the table is refused; the same table with it runs
    matrix tr_eb = e(b)
    matrix tr_px1 = e(Phi_b1)
    matrix tr_px2 = e(Phi_b2)
    capture mata: dwlsmv_m11_efa_total("tr_eb", st_global("e(canon)"), "F1 F2 | F3 F4", "predicted predicted", "tr_px", "tr_qx")
    local rc = _rc
    matrix tr_px1 = e(Phi_b1)
    matrix tr_px2 = e(Phi_b2)
    mata: st_matrix("tr_ec", select(st_matrix("tr_eb"), st_matrixcolstripe("tr_eb")[., 2]' :!= "var(G)"))
    mata: st_matrixcolstripe("tr_ec", select(st_matrixcolstripe("tr_eb"), st_matrixcolstripe("tr_eb")[., 2] :!= "var(G)"))
    capture mata: dwlsmv_m11_efa_total("tr_ec", st_global("e(canon)"), "F1 F2 | F3 F4", "predicted predicted", "tr_px", "tr_qx")
    local rc2 = _rc
    tr_note "Z: the table without var(G) (one column fewer) is refused, rc 3498 (rc `rc2'); with it rc 0 (rc `rc')" `=(`rc' == 0 & `rc2' == 3498 & colsof(tr_ec) == colsof(tr_eb) - 1)'
}
else tr_note "Z: the mbo fit is restored" 0

* ==================================================================================================================
* X. shapes the four fixtures do not have (D15b review): checks N and S, which read e() alone, on
*   x1  K = 1, two outside predictors, marker metric, efa() names out of factor order, residual
*       covariances
*   x2  a chain of four, b1 -> G -> b2 -> H, with the disturbances of G and b2 covarying (marker metric)
*   x3  an exogenous outside factor at a marker, covarying with the exogenous block, predicting b2 beside it
* ==================================================================================================================
display as text _n "X. other shapes: totals and standardization"
local x1d mbo
local x1r predicted
local x1 "(F1 F2 -> y1-y6) (G -> y13-y15) (H -> y7-y9) (F1 F2 <- G H), efa(F2 F1) cov(e.y2*e.y8 e.y3*e.y13)"
* x2 has no fixture: b1 -> G -> b2 -> H with cov(e.G,e.F3), cov(e.G,e.F4), 18 items of four categories, N = 5000
capture program drop tr_sim2
program tr_sim2
    drop _all
    set seed 20261225
    quietly set obs 5000
    generate double F1 = rnormal()
    generate double F2 = .3 * F1 + sqrt(1 - .09) * rnormal()
    generate double u  = rnormal()
    generate double G  = .5 * F1 + .4 * F2 + u
    generate double F3 = .6 * G + .3 * u + sqrt(1 - .09) * rnormal()
    generate double F4 = .4 * G - .2 * u + sqrt(1 - .04) * rnormal()
    generate double H  = .5 * F3 + .3 * F4 + rnormal()
    local j 0
    foreach f in F1 F1 F1 F2 F2 F2 F3 F3 F3 F4 F4 F4 G G G H H H {
        local ++j
        quietly summarize `f'
        generate double z = .8 * (`f' - r(mean)) / r(sd) + .6 * rnormal()
        generate byte y`j' = (z > -.7) + (z > 0) + (z > .7)
        drop z
    }
    keep y*
end
local x2d sim2
local x2r "exogenous predicted"
local x2 "(F1 F2 -> y1-y6) (G -> y13-y15) (F3 F4 -> y7-y12) (H -> y16-y18) (G <- F1 F2) (F3 F4 <- G) (H <- F3 F4), cov(e.G*e.F3 e.G*e.F4) efa(F1 F2) efa(F3 F4)"
local x3d mbg
local x3r "exogenous predicted"
local x3 "(F1 F2 -> y1-y6) (G -> y7-y9) (F3 F4 -> y10-y15) (F3 F4 <- F1 F2 G), efa(F1 F2) efa(F3 F4)"
forvalues x = 1/3 {
    if "`x`x'd'" == "sim2" tr_sim2
    else tr_data `x`x'd'
    ereturn clear
    capture noisily quietly dwlsmv `x`x''
    local rc = _rc
    capture confirm matrix e(V)
    local ok = (`rc' == 0 & _rc == 0)
    tr_note "X x`x': the fit runs and posts e(V) (rc `rc')" `ok'
    if !`ok' continue
    tr_note "X x`x': converged" `=(e(converged) == 1)'
    capture noisily mata: tr_names("X x`x'", "`x`x'r'")
    if _rc tr_note "X x`x': check N runs (rc `=_rc')" 0
    capture noisily mata: dwlsmv_m11_std("tr_bs", "tr_Vs", "tr_Cs")
    local rc = _rc
    tr_note "X x`x': dwlsmv_m11_std runs, rc 0 (rc `rc')" `=(`rc' == 0)'
    if `rc' == 0 {
        capture noisily mata: tr_stdcheck("X x`x'")
        if _rc tr_note "X x`x': check S runs (rc `=_rc')" 0
    }
    if `x' == 2 {
        * the outside table lists the covariances between G's and b2's disturbances; the metric line, b2 only predicted
        tr_rep X2 dwlsmv
        tr_mchk "X x2: the covariances of G's disturbance with b2's are listed, once each" (tr_cnt(TRL_X2, "cov(e.G,e.F3)") + tr_cnt(TRL_X2, "cov(e.F3,e.G)") == 1) & (tr_cnt(TRL_X2, "cov(e.G,e.F4)") + tr_cnt(TRL_X2, "cov(e.F4,e.G)") == 1)
        tr_mchk "X x2: the header line on the metric, the predicted block not the first" tr_cntline(TRL_X2, "Metric: block factors at unit variance (predicted: residual); others: marker") == 1
        tr_rep X2s dwlsmv, standardized
        tr_mchk "X x2: the standardized block list marks b2 as predicted" tr_fcnt(TRL_X2s, "Blocks: b1 (F1 F2), b2 (F3 F4; predicted)") == 1
    }
}

* ==================================================================================================================
* T. the tie note of a predicted block
* ==================================================================================================================
display as text _n "T. tie note"
capture program drop tr_tie
program tr_tie, eclass
    tempname L
    matrix `L' = e(Lambda_b2)
    matrix `L'[1, 2] = `L'[1..., 1]
    ereturn matrix Lambda_b2 = `L'
end
if `hasmbp' {
    quietly estimates restore trF_mbp
    tr_mchk "T: before, the two columns of e(Lambda_b2) differ" tr_coldiff() > .01
    tr_rep T0 dwlsmv
    tr_mchk "T: before, no tie note" tr_cnt(TRL_T0, " tie on the statistic") == 0
    tr_tie
    tr_mchk "T: after, the two columns are identical" tr_coldiff() == 0
    tr_rep T1 dwlsmv
    tr_note "T: the replay runs, rc 0" `=(r(rc) == 0)'
    tr_mchk "T: the note names b2's factors, once" tr_cntline(TRL_T1, "Block b2: factors F3 and F4 tie on the statistic that orders the factors.") == 1
    tr_mchk "T: Their loadings and disturbance correlations are identical, once" tr_cntline(TRL_T1, "Their loadings and disturbance correlations are identical.") == 1
}

* T2. m = 3 (mbc, block b3): columns 1 and 2 of Lambda identical, Psi unchanged by swapping them, Phi changed by it. Read from
* Psi nothing decides (key 0); read from Phi key 4 would. T3: a disturbance correlation of .999. T4: code 4 in b2's row.
capture program drop tr_seta
program tr_seta, eclass
    args what
    tempname X
    if "`what'" == "t2" {
        matrix `X' = e(Lambda_b3)
        matrix `X'[1, 2] = `X'[1..., 1]
        ereturn matrix Lambda_b3 = `X'
        matrix `X' = e(Psi_b3)
        matrix `X'[3, 2] = `X'[3, 1]
        matrix `X'[2, 3] = `X'[3, 1]
        ereturn matrix Psi_b3 = `X'
    }
    if "`what'" == "t5" {
        matrix `X' = e(Lambda_b3)
        matrix `X'[1, 2] = `X'[1..., 1]
        ereturn matrix Lambda_b3 = `X'
    }
    if "`what'" == "t3" {
        matrix `X' = e(Psi_b2)
        matrix `X'[1, 2] = .999
        matrix `X'[2, 1] = .999
        ereturn matrix Psi_b2 = `X'
    }
    if "`what'" == "t4" {
        matrix `X' = e(rot)
        matrix `X'[rownumb(`X', "b2"), colnumb(`X', "nose")] = 4
        ereturn matrix rot = `X'
    }
end
capture estimates restore trF_mbc
local rc = _rc
tr_note "T2: the mbc fit is restored" `=(`rc' == 0)'
if `rc' == 0 {
    tr_seta t2
    local ph1 = el(e(Phi_b3), 3, 1)
    local ph2 = el(e(Phi_b3), 3, 2)
    tr_note "T2: non-vacuity, Phi's rows of the tied factors differ (> .001, chosen before the run)" `=(!missing(`ph1', `ph2') & abs(`ph1' - `ph2') > .001)'
    tr_rep T2 dwlsmv
    tr_mchk "T2: the note names b3's tied factors, once" tr_cntline(TRL_T2, "Block b3: factors F5 and F6 tie on the statistic that orders the factors.") == 1
    tr_mchk "T2: nothing decides: identical loadings and disturbance correlations" tr_cntline(TRL_T2, "Their loadings and disturbance correlations are identical.") == 1 & tr_cnt(TRL_T2, "They are ordered by") == 0
}
capture estimates restore trF_mbc
if _rc == 0 {
    tr_seta t5
    tr_rep T5 dwlsmv
    tr_mchk "T5 (D15b): identical loadings only: the note names the disturbance correlations as what orders them" tr_cntline(TRL_T5, "They are ordered by their disturbance correlations; their loadings are identical.") == 1 & tr_cnt(TRL_T5, "by their factor correlations") == 0
}
if `hasmbp' {
    quietly estimates restore trF_mbp
    tr_seta t3
    tr_rep T3 dwlsmv, ci
    tr_mchk "T3: the note on the interval says disturbance correlation, once" tr_cntline(TRL_T3, "The Wald interval of a disturbance correlation is printed as computed;") == 1 & tr_cnt(TRL_T3, "interval of a factor correlation") == 0
    quietly estimates restore trF_mbp
    tr_seta t4
    tr_rep T4 dwlsmv
    tr_mchk "T4: the heading of b2 says predicted and has the flag" tr_cntline(TRL_T4, "Block b2 (F3 F4): predicted; degenerate rotation (see the end)") == 1
    tr_mchk "T4: the reason names the disturbance correlations of the block" tr_fcnt(TRL_T4, "read the rotated loadings and disturbance correlations of this block with caution") == 1
}

* ---- end ----------------------------------------------------------------------------------------------------------
foreach c in mbp mbc mbo mbg {
    capture estimates drop trF_`c'
}
mata: st_local("trn", strofreal(TR_N))
mata: st_local("trf", strofreal(TR_NF))
adopath - "`here'/src/ado"
adopath - "`here'/build"
display as text _n "test_esem_mb_pred_post: `trn' checks, `trf' failures"
if `trf' > 0 {
    display as error "test_esem_mb_pred_post: `trf' check(s) FAILED"
    exit 9
}
display as result "test_esem_mb_pred_post: all checks passed"
exit 0
