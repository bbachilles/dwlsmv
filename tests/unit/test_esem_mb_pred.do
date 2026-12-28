*! Release D, session D13b (2026-12-21): PREDICTED efa() blocks, rotation and covariance, Mata only, from hand-written
*! canonical texts (through dwlsmv.ado: test_esem_mb_pred_post.do, D13c). dwlsmv_m11_efa_rotate_mb() and
*! dwlsmv_m11_efa_se_mb(); derivation ES-MB5 and ES-MB6; spec Module 12, Release D, Rotation, ES6, Inference.
*!
*! Checks:
*!   A  the four predicted D8 cases mbp mbc mbo mbg against lavaan (tier 2) and Mplus (tier 3): every rotated
*!      estimate, every SE and every covariance element of the fixture, matched by NAME after each block's signed
*!      permutation (found from the loadings; a path into and out of a block takes both signs), and each block's Q.
*!      epsilon: .0001, mbc .001 in every block (D9, choice 1).
*!   B  production's J against finite differences of the ROTATION, nine cases: mbp (different eps per block), mbc
*!      (a chain, m = 2, 2, 3), mbo (an exogenous predictor), mbg (an ENDOGENOUS outside factor between the blocks),
*!      mbgE (mbg plus the covariances of G's disturbance with block 2's), mbW (two predicted blocks with free
*!      disturbance covariances), mbY (three endogenous outside factors: a free psi_oo, paths B_oo into
*!      endogenous outside factors, block disturbances with an outside disturbance), m1a and m1b (a block of one
*!      factor predicting, or predicted by, a block of two). mbY and mbgE exercise the rows D6 derived but did not
*!      exercise (noted 2026-12-16). Per case also: identity rows exact, the zero pattern of the path rows,
*!      V = J Vu J', and a negative control per row class.
*!   C  order: the predicted block declared FIRST; mbc's blocks in the order 3, 1, 2; efa(F2 F1) and efa(F4 F3).
*!   D  sigma: the rotated table implies the echelon table's correlations; phistem<k> is the DISTURBANCE
*!      correlation matrix (unit diagonal, equal to e(b)'s /cov(e.,e.)), and the total Phi_kk is not (non-vacuity).
*!   E  key 5 of a predicted block: paths in, then paths out, then covariances (dwlsmv_m11_efa_key5ord()), and
*!      through the loop with a stub of dwlsmv_geomin() that returns an exact tie.
*!   F  rc 3498 exactly: a path within a block, and a covariance of an exogenous factor with an error term, in
*!      rotate_mb, in se_mb and in se_mb's classifier alone; code 6 in a predicted block only.
*!
*! Executed under StataMP 18 on 2026-12-21: 275 of 275. mbY was changed after its first run: without the path H <- G
*! the fit did not converge. No tolerance was changed.
*!
*! The test's table map is the generic product of ES-MB5(a), Lambda M^-1, M B M^-1, M Psi M' with one full M
*! (derivation mb_rot_generic), not production's class-by-class formulas. The re-rotation, its step, and its bound
*! are test_esem_mb_se.do's check B (derived in that header, unchanged: h = .01 sqrt(eps_min), B_j).
*!
*! TOLERANCES, fixed before any run (spec 7.2): lavaan estimates 1e-5 + 1e-4 |b|, SEs 1e-8 + 1e-5 SE, covariances
*!   1e-8 + 1e-5 sqrt(V_ii V_jj); Mplus 1e-4 + 1e-3 |b| for all three; Q as an estimate. C: 100 (n_b + 8) u (|J| |Vu|
*!   |J|')_ij. D: 1e-12 (the implied correlations are of order 1; the maps carry cond(M) u). Alignment: second best
*!   above .1 (test_esem_mb_se.do). Non-vacuity of A: at least 10 lavaan covariance elements above 100 x tolerance
*!   between a path and the loadings of each block it touches (chosen before any run, not derived).
*!
*! Helpers tp_same to tp_polish copied from tests/unit/test_esem_mb_se.do (tq_*), unchanged but for the prefix.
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

mata: TP_N = 0
mata: TP_NF = 0
foreach s in lavaan mplus {
    foreach q in "" _vcov {
        import delimited using "fixtures/expected/`s'_esem_mb`q'.csv", ///
            clear varnames(1) delimiters(",") stringcols(_all)
        mata: TP_`s'`q' = st_sdata(., .)
    }
}

mata:

void tp_ok(string scalar lbl, real scalar cond)
{
    external real scalar TP_N, TP_NF

    TP_N = TP_N + 1
    // a missing cond is a failure (a missing is non-zero in Mata)
    if (!missing(cond) & cond != 0) {
        printf("{txt}  %s: ok\n", lbl)
    }
    else {
        printf("{err}  %s: FAILED\n", lbl)
        TP_NF = TP_NF + 1
    }
}

real scalar tp_same(real matrix x, real matrix y)
{
    if (rows(x) != rows(y) | cols(x) != cols(y)) {
        return(0)
    }
    if (rows(x) == 0 | cols(x) == 0) {
        return(1)
    }
    return(all((x :== y) :| ((x :>= .) :& (y :>= .))))
}

real scalar tp_pos(string rowvector v, string scalar x)
{
    real rowvector k

    k = selectindex(v :== x)
    if (length(k) == 0) {
        return(0)
    }
    return(k[1])
}

real scalar tp_col(string matrix stp, string scalar eq, string scalar nm)
{
    real colvector k

    k = selectindex((stp[., 1] :== eq) :& (stp[., 2] :== nm))
    if (rows(k) != 1) {
        return(0)
    }
    return(k)
}

string rowvector tp_ends(string scalar nm)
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

string rowvector tp_blocklist(string scalar blocks)
{
    string rowvector pc, blk
    real scalar i, k, K

    pc = tokens(blocks, "|")
    K  = 1
    for (i = 1; i <= cols(pc); i++) {
        K = K + (pc[i] == "|")
    }
    blk = J(1, K, "")
    k   = 1
    for (i = 1; i <= cols(pc); i++) {
        if (pc[i] == "|") {
            k++
        }
        else {
            blk[k] = invtokens(tokens(pc[i]))
        }
    }
    return(blk)
}

string rowvector tp_ys(real scalar a, real scalar b)
{
    string rowvector r
    real scalar j

    r = J(1, 0, "")
    for (j = a; j <= b; j++) {
        r = r, ("y" + strofreal(j))
    }
    return(r)
}

string scalar tp_indl(real scalar n)
{
    return("ind " + invtokens(tp_ys(1, n)))
}

string rowvector tp_split(string scalar s)
{
    string rowvector out
    string scalar rest
    real scalar p

    out  = J(1, 0, "")
    rest = s
    while (strlen(rest) > 0) {
        p = strpos(rest, ";")
        if (p == 0) {
            out  = out, rest
            rest = ""
        }
        else {
            out  = out, substr(rest, 1, p - 1)
            rest = substr(rest, p + 1, .)
        }
    }
    return(out)
}

string rowvector tp_blk(string rowvector fac, string rowvector items)
{
    string rowvector out
    real scalar k, j, i

    out = J(1, 0, "")
    for (k = 1; k <= cols(fac); k++) {
        for (j = 1; j <= cols(items); j++) {
            if (j < k) {
                out = out, ("lambda " + fac[k] + " " + items[j] + " fixed 0")
            }
            else {
                out = out, ("lambda " + fac[k] + " " + items[j] + " free")
            }
        }
        out = out, ("metric unitvariance " + fac[k])
        for (i = 1; i < k; i++) {
            out = out, ("psi " + fac[k] + " " + fac[i] + " fixed 0")
        }
    }
    return(out)
}

string rowvector tp_pair(string rowvector fa, string rowvector fd, string scalar st)
{
    string rowvector out
    real scalar a, d

    out = J(1, 0, "")
    for (d = 1; d <= cols(fd); d++) {
        for (a = 1; a <= cols(fa); a++) {
            out = out, ("psi " + fd[d] + " " + fa[a] + " " + st)
        }
    }
    return(out)
}

string rowvector tp_out(string scalar f, string rowvector items)
{
    string rowvector out
    real scalar j

    out = J(1, 0, "")
    for (j = 1; j <= cols(items); j++) {
        out = out, ("lambda " + f + " " + items[j] + " free")
    }
    return((out, ("metric unitvariance " + f)))
}

string rowvector tp_beta(string rowvector to, string rowvector from)
{
    string rowvector out
    real scalar t, f

    out = J(1, 0, "")
    for (t = 1; t <= cols(to); t++) {
        for (f = 1; f <= cols(from); f++) {
            out = out, ("beta " + to[t] + " " + from[f] + " free")
        }
    }
    return(out)
}

// the echelon text of a case, ";"-joined (test_esem_mb_seam.do's tz_hand for mbp mbc mbo mbg)
string scalar tp_hand(string scalar c)
{
    string rowvector F12, F34, F567, L

    F12  = ("F1", "F2")
    F34  = ("F3", "F4")
    F567 = ("F5", "F6", "F7")
    if (c == "mbp") {
        L = (("factor F1 F2 F3 F4", tp_indl(12)), tp_blk(F12, tp_ys(1, 6)), tp_blk(F34, tp_ys(7, 12)), tp_beta(F34, F12))
    }
    else if (c == "m1a") {
        L = (("factor F1 F3 F4", tp_indl(12)), tp_blk(("F1"), tp_ys(1, 6)), tp_blk(F34, tp_ys(7, 12)), tp_beta(F34, ("F1")))
    }
    else if (c == "m1b") {
        L = (("factor F1 F2 F3", tp_indl(12)), tp_blk(F12, tp_ys(1, 6)), tp_blk(("F3"), tp_ys(7, 12)), tp_beta(("F3"), F12))
    }
    else if (c == "mbc") {
        L = (("factor F1 F2 F3 F4 F5 F6 F7", tp_indl(21)), tp_blk(F12, tp_ys(1, 6)), tp_blk(F34, tp_ys(7, 12)),
             tp_blk(F567, tp_ys(13, 21)), tp_beta(F34, F12), tp_beta(F567, F34))
    }
    else if (c == "mbo") {
        L = (("factor F1 F2 F3 F4 G", tp_indl(15)), tp_blk(F12, tp_ys(1, 6)), tp_blk(F34, tp_ys(7, 12)),
             tp_out("G", tp_ys(13, 15)), tp_beta(F12, ("G")), tp_beta(F34, F12))
    }
    else if (c == "mbW") {
        L = (("factor F1 F2 F3 F4 G", tp_indl(15)), tp_blk(F12, tp_ys(1, 6)), tp_blk(F34, tp_ys(7, 12)),
             tp_out("G", tp_ys(13, 15)), tp_beta((F12, F34), ("G")), tp_pair(F12, F34, "free"))
    }
    else if (c == "mbg" | c == "mbgE") {
        L = (("factor F1 F2 F3 F4 G", tp_indl(15)), tp_blk(F12, tp_ys(1, 6)), tp_out("G", tp_ys(7, 9)),
             tp_blk(F34, tp_ys(10, 15)), tp_beta(("G"), F12), tp_beta(F34, ("G")))
        if (c == "mbgE") {
            L = (L, tp_pair(F34, ("G"), "free"))
        }
    }
    else if (c == "mb2") {
        // D15b: TWO outside predictors of a predicted block, listed out of factor order in the paths
        L = (("factor F1 F2 F3 F4 G H J", tp_indl(21)), tp_blk(F12, tp_ys(1, 6)), tp_blk(F34, tp_ys(7, 12)),
             tp_out("G", tp_ys(13, 15)), tp_out("H", tp_ys(16, 18)), tp_out("J", tp_ys(19, 21)),
             tp_beta(F12, ("H", "G")), tp_beta(F34, F12), tp_beta(("J"), F34), ("psi H G free"))
    }
    else if (c == "mbY") {
        L = (("factor F1 F2 F3 F4 G H J", tp_indl(21)), tp_blk(F12, tp_ys(1, 6)), tp_blk(F34, tp_ys(7, 12)),
             tp_out("G", tp_ys(13, 15)), tp_out("H", tp_ys(16, 18)), tp_out("J", tp_ys(19, 21)),
             tp_beta((F34, "G"), F12), tp_beta(("H", "J"), (F34, "G")),
             tp_pair(F34, ("G"), "free"), ("psi J H free"))
    }
    else {
        _error(3498, "tp_hand: unknown case")
    }
    return(invtokens(L, ";"))
}

string scalar tp_fit(string scalar c, real scalar K, string scalar bnname, string scalar vnname)
{
    struct dwlsmv_stage1 scalar st
    struct dwlsmv_parmap scalar par
    struct dwlsmv_fit    scalar fit
    pointer(struct dwlsmv_stage1 scalar) scalar pst
    string scalar txt
    string rowvector lines, ind, fac
    string matrix stp
    real matrix Y, V, Vf
    real colvector endo
    real rowvector bvec
    real scalar i, j, p

    txt   = tp_hand(c)
    lines = tp_split(txt)
    fac   = tokens(substr(lines[1], 8, .))
    ind   = tokens(substr(lines[2], 5, .))
    p     = cols(ind)
    Y     = st_data(., ind)
    if (cols(Y) != p) {
        printf("{err}  case %s: the data hold %g of the %g indicators\n", c, cols(Y), p)
        return("")
    }
    st  = dwls_sample_stats(Y, J(p, 1, K))
    par = dwls_identify(subinstr(txt, ";", char(10)), st.map)
    fit = dwls_fit(st, par)
    if (fit.converged != 1) {
        printf("{err}  case %s: dwls_fit() did not converge on the echelon text\n", c)
        return("")
    }
    dwls_inference(fit)
    endo = J(cols(fac), 1, 0)
    for (i = 1; i <= par.nall; i++) {
        if (par.ptype[i] == 3) {
            endo[par.row[i]] = 1
        }
    }
    stp  = dwlsmv_m11_stripe(par, st.map, ind, fac, endo, "")
    bvec = J(1, par.nall, .)
    V    = J(par.nall, par.nall, 0)
    Vf   = dwlsmv_ev(fit.acov, st.N)
    for (i = 1; i <= par.nall; i++) {
        bvec[i] = (par.free[i] ? fit.theta[par.fidx[i]] : par.value[i])
        for (j = 1; j <= par.nall; j++) {
            if (par.free[i] & par.free[j]) {
                V[i, j] = Vf[par.fidx[i], par.fidx[j]]
            }
        }
    }
    st_matrix(bnname, bvec)
    st_matrixcolstripe(bnname, stp)
    st_matrix(vnname, V)
    st_matrixcolstripe(vnname, stp)
    st_matrixrowstripe(vnname, stp)
    rmexternal("dwlsmv_m11_st")
    pst  = crexternal("dwlsmv_m11_st")
    *pst = st
    return(txt)
}

void tp_hooks(real scalar on)
{
    pointer() scalar pJ, pH

    rmexternal("dwlsmv_m11_efa_J")
    rmexternal("dwlsmv_m11_efa_H")
    if (on) {
        pJ  = crexternal("dwlsmv_m11_efa_J")
        *pJ = J(0, 0, .)
        pH  = crexternal("dwlsmv_m11_efa_H")
        *pH = J(0, 0, .)
    }
}

real matrix tp_dq(real matrix L, real scalar eps)
{
    real colvector r
    real scalar j

    r = J(rows(L), 1, 1)
    for (j = 1; j <= cols(L); j++) {
        r = r :* (L[., j] :^ 2 :+ eps)
    }
    r = r :^ (1 / cols(L))
    return((2 / cols(L)) :* L :/ (L :^ 2 :+ eps) :* r)
}

real matrix tp_unit(real matrix X)
{
    return(X :/ sqrt(colsum(X :^ 2)))
}

real matrix tp_gradp(real matrix A, real matrix T, real scalar eps)
{
    real matrix L, G

    L = A * luinv(T')
    G = -(L' * tp_dq(L, eps) * luinv(T))'
    return(G - T * diag(colsum(T :* G)))
}

real matrix tp_tang(real colvector t)
{
    real matrix U
    real colvector v, w
    real scalar m, c, i, nb, best

    m = rows(t)
    U = J(m, 0, .)
    for (c = 1; c <= m - 1; c++) {
        best = -1
        w    = J(m, 1, 0)
        for (i = 1; i <= m; i++) {
            v    = J(m, 1, 0)
            v[i] = 1
            v    = v - t * (t' * v)
            if (cols(U) > 0) {
                v = v - U * (U' * v)
            }
            v = v - t * (t' * v)
            if (cols(U) > 0) {
                v = v - U * (U' * v)
            }
            nb = sqrt(sum(v :^ 2))
            if (nb > best) {
                best = nb
                w    = v / nb
            }
        }
        U = U, w
    }
    return(U)
}

real colvector tp_gt(real matrix A, real matrix T, real scalar eps, real matrix Ub, real rowvector cj)
{
    real matrix Gp
    real colvector g
    real scalar q

    Gp = tp_gradp(A, T, eps)
    g  = J(cols(Ub), 1, .)
    for (q = 1; q <= cols(Ub); q++) {
        g[q] = Ub[., q]' * Gp[., cj[q]]
    }
    return(g)
}

real matrix tp_hess(real matrix A, real matrix T, real scalar eps, real matrix Ub, real rowvector cj,
                    real scalar h)
{
    real matrix H, Tp, Tm
    real scalar q, n

    n = cols(Ub)
    H = J(n, n, .)
    for (q = 1; q <= n; q++) {
        Tp = T
        Tm = T
        Tp[., cj[q]] = tp_unit(T[., cj[q]] + h * Ub[., q])
        Tm[., cj[q]] = tp_unit(T[., cj[q]] - h * Ub[., q])
        H[., q] = (tp_gt(A, Tp, eps, Ub, cj) - tp_gt(A, Tm, eps, Ub, cj)) / (2 * h)
    }
    return(H)
}

void tp_polish(real matrix A, real scalar eps, real matrix T, real scalar rho, real scalar smin, real scalar nit)
{
    real matrix Ub, U, Hq, Tn
    real colvector g, dy
    real rowvector cj
    real scalar m, n, q, j, l, it, rn, r0

    m    = cols(T)
    rho  = sqrt(sum(tp_gradp(A, T, eps) :^ 2))
    smin = .
    nit  = 0
    if (m < 2) {
        return
    }
    n = m * (m - 1)
    for (it = 1; it <= 25; it++) {
        Ub = J(m, n, .)
        cj = J(1, n, .)
        q  = 0
        for (j = 1; j <= m; j++) {
            U = tp_tang(T[., j])
            for (l = 1; l <= m - 1; l++) {
                q++
                Ub[., q] = U[., l]
                cj[q]    = j
            }
        }
        g    = tp_gt(A, T, eps, Ub, cj)
        Hq   = tp_hess(A, T, eps, Ub, cj, 1e-6)
        smin = min(svdsv(Hq))
        dy   = lusolve(Hq, -g)
        Tn   = T
        for (q = 1; q <= n; q++) {
            Tn[., cj[q]] = Tn[., cj[q]] + Ub[., q] * dy[q]
        }
        Tn = tp_unit(Tn)
        rn = sqrt(sum(tp_gradp(A, Tn, eps) :^ 2))
        if (missing(rn)) {
            return
        }
        if (rn >= rho) {
            return
        }
        r0  = rho
        T   = Tn
        rho = rn
        nit = it
        if (rho <= 1e-15) {
            return
        }
        if (rho > 0.5 * r0) {
            return
        }
    }
}

real matrix tp_getA(real rowvector b, string matrix stp, string rowvector ind, string rowvector fac,
                    string scalar lablist, string rowvector items, string rowvector blk)
{
    string rowvector lab
    real matrix A
    real scalar j, f, c

    lab = tokens(lablist)
    blk = J(1, 0, "")
    for (f = 1; f <= cols(fac); f++) {
        if (anyof(lab, fac[f])) {
            blk = blk, fac[f]
        }
    }
    items = J(1, 0, "")
    for (j = 1; j <= cols(ind); j++) {
        if (tp_col(stp, ind[j], blk[1]) > 0) {
            items = items, ind[j]
        }
    }
    A = J(cols(items), cols(blk), .)
    for (j = 1; j <= cols(items); j++) {
        for (f = 1; f <= cols(blk); f++) {
            c = tp_col(stp, items[j], blk[f])
            if (c == 0) {
                _error(3498, "tp_getA: a block loading is not in the table")
            }
            A[j, f] = b[c]
        }
    }
    return(A)
}

void tp_align(real matrix Lam, real matrix Lref, real matrix mL, real rowvector bc,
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
real rowvector tp_blkof(string rowvector fac, string rowvector blkl)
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
real scalar tp_covcol(string matrix stp, string scalar a, string scalar z)
{
    real scalar c, r

    r = 0
    c = tp_col(stp, "/", "cov(" + a + "," + z + ")")
    r = r + c
    c = tp_col(stp, "/", "cov(" + z + "," + a + ")")
    r = r + c
    c = tp_col(stp, "/", "cov(e." + a + ",e." + z + ")")
    r = r + c
    c = tp_col(stp, "/", "cov(e." + z + ",e." + a + ")")
    return(r + c)
}

// Lambda, B, Psi of a table (b, stp) that holds every row; a factor without a variance row has psi_ff = 1
void tp_read(real rowvector b, string matrix stp, string rowvector ind, string rowvector fac,
             real matrix Lam, real matrix Bm, real matrix Psi)
{
    string rowvector pe
    real scalar i, r, c

    Lam = J(cols(ind), cols(fac), 0)
    Bm  = J(cols(fac), cols(fac), 0)
    Psi = I(cols(fac))
    for (i = 1; i <= cols(b); i++) {
        if (stp[i, 1] == "/") {
            pe = tp_ends(stp[i, 2])
            r  = tp_pos(fac, pe[1])
            c  = tp_pos(fac, pe[2])
            if (r > 0 & c > 0) {
                Psi[r, c] = b[i]
                Psi[c, r] = b[i]
            }
        }
        else if (tp_pos(ind, stp[i, 1]) > 0) {
            Lam[tp_pos(ind, stp[i, 1]), tp_pos(fac, stp[i, 2])] = b[i]
        }
        else if (tp_pos(fac, stp[i, 1]) > 0) {
            Bm[tp_pos(fac, stp[i, 1]), tp_pos(fac, stp[i, 2])] = b[i]
        }
    }
}

// THE GENERIC MAP (ES-MB5(a)): one full M, Lambda M^-1, M B M^-1, M Psi M'. Block k's T (rows its factors in the
// factor line's order, columns its efa() names) sits in M' at those names. Returns the values of the columns rst.
real rowvector tp_map(real rowvector b, string matrix stp, string rowvector fac, string rowvector ind,
                      string rowvector blocks, real matrix Ts, real rowvector off, real rowvector mv, string matrix rst)
{
    real matrix Lam, Bm, Psi, M, Mi
    real rowvector v
    string rowvector lab, pe
    real scalar k, f, i, j, r

    tp_read(b, stp, ind, fac, Lam, Bm, Psi)
    M = I(cols(fac))
    for (k = 1; k <= cols(blocks); k++) {
        lab = tokens(blocks[k])
        r   = 0
        for (f = 1; f <= cols(fac); f++) {
            if (anyof(lab, fac[f])) {
                r++
                for (j = 1; j <= mv[k]; j++) {
                    M[tp_pos(fac, lab[j]), f] = Ts[off[k] + r, j]
                }
            }
        }
    }
    Mi  = luinv(M)
    Lam = Lam * Mi
    Bm  = M * Bm * Mi
    Psi = M * Psi * M'
    v   = J(1, rows(rst), .)
    for (i = 1; i <= rows(rst); i++) {
        if (rst[i, 1] == "/" & tp_pos(fac, tp_ends(rst[i, 2])[1]) > 0) {
            pe   = tp_ends(rst[i, 2])
            v[i] = Psi[tp_pos(fac, pe[1]), tp_pos(fac, pe[2])]
        }
        else if (tp_pos(ind, rst[i, 1]) > 0) {
            v[i] = Lam[tp_pos(ind, rst[i, 1]), tp_pos(fac, rst[i, 2])]
        }
        else if (tp_pos(fac, rst[i, 1]) > 0) {
            v[i] = Bm[tp_pos(fac, rst[i, 1]), tp_pos(fac, rst[i, 2])]
        }
        else {
            v[i] = b[tp_col(stp, rst[i, 1], rst[i, 2])]
        }
    }
    return(v)
}

// the rotated e(b) of a perturbed echelon vector, re-solving block kb's stationarity (0: none) from the base T
real rowvector tp_rerot(real rowvector bp, string matrix stp, string rowvector fac, string rowvector ind,
                        string rowvector blocks, real matrix Ts, real rowvector off, real rowvector mv,
                        real rowvector epsv, real scalar kb, string matrix rst)
{
    string rowvector items, blk
    real matrix A, T, Ts2
    real scalar rho, smin, nit

    Ts2 = Ts
    if (kb > 0) {
        A = tp_getA(bp, stp, ind, fac, blocks[kb], items, blk)
        T = Ts[|off[kb] + 1, 1 \ off[kb] + mv[kb], mv[kb]|]
        tp_polish(A, epsv[kb], T, rho, smin, nit)
        Ts2[|off[kb] + 1, 1 \ off[kb] + mv[kb], mv[kb]|] = T
    }
    return(tp_map(bp, stp, fac, ind, blocks, Ts2, off, mv, rst))
}

// the class of a column, from its names: "tau", "lam" (block loading), "pass", "phi" (within a block), "Boe", "Beo",
// "V" (path between blocks), "Peo", "Pkl", "var". k: its block (Boe: the predictor; V: the predicted); l: V's and
// Pkl's other block; o: the outside factor of Boe, Beo, Peo
string scalar tp_cls(string scalar e1, string scalar e2, string rowvector ind, string rowvector fac,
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
    if (tp_pos(ind, e1) > 0) {
        k = bo[tp_pos(fac, e2)]
        return(k > 0 ? "lam" : "pass")
    }
    if (e1 == "/") {
        pe = tp_ends(e2)
        if (tp_pos(ind, pe[1]) > 0) {
            return("pass")
        }
    }
    else {
        pe = (e1, e2)
    }
    a = bo[tp_pos(fac, pe[1])]
    z = bo[tp_pos(fac, pe[2])]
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
void tp_lab(string scalar lab, string rowvector ind, string rowvector fac, real rowvector pf, real rowvector sg,
            string matrix nst, real scalar col, real scalar sgn)
{
    string scalar op, a, z
    real scalar c, ra, rz

    col = 0
    sgn = 1
    c   = strpos(lab, "|t")
    if (c > 0) {
        col = tp_col(nst, "/" + substr(lab, 1, c - 1), "cut" + substr(lab, c + 2, .))
        return
    }
    op = (strpos(lab, "=~") > 0 ? "=~" : (strpos(lab, "~~") > 0 ? "~~" : "~"))
    c  = strpos(lab, op)
    a  = substr(lab, 1, c - 1)
    z  = substr(lab, c + strlen(op), .)
    ra = tp_pos(fac, a)
    rz = tp_pos(fac, z)
    if (op == "=~" & ra > 0) {
        col = tp_col(nst, z, fac[pf[ra]])
        sgn = sg[ra]
    }
    else if (ra > 0 & rz > 0) {
        col = (op == "~" ? tp_col(nst, fac[pf[ra]], fac[pf[rz]]) : tp_covcol(nst, fac[pf[ra]], fac[pf[rz]]))
        sgn = sg[ra] * sg[rz]
    }
}

// D15b: rot_cond, the condition number of [Delta*'W Delta*, R'; R, 0] at the rotated table, built here in the table's own
// row order from the rotated values by name (raw = 1: a predicted block's paths left unrotated, the control)
real scalar tp_cond(string scalar txt, string rowvector ind, string rowvector fac, string rowvector blkl, real scalar raw)
{
    external struct dwlsmv_stage1 scalar dwlsmv_m11_st
    struct dwlsmv_parmap scalar par
    string matrix stp, rst
    string rowvector lab, items, pe
    real matrix R, Rk, L, P, X, Ds
    real rowvector b, rb, bo, ix
    real colvector vals, inb, sel, w, sv
    real scalar i, j, k, l, m, c, r0, n

    par  = dwls_identify(subinstr(txt, ";", char(10)), dwlsmv_m11_st.map)
    b    = st_matrix("TP_bn")
    stp  = st_matrixcolstripe("TP_bn")
    rb   = st_matrix("TP_nb")
    rst  = st_matrixcolstripe("TP_nb")
    bo   = tp_blkof(fac, blkl)
    n    = rows(stp)
    vals = b'
    inb  = J(n, 1, 0)
    for (i = 1; i <= n; i++) {
        if (stp[i, 1] == "/") {
            pe = tp_ends(stp[i, 2])
            c  = tp_covcol(rst, pe[1], pe[2])
            j  = tp_pos(fac, pe[1])
            l  = tp_pos(fac, pe[2])
            if (j > 0 & l > 0 & j != l) {
                inb[i] = (bo[j] > 0 & bo[j] == bo[l])
            }
        }
        else {
            c = tp_col(rst, stp[i, 1], stp[i, 2])
            j = tp_pos(fac, stp[i, 2])
            if (j > 0 & anyof(ind, stp[i, 1])) {
                inb[i] = (bo[j] > 0)
            }
            else if (raw & j > 0) {
                c = 0
            }
        }
        if (c > 0) {
            vals[i] = rb[c]
        }
    }
    sel = selectindex((par.free :== 1) :| inb)
    Ds  = dwlsmv_delta_cols(vals, par, dwlsmv_m11_st.map, sel)
    w   = 1 :/ diagonal(dwlsmv_m11_st.Gamma)
    R   = J(0, rows(sel), 0)
    for (k = 1; k <= cols(blkl); k++) {
        lab = tokens(blkl[k])
        m   = cols(lab)
        L   = st_matrix("TP_l" + strofreal(k))
        P   = st_matrix("TP_p" + strofreal(k))
        items = st_matrixrowstripe("TP_l" + strofreal(k))[., 2]'
        Rk  = dwlsmv_rotse_R(L, P, st_matrix("TP_i")[k, 7])
        ix  = J(1, 0, .)
        for (j = 1; j <= m; j++) {
            for (i = 1; i <= cols(items); i++) {
                ix = ix, selectindex(sel :== tp_col(stp, items[i], lab[j]))
            }
        }
        for (j = 1; j < m; j++) {
            for (i = j + 1; i <= m; i++) {
                ix = ix, selectindex(sel :== tp_covcol(stp, lab[i], lab[j]))
            }
        }
        r0 = rows(R)
        R  = R \ J(rows(Rk), rows(sel), 0)
        R[|r0 + 1, 1 \ rows(R), .|] = J(rows(Rk), rows(sel), 0)
        for (j = 1; j <= cols(ix); j++) {
            R[|r0 + 1, ix[j] \ rows(R), ix[j]|] = Rk[., j]
        }
    }
    X  = Ds' * (w :* Ds)
    sv = svdsv((X, R' \ R, J(rows(R), rows(R), 0)))
    return(sv[1] / sv[rows(sv)])
}

void tp_checkA(string scalar c, string scalar blocks, string scalar epsl)
{
    external string matrix TP_lavaan, TP_mplus, TP_lavaan_vcov, TP_mplus_vcov
    string matrix R, Z, nst
    string scalar txt, tag, src, cl
    string rowvector ind, fac, blkl, lab
    string colvector lb
    real matrix V, Lam, Bm, Psi, Lr, mL, TI
    real rowvector rb, bo, mv, pf, sg, bc, bp, bs, nz
    real colvector ix, col, sgn, est, se, vv, iv, jv, d, tol, touched
    real scalar s, k, j, i, r, ret, ta, tr, sa, sr, db, ds, cc, sc, w, n, q, kk, ll, okz, cnd, c0, c1
    string scalar o

    tag  = "A " + c
    txt  = tp_fit(c, 4, "TP_bn", "TP_V")
    tp_ok(tag + ": the hand echelon fit converged", txt != "")
    if (txt == "") {
        return
    }
    fac  = tokens(substr(tp_split(txt)[1], 8, .))
    ind  = tokens(substr(tp_split(txt)[2], 5, .))
    blkl = tp_blocklist(blocks)
    bo   = tp_blkof(fac, blkl)
    tp_hooks(0)
    dwlsmv_m11_efa_rotate_mb("TP_bn", txt, blocks, epsl, "", "TP_nb", "TP_l", "TP_p", "TP_i")
    (void) _stata("capture matrix drop TP_Vr", 1)
    ret = dwlsmv_m11_efa_se_mb("TP_bn", "TP_V", txt, "TP_nb", "TP_l", "TP_p", "TP_Vr", blocks, "TP_i")
    tp_ok(tag + ": se_mb returns 0, every block's status 0 ('" + st_local("rot_se_status") + "')",
          ret == 0 & st_local("rot_se_status") == invtokens(J(1, cols(blkl), "0")))
    if (ret != 0) {
        return
    }
    cnd = strtoreal(st_local("rot_cond"))
    c0  = tp_cond(txt, ind, fac, blkl, 0)
    c1  = tp_cond(txt, ind, fac, blkl, 1)
    tp_ok(tag + ": rot_cond is the test's own condition number, relative " + strofreal(abs(cnd - c0) / c0, "%9.2e") +
          " <= 1e-6 (chosen before the run)", cnd < . & c0 < . & abs(cnd - c0) <= 1e-6 * c0)
    tp_ok(tag + ": control, with the predicted blocks' paths unrotated it differs, relative " + strofreal(abs(c1 - c0) / c0, "%9.2e") +
          " > 1e-3 (chosen before the run)", c1 < . & abs(c1 - c0) > 1e-3 * c0)
    rb  = st_matrix("TP_nb")
    nst = st_matrixcolstripe("TP_nb")
    V   = st_matrix("TP_Vr")
    TI  = st_matrix("TP_i")
    tp_ok(tag + ": V has e(b)'s size and stripes, exactly symmetric, no missing value",
          rows(V) == cols(rb) & all(st_matrixcolstripe("TP_Vr") :== nst) & all(st_matrixrowstripe("TP_Vr") :== nst) &
          tp_same(V, V') & !missing(V))
    tp_read(rb, nst, ind, fac, Lam, Bm, Psi)
    for (s = 1; s <= 2; s++) {
        src = (s == 1 ? "lavaan" : "Mplus")
        R   = (s == 1 ? TP_lavaan : TP_mplus)
        Z   = (s == 1 ? TP_lavaan_vcov : TP_mplus_vcov)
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
                Lr[tp_pos(ind, substr(lb[i], q + 2, .)), tp_pos(fac, substr(lb[i], 1, q - 1))] = est[i]
                mL[tp_pos(ind, substr(lb[i], q + 2, .)), tp_pos(fac, substr(lb[i], 1, q - 1))] = 1
            }
        }
        pf = 1..cols(fac)
        sg = J(1, cols(fac), 1)
        for (k = 1; k <= cols(blkl); k++) {
            bc = selectindex(bo :== k)
            tp_align(Lam, Lr, mL, bc, bp, bs, db, ds)
            for (j = 1; j <= cols(bc); j++) {
                pf[bc[j]] = bc[bp[j]]
                sg[bc[j]] = bs[j]
            }
            tp_ok(tag + " " + src + " block " + strofreal(k) + ": alignment within the estimate row and unambiguous (" +
                  strofreal(db, "%9.2e") + ", second " + strofreal(ds, "%9.2e") + ")", db <= ta + tr & ds > .1)
            ix = selectindex((R[., 2] :== "rot") :& (R[., 3] :== "Q_b" + strofreal(k)))
            w  = strtoreal(R[ix[1], 4])
            tp_ok(tag + " " + src + " block " + strofreal(k) + ": Q agrees", abs(TI[k, 5] - w) <= ta + tr * w)
        }
        // estimates and SEs
        col = J(n, 1, 0)
        sgn = J(n, 1, 1)
        for (i = 1; i <= n; i++) {
            tp_lab(lb[i], ind, fac, pf, sg, nst, cc, sc)
            col[i] = cc
            sgn[i] = sc
        }
        tp_ok(tag + " " + src + ": every one of the " + strofreal(n) + " fixture parameters is a distinct column of e(b), and no free column is left over",
              all(col :> 0) & rows(uniqrows(col)) == n & n == sum(diagonal(V) :> 0))
        if (any(col :== 0)) {
            continue
        }
        d   = abs(rb[col]' :* sgn - est) :/ (ta :+ tr * abs(est))
        tp_ok(tag + " " + src + ": every estimate within the tier (worst ratio " + strofreal(max(d), "%9.2e") + ")",
              !missing(d) & max(d) <= 1)
        se = J(n, 1, .)
        for (i = 1; i <= n; i++) {
            ix    = selectindex((R[., 2] :== "se") :& (R[., 3] :== lb[i]))
            se[i] = strtoreal(R[ix[1], 4])
        }
        d = abs(sqrt(diagonal(V)[col]) - se) :/ (sa :+ sr * se)
        tp_ok(tag + " " + src + ": every SE within the tier's SE row (worst ratio " + strofreal(max(d), "%9.2e") + ")",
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
        tp_ok(tag + " " + src + ": the covariance fixture is the whole lower triangle (" + strofreal(rows(Z)) + " elements)", okz)
        if (!okz) {
            continue
        }
        d   = J(rows(Z), 1, .)
        tol = (s == 1 ? 1e-8 :+ 1e-5 * (se[iv] :* se[jv]) : 1e-4 :+ 1e-3 * abs(vv))
        for (i = 1; i <= rows(Z); i++) {
            d[i] = abs(V[col[iv[i]], col[jv[i]]] * sgn[iv[i]] * sgn[jv[i]] - vv[i]) / tol[i]
        }
        tp_ok(tag + " " + src + ": every covariance element within the tier (worst ratio " + strofreal(max(d), "%9.2e") + ")",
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
                cl = tp_cls(nst[col[j], 1], nst[col[j], 2], ind, fac, bo, kk, ll, o)
                if (cl == "V" | cl == "Beo" | cl == "Boe") {
                    touched[kk] = 1
                    if (ll > 0) {
                        touched[ll] = 1
                    }
                    if (tp_cls(nst[col[r], 1], nst[col[r], 2], ind, fac, bo, k, cc, o) == "lam") {
                        if ((k == kk | k == ll) & abs(vv[i]) > 100 * tol[i]) {
                            nz[k] = nz[k] + 1
                        }
                    }
                }
            }
        }
        tp_ok(tag + " lavaan: non-vacuity, path x loading elements above 100 tol per block: " + invtokens(strofreal(nz)) + " (each >= 10)",
              all(touched) & all(nz :>= 10))
    }
}

// ---- check B: J against finite differences of the re-rotation; check D -------------------------------------
// the bound and its derivation: test_esem_mb_se.do, header, DERIVATION OF STEP AND BOUND
void tp_checkB(string scalar c, string scalar blocks, string scalar epsl, string scalar want)
{
    string scalar txt, tag, o, oo, wl
    string rowvector ind, fac, blkl, items, blk
    string matrix stp, rst
    string colvector cb, cr
    real matrix Vu, Ts, Ts2, A, L, T, U, Ub, Jm, DR, Vr, Vg, Lam, Bm, Psi, S0, S1, Ai, Tot
    real rowvector b, bo, mv, off, epsv, epsT, base, bp, fp, fm, fp2, fm2, bnd, wv
    real colvector fr, kb, lb, kr, lr, ob, allow
    string colvector outb, outr
    real scalar K, k, l, i, j, m, rho, smin, nit, flo, gam, h, sq, epsA, cmax, ret, jm, nf, worst, bmax, r, cc, e1, e2, kk, ll, ok, q, totd
    string rowvector cls
    pointer() scalar pJ

    tag = "B " + c
    txt = tp_fit(c, 4, "TP_bn", "TP_V")
    tp_ok(tag + ": the hand echelon fit converged", txt != "")
    if (txt == "") {
        return
    }
    fac  = tokens(substr(tp_split(txt)[1], 8, .))
    ind  = tokens(substr(tp_split(txt)[2], 5, .))
    blkl = tp_blocklist(blocks)
    K    = cols(blkl)
    bo   = tp_blkof(fac, blkl)
    b    = st_matrix("TP_bn")
    stp  = st_matrixcolstripe("TP_bn")
    Vu   = st_matrix("TP_V")
    fr   = (diagonal(Vu) :> 0)
    dwlsmv_m11_efa_rotate_mb("TP_bn", txt, blocks, epsl, "", "TP_nb", "TP_l", "TP_p", "TP_i")
    epsv = st_matrix("TP_i")[., 7]'
    rst  = st_matrixcolstripe("TP_nb")

    // each block's T, polished; the posted table there, by the generic map
    mv = J(1, K, 0)
    for (k = 1; k <= K; k++) {
        mv[k] = cols(tokens(blkl[k]))
    }
    off = J(1, K, 0)
    for (k = 2; k <= K; k++) {
        off[k] = off[k - 1] + mv[k - 1]
    }
    Ts   = J(sum(mv), max(mv), 0)
    epsT = J(1, K, 0)
    cmax = 1
    for (k = 1; k <= K; k++) {
        m = mv[k]
        A = tp_getA(b, stp, ind, fac, blkl[k], items, blk)
        T = tp_unit(qrsolve(st_matrix("TP_l" + strofreal(k)), A)')
        tp_polish(A, epsv[k], T, rho, smin, nit)
        Ts[|off[k] + 1, 1 \ off[k] + m, m|] = T
        cmax = max((cmax, cond(T' * T)))
        st_matrix("TP_pl" + strofreal(k), A * luinv(T'))
        st_matrix("TP_pp" + strofreal(k), T' * T)
    }
    base = tp_map(b, stp, fac, ind, blkl, Ts, off, mv, rst)
    tp_ok(tag + ": production's rotated table is the generic map's at the polished rotation (" +
          strofreal(max(abs(base - st_matrix("TP_nb"))), "%9.2e") + " < 1e-3; the stall residual over the curvature)",
          !missing(base) & max(abs(base - st_matrix("TP_nb"))) < 1e-3)
    // the same comparison at production's OWN rotation, to rounding
    Ts2 = Ts
    ok  = 1
    for (k = 1; k <= K; k++) {
        m = mv[k]
        A = tp_getA(b, stp, ind, fac, blkl[k], items, blk)
        Ts2[|off[k] + 1, 1 \ off[k] + m, m|] = qrsolve(st_matrix("TP_l" + strofreal(k)), A)'
    }
    e1 = max(abs(tp_map(b, stp, fac, ind, blkl, Ts2, off, mv, rst) - st_matrix("TP_nb")))
    tp_ok(tag + ": and at production's own rotation to 1e-12 (" + strofreal(e1, "%9.2e") + ")", e1 <= 1e-12)

    // check D: implied correlations; phistem is the disturbance matrix, the total one is not
    tp_read(b, stp, ind, fac, Lam, Bm, Psi)
    Ai = luinv(I(cols(fac)) - Bm)
    S0 = Lam * Ai * Psi * Ai' * Lam'
    tp_read(st_matrix("TP_nb"), rst, ind, fac, Lam, Bm, Psi)
    Ai  = luinv(I(cols(fac)) - Bm)
    Tot = Ai * Psi * Ai'
    S1  = Lam * Tot * Lam'
    tp_ok("D " + c + ": the rotated table implies the echelon table's correlations (" + strofreal(max(abs(S1 - S0)), "%9.2e") + " <= 1e-12)",
          max(abs(S1 - S0)) <= 1e-12)
    ok   = 1
    totd = 0
    for (k = 1; k <= K; k++) {
        wv = J(1, 0, .)
        for (j = 1; j <= mv[k]; j++) {
            wv = wv, tp_pos(fac, tokens(blkl[k])[j])
        }
        if (max(abs(st_matrix("TP_p" + strofreal(k)) - Psi[wv, wv])) > 1e-14) {
            ok = 0
        }
        totd = max((totd, max(abs(diagonal(Tot[wv, wv]) :- 1))))
    }
    tp_ok("D " + c + ": phistem<k> is the disturbance matrix of e(b), and some block's total variance is not 1 (" + strofreal(totd, "%9.2e") + " > .01)",
          ok & totd > .01)

    // the bound's ingredients
    for (k = 1; k <= K; k++) {
        m = mv[k]
        if (m < 2) {
            continue
        }
        A   = tp_getA(b, stp, ind, fac, blkl[k], items, blk)
        T   = Ts[|off[k] + 1, 1 \ off[k] + m, m|]
        L   = A * luinv(T')
        U   = T
        tp_polish(A, epsv[k], U, rho, smin, nit)
        flo = 100 * epsilon(1) * max((1, sqrt(sum(tp_dq(L, epsv[k]) :^ 2)) * sqrt(sum(L :^ 2)))) * max((1, cond(T)))
        gam = 0
        for (j = 1; j <= m; j++) {
            Ub = tp_tang(T[., j])
            for (l = 1; l <= m - 1; l++) {
                Ts2 = Ts
                U   = T
                U[., j] = tp_unit(T[., j] + 1e-6 * Ub[., l])
                Ts2[|off[k] + 1, 1 \ off[k] + m, m|] = U
                gam = max((gam, max(abs(tp_map(b, stp, fac, ind, blkl, Ts2, off, mv, rst) - base)) / 1e-6))
            }
        }
        epsT[k] = gam * (rho + flo) / smin
        // the polish, started off the solution, returns to it
        U = T
        Ub = tp_tang(T[., 1])
        U[., 1] = tp_unit(T[., 1] + 1e-3 * Ub[., 1])
        e2 = sqrt(sum(tp_gradp(A, U, epsv[k]) :^ 2))
        tp_polish(A, epsv[k], U, rho, smin, nit)
        tp_ok(tag + " block " + strofreal(k) + ": the polish started off the solution (residual " + strofreal(e2, "%9.2e") + ") returns to it (residual " +
              strofreal(rho, "%9.2e") + ", max |dT| " + strofreal(max(abs(U - T)), "%9.2e") + ")",
              e2 > 1e-8 & rho <= 1e-12 & max(abs(U - T)) <= 1e-10)
    }
    epsA = 100 * epsilon(1) * max((1, max(abs(base)))) * cmax

    // production's J at the polished point
    st_matrix("TP_rb", base)
    st_matrixcolstripe("TP_rb", rst)
    tp_hooks(1)
    (void) _stata("capture matrix drop TP_Vr", 1)
    ret = dwlsmv_m11_efa_se_mb("TP_bn", "TP_V", txt, "TP_rb", "TP_pl", "TP_pp", "TP_Vr", blocks, "TP_i")
    tp_ok(tag + ": se_mb returns 0 ('" + st_local("rot_se_status") + "')", ret == 0)
    if (ret != 0) {
        tp_hooks(0)
        return
    }
    pJ = findexternal("dwlsmv_m11_efa_J")
    Jm = *pJ
    tp_hooks(0)
    Vr = st_matrix("TP_Vr")
    Vg = Jm * Vu * Jm'
    tp_ok(tag + ": V = J Vu J' (relative " + strofreal(max(abs(Vg - Vr)) / max(abs(Vr)), "%9.2e") + " <= 1e-12)",
          max(abs(Vg - Vr)) <= 1e-12 * max(abs(Vr)))

    // classes of the echelon columns (cb) and the rotated ones (cr)
    cb   = J(cols(b), 1, "")
    kb   = J(cols(b), 1, 0)
    lb   = kb
    outb = cb
    for (j = 1; j <= cols(b); j++) {
        cb[j]   = tp_cls(stp[j, 1], stp[j, 2], ind, fac, bo, kk, ll, o)
        kb[j]   = kk
        lb[j]   = ll
        outb[j] = o
    }
    cr   = J(rows(rst), 1, "")
    kr   = J(rows(rst), 1, 0)
    lr   = kr
    outr = cr
    for (i = 1; i <= rows(rst); i++) {
        cr[i]   = tp_cls(rst[i, 1], rst[i, 2], ind, fac, bo, kk, ll, o)
        kr[i]   = kk
        lr[i]   = ll
        outr[i] = o
    }
    ok = 1
    q  = 1
    for (i = 1; i <= rows(rst); i++) {
        if (cr[i] == "pass" | cr[i] == "tau") {
            j = tp_col(stp, rst[i, 1], rst[i, 2])
            if (Jm[i, j] != 1 | sum(abs(Jm[i, .])) != 1) {
                ok = 0
            }
        }
        else if (anyof(("V", "Beo", "Boe", "Peo", "Pkl"), cr[i])) {
            allow = (cb :== cr[i] :& kb :== kr[i] :& lb :== lr[i] :& outb :== outr[i]) :|
                    (cb :== "lam" :& fr :& (kb :== kr[i] :| (lr[i] > 0 :& kb :== lr[i])))
            if (any(select(Jm[i, .]', !allow) :!= 0)) {
                q = 0
            }
        }
    }
    tp_ok(tag + ": the identity rows are exactly unit rows", ok)
    tp_ok(tag + ": every path and covariance row is exactly zero outside its own block of coordinates and its blocks' a", q)

    // the finite differences
    sq    = sqrt(min(epsv))
    h     = .01 * sq
    DR    = J(rows(Jm), cols(Jm), 0)
    bnd   = J(1, cols(b), 0)
    nf    = 0
    worst = 0
    bmax  = 0
    wl    = ""
    for (j = 1; j <= cols(b); j++) {
        if (!fr[j]) {
            continue
        }
        k   = (cb[j] == "lam" ? kb[j] : 0)
        bp  = b
        bp[j] = b[j] + h
        fp  = tp_rerot(bp, stp, fac, ind, blkl, Ts, off, mv, epsv, k, rst)
        bp[j] = b[j] - h
        fm  = tp_rerot(bp, stp, fac, ind, blkl, Ts, off, mv, epsv, k, rst)
        bp[j] = b[j] + 2 * h
        fp2 = tp_rerot(bp, stp, fac, ind, blkl, Ts, off, mv, epsv, k, rst)
        bp[j] = b[j] - 2 * h
        fm2 = tp_rerot(bp, stp, fac, ind, blkl, Ts, off, mv, epsv, k, rst)
        DR[., j] = ((4 * (fp - fm) / (2 * h) - (fp2 - fm2) / (4 * h)) / 3)'
        jm     = max((1, max(abs(Jm[., j]))))
        bnd[j] = 10 * (1.5 * ((k > 0 ? epsT[k] : 0) + epsA) / h + 4 * (h / sq)^4 * jm) + 1e-10 * jm
        e1     = max(abs(DR[., j] - Jm[., j]))
        if (missing(DR[., j]) | e1 > bnd[j]) {
            nf++
        }
        if (e1 / bnd[j] > worst) {
            worst = e1 / bnd[j]
            wl    = stp[j, 1] + ":" + stp[j, 2]
        }
        bmax = max((bmax, bnd[j] / jm))
    }
    printf("{txt}  %s: %g free columns, h %g, worst error/bound %9.2e at %s, largest bound/max(1,|J|) %9.2e\n",
           tag, sum(fr), h, worst, wl, bmax)
    tp_ok(tag + " DECIDING: J equals the derivative of the re-rotation, every free column (" + strofreal(nf) + " beyond the bound)", nf == 0)
    tp_ok(tag + ": non-vacuity, the bound is at most 1e-4 per unit of max(1,|J|) (" + strofreal(bmax, "%9.2e") + ")", bmax <= 1e-4)

    // negative controls: 1% of the largest a-entry of each wanted class (V and Pkl: on either block)
    cls = tokens(want)
    for (q = 1; q <= cols(cls); q++) {
        for (l = 1; l <= (cls[q] == "V" | cls[q] == "Pkl" ? 2 : 1); l++) {
            e1 = 0
            r  = 0
            cc = 0
            for (i = 1; i <= rows(rst); i++) {
                for (j = 1; j <= cols(b); j++) {
                    if (cr[i] == cls[q] & cb[j] == "lam" & fr[j]) {
                        if (kb[j] == (l == 1 ? kr[i] : lr[i]) & abs(Jm[i, j]) > e1) {
                            e1 = abs(Jm[i, j])
                            r  = i
                            cc = j
                        }
                    }
                }
            }
            if (r == 0) {
                // a one-factor block has no rotation: its a never enters a path or covariance row
                tp_ok(tag + ": a " + cls[q] + " row reads side " + strofreal(l) + "'s a, or that side is a one-factor block", min(mv) == 1)
                continue
            }
            e2 = abs(DR[r, cc] - 1.01 * Jm[r, cc])
            tp_ok(tag + ": negative control, " + cls[q] + " row " + rst[r, 1] + ":" + rst[r, 2] + " by " + stp[cc, 1] + ":" + stp[cc, 2] +
                  " (entry " + strofreal(Jm[r, cc], "%9.2e") + ") x 1.01 is beyond the bound, with a margin of 10",
                  e2 > bnd[cc] & .01 * e1 > 10 * bnd[cc])
        }
    }
}

// ---- check C: declared order ----------------------------------------------------------------------------------
// run 1 (bl1) against run 2 (bl2) on the same fit; ren: "F1 F2" pairs whose names swap, "" for none
void tp_checkC(string scalar c, string scalar bl1, string scalar bl2, string scalar ren)
{
    string scalar txt, tag
    string matrix n1, n2
    string rowvector rr
    real matrix V1, V2, J1, B, Vu
    real rowvector b1, b2
    real colvector pm
    real scalar i, k, r1, r2

    tag = "C " + c + " [" + bl1 + "] against [" + bl2 + "]"
    txt = tp_fit(c, 4, "TP_bn", "TP_V")
    tp_hooks(1)
    dwlsmv_m11_efa_rotate_mb("TP_bn", txt, bl1, "", "", "TP_nb", "TP_l", "TP_p", "TP_i")
    r1 = dwlsmv_m11_efa_se_mb("TP_bn", "TP_V", txt, "TP_nb", "TP_l", "TP_p", "TP_Va", bl1, "TP_i")
    J1 = *findexternal("dwlsmv_m11_efa_J")
    tp_hooks(0)
    dwlsmv_m11_efa_rotate_mb("TP_bn", txt, bl2, "", "", "TP_nc", "TP_l", "TP_p", "TP_i")
    r2 = dwlsmv_m11_efa_se_mb("TP_bn", "TP_V", txt, "TP_nc", "TP_l", "TP_p", "TP_Vb", bl2, "TP_i")
    tp_ok(tag + ": both runs give e(V)", r1 == 0 & r2 == 0)
    if (r1 != 0 | r2 != 0) {
        return
    }
    n1 = st_matrixcolstripe("TP_nb")
    n2 = st_matrixcolstripe("TP_nc")
    b1 = st_matrix("TP_nb")
    b2 = st_matrix("TP_nc")
    V1 = st_matrix("TP_Va")
    V2 = st_matrix("TP_Vb")
    Vu = st_matrix("TP_V")
    rr = tokens(ren)
    for (i = 1; i <= rows(n2); i++) {
        for (k = 1; k <= cols(rr); k = k + 2) {
            n2[i, .] = subinstr(subinstr(subinstr(n2[i, .], rr[k], "@"), rr[k + 1], rr[k]), "@", rr[k + 1])
        }
    }
    pm = J(rows(n1), 1, 0)
    for (i = 1; i <= rows(n1); i++) {
        pm[i] = tp_col(n2, n1[i, 1], n1[i, 2])
        if (pm[i] == 0 & n1[i, 1] == "/") {
            pm[i] = tp_covcol(n2, tp_ends(n1[i, 2])[1], tp_ends(n1[i, 2])[2])
        }
    }
    tp_ok(tag + ": every column has its counterpart by name", all(pm :> 0) & rows(uniqrows(pm)) == rows(n1))
    if (any(pm :== 0)) {
        return
    }
    tp_ok(tag + ": the same estimates (" + strofreal(max(abs(b1 - b2[pm'])), "%9.2e") + ")",
          max(abs(b1 - b2[pm'])) <= 100 * epsilon(1) * max((1, max(abs(b1)))))
    B = 100 * (cols(Vu) + 8) * epsilon(1) * abs(J1) * abs(Vu) * abs(J1)'
    tp_ok(tag + ": the same covariance, every element within its rounding bound",
          all(abs(V1 - V2[pm, pm']) :<= B) & max(B) < 1e-9)
}

// ---- check E: key 5 of a predicted block -------------------------------------------------------------------------
void tp_key5()
{
    real matrix L, P, Z, a, b2, d, L3, P3
    real rowvector o

    // two identical columns, a third different; Z zero rows. Column 2 is larger in one group at a time
    L  = (.7, .7, .1 \ .6, .6, .2 \ .1, .1, .8)
    P  = (1, .3, .2 \ .3, 1, .2 \ .2, .2, 1)
    Z  = J(2, 3, 0)
    a  = (.1, .2, .9 \ 0, 0, 0)
    b2 = (.5, .4, .9 \ 0, 0, 0)
    d  = (.6, .3, .9 \ 0, 0, 0)
    tp_ok("E1 key 5: paths in decide before paths out and covariances", tp_same(dwlsmv_m11_efa_key5ord(L, P, a, b2, d), (2, 1, 3)))
    tp_ok("E2 key 5: paths out decide when the paths in tie, against the covariances",
          tp_same(dwlsmv_m11_efa_key5ord(L, P, Z, a, d), (2, 1, 3)))
    tp_ok("E3 key 5: covariances decide when both sets of paths tie", tp_same(dwlsmv_m11_efa_key5ord(L, P, Z, Z, a), (2, 1, 3)))
    tp_ok("E4 key 5: the larger column already first stays", tp_same(dwlsmv_m11_efa_key5ord(L, P, b2, a, a), (1, 2, 3)))
    // the rows are read in order: row 1 ties, row 2 decides
    tp_ok("E5 key 5: the first outside factor's row is read first",
          tp_same(dwlsmv_m11_efa_key5ord(L, P, (.2, .2, 0 \ .1, .3, 0), b2, d), (2, 1, 3)))
    // Phi distinguishes the two columns (key 4 has decided): no exchange, whatever key 5 says
    P3 = (1, .3, .4 \ .3, 1, .2 \ .4, .2, 1)
    tp_ok("E6 key 5: columns told apart by Phi (key 4) are not exchanged", tp_same(dwlsmv_m11_efa_key5ord(L, P3, a, a, a), (1, 2, 3)))
    // the loadings differ: not a tie
    L3 = (.7, .7, .1 \ .6, .5, .2 \ .1, .1, .8)
    o  = dwlsmv_m11_efa_key5ord(L3, P, a, a, a)
    tp_ok("E7 key 5: columns with different loadings are not exchanged", tp_same(o, (1, 2, 3)))
    // three tied columns with equal Phi entries. The GROUP is compared over all columns before the next group:
    // paths in (.3, .3, .1) leave 1 and 2 tied, paths out put 2 before 1; column 3 last
    L3 = J(1, 3, 1) # (.7 \ .6)
    P3 = (1, .3, .3 \ .3, 1, .3 \ .3, .3, 1)
    tp_ok("E8 key 5: three tied columns, two groups needed",
          tp_same(dwlsmv_m11_efa_key5ord(L3, P3, (.3, .3, .1), (.1, .2, .9), (.9, .1, .9)), (2, 1, 3)))
}

// the loop under a stub that returns an exact tie: two blocks, b2 predicted by G and by b1; G -> F3 .2, F4 .4
void tp_key5loop()
{
    string matrix stp
    real rowvector b

    stp = ("y1", "F1" \ "y1", "F2" \ "y2", "F1" \ "y2", "F2" \ "y3", "F3" \ "y3", "F4" \ "y4", "F3" \ "y4", "F4" \
           "F3", "G" \ "F4", "G" \ "F3", "F1" \ "F4", "F1" \ "F3", "F2" \ "F4", "F2" \
           "/", "cov(F1,F2)" \ "/", "cov(e.F3,e.F4)" \ "/", "var(G)")
    b   = (.7, .1, .1, .7, .5, .5, .6, .6, .2, .4, .9, .1, .8, .05, 0, 0, 1)
    st_matrix("TP_k5b", b)
    st_matrixcolstripe("TP_k5b", stp)
    dwlsmv_m11_efa_rotate_mb("TP_k5b", "factor F1 F2 G F3 F4;ind y1 y2 y3 y4", "F1 F2 | F3 F4", "", "",
                             "TP_k5n", "TP_k5l", "TP_k5p", "TP_k5i")
}

void tp_key5read()
{
    real rowvector b
    string matrix s

    b = st_matrix("TP_k5n")
    s = st_matrixcolstripe("TP_k5n")
    tp_ok("E9 the loop: G (in no block) is read before the earlier block, so the tied columns are exchanged: every path into b2",
          tp_same(b[(tp_col(s, "F3", "G"), tp_col(s, "F4", "G"), tp_col(s, "F3", "F1"), tp_col(s, "F4", "F1"), tp_col(s, "F3", "F2"), tp_col(s, "F4", "F2"))],
                  (.4, .2, .1, .9, .05, .8)))
}

// ---- check F: error paths, code 6 in the predicted block ----------------------------------------------------------
void tp_errsetup()
{
    external string scalar TP_txt
    string matrix s

    TP_txt = tp_fit("mbg", 4, "TP_bn", "TP_V")
    dwlsmv_m11_efa_rotate_mb("TP_bn", TP_txt, "F1 F2 | F3 F4", "", "", "TP_nb", "TP_l", "TP_p", "TP_i")
    // 1: a path within block 2 (the path F3:G renamed); 2: an exogenous F1 with e.F3 (cov(e.F3,e.F4) renamed);
    // 3: a block factor's error term with an EXOGENOUS outside factor
    s = st_matrixcolstripe("TP_bn")
    s[tp_col(s, "F3", "G"), .] = ("F3", "F4")
    st_matrix("TP_e1", st_matrix("TP_bn"))
    st_matrixcolstripe("TP_e1", s)
    s = st_matrixcolstripe("TP_bn")
    s[tp_covcol(s, "F3", "F4"), .] = ("/", "cov(F1,e.F3)")
    st_matrix("TP_e2", st_matrix("TP_bn"))
    st_matrixcolstripe("TP_e2", s)
    s = st_matrixcolstripe("TP_bn")
    s[tp_covcol(s, "F3", "F4"), .] = ("/", "cov(e.F3,G)")
    st_matrix("TP_e3", st_matrix("TP_bn"))
    st_matrixcolstripe("TP_e3", s)
}

void tp_err(real scalar rot, string scalar bn)
{
    external string scalar TP_txt

    if (rot) {
        dwlsmv_m11_efa_rotate_mb(bn, TP_txt, "F1 F2 | F3 F4", "", "", "TP_xn", "TP_xl", "TP_xp", "TP_xi")
    }
    else {
        (void) dwlsmv_m11_efa_se_mb(bn, "TP_V", TP_txt, "TP_nb", "TP_l", "TP_p", "TP_xV", "F1 F2 | F3 F4", "TP_i")
    }
}

// the classifier of se_mb alone. In se_mb a construction whose own guard is missing still stops at a later one, also
// rc 3498 (mutants D13b-M12, M13), so se_mb's return code does not say which guard fired; here only the guard can stop.
void tp_errkind(string scalar bn)
{
    real colvector bk, bl, ri, kind
    string colvector s1, s2

    kind = dwlsmv_m11_efa_se_kind(st_matrixcolstripe(bn), "y" :+ strofreal(1..15), ("F1", "F2", "F3", "F4", "G"),
                                  (1, 1, 2, 2, 0), "G", bk, bl, s1, s2, ri)
    if (anyof(kind, 0)) _error(9, "an unclassified column")
}

// y7:F3 = 0 on mbp: F3's anchor in the predicted block vanishes, code 6 in block 2 only, e(V) not written
void tp_chart()
{
    string scalar txt
    real rowvector b
    real scalar ret

    txt = tp_fit("mbp", 4, "TP_bn", "TP_V")
    b   = st_matrix("TP_bn")
    b[tp_col(st_matrixcolstripe("TP_bn"), "y7", "F3")] = 0
    st_matrix("TP_d", b)
    st_matrixcolstripe("TP_d", st_matrixcolstripe("TP_bn"))
    dwlsmv_m11_efa_rotate_mb("TP_d", txt, "F1 F2 | F3 F4", "", "", "TP_nd", "TP_ld", "TP_pd", "TP_id")
    (void) _stata("capture matrix drop TP_Vd", 1)
    ret = dwlsmv_m11_efa_se_mb("TP_d", "TP_V", txt, "TP_nd", "TP_ld", "TP_pd", "TP_Vd", "F1 F2 | F3 F4", "TP_id")
    tp_ok("F code 6 in the predicted block only (got '" + st_local("rot_se_status") + "'), its anchors y7 y8, e(V) withheld",
          ret == 1 & st_local("rot_se_status") == "0 6" & st_local("rot_anchors_b1") == "" & st_local("rot_anchors_b2") == "y7 y8" &
          rows(st_matrix("TP_Vd")) == 0)
}

end

* data for case mb2 (no fixture has two outside predictors of a predicted block): G, H -> b1 -> b2 -> J, 21 items of
* four categories, N = 5000
capture program drop tp_sim2
program tp_sim2
    drop _all
    set seed 20261225
    quietly set obs 5000
    generate double G  = rnormal()
    generate double H  = .3 * G + sqrt(1 - .09) * rnormal()
    generate double u  = rnormal()
    generate double F1 = .5 * G + .2 * H + u
    generate double F2 = -.1 * G + .6 * H + .3 * u + sqrt(1 - .09) * rnormal()
    replace u = rnormal()
    generate double F3 = .5 * F1 + .1 * F2 + u
    generate double F4 = .2 * F1 + .5 * F2 + .3 * u + sqrt(1 - .09) * rnormal()
    generate double J  = .5 * F3 + .3 * F4 + rnormal()
    local j 0
    foreach f in F1 F1 F1 F2 F2 F2 F3 F3 F3 F4 F4 F4 G G G H H H J J J {
        local ++j
        quietly summarize `f'
        generate double z = .8 * (`f' - r(mean)) / r(sd) + .6 * rnormal()
        generate byte y`j' = (z > -.7) + (z > 0) + (z > .7)
        drop z
    }
    keep y*
end

capture program drop tp_do
program tp_do
    args file what a1 a2 a3 a4
    if "`file'" == "sim2" tp_sim2
    else quietly import delimited using "fixtures/data/esem_mb_`file'.csv", clear varnames(1) delimiters(",")
    capture noisily mata: tp_check`what'("`a1'", "`a2'", "`a3'"`=cond("`what'"=="A", "", `", "`a4'""')')
    if _rc {
        display as error "  `what' `a1': the Mata call aborted, rc " _rc "; the check FAILS"
        mata: TP_N = TP_N + 1
        mata: TP_NF = TP_NF + 1
    }
end

local b2 "F1 F2 | F3 F4"
local b3 "F1 F2 | F3 F4 | F5 F6 F7"
display as text "A. the four predicted D8 cases against lavaan and Mplus"
tp_do mbp A mbp "`b2'" ".0001 .0001"
tp_do mbc A mbc "`b3'" ".001 .001 .001"
tp_do mbo A mbo "`b2'" ".0001 .0001"
tp_do mbg A mbg "`b2'" ".0001 .0001"
display as text "B, D. J against finite differences of the re-rotation; the table map; sigma"
tp_do mbp B mbp  "`b2'" ".0003 .003" "lam V"
tp_do mbc B mbc  "`b3'" "" "lam V"
tp_do mbo B mbo  "`b2'" "" "lam V Beo"
tp_do mbg B mbg  "`b2'" "" "lam Boe Beo"
tp_do mbg B mbgE "`b2'" "" "lam Boe Beo Peo"
tp_do mbo B mbW  "`b2'" "" "lam Beo Pkl"
tp_do mbc B mbY  "`b2'" "" "lam V Boe Peo"
tp_do sim2 B mb2  "`b2'" "" "lam V Boe Beo"
tp_do mbp B m1a  "F1 | F3 F4" "" "V"
tp_do mbp B m1b  "F1 F2 | F3" "" "V"
display as text "C. declared order of the blocks and of the factors"
tp_do mbp C mbp "`b2'" "F3 F4 | F1 F2" ""
tp_do mbc C mbc "`b3'" "F5 F6 F7 | F1 F2 | F3 F4" ""
tp_do mbo C mbW "`b2'" "F3 F4 | F1 F2" ""
tp_do mbp C mbp "`b2'" "F2 F1 | F4 F3" "F1 F2 F3 F4"
display as text "F. error paths, rc 3498 exactly; code 6"
quietly import delimited using "fixtures/data/esem_mb_mbg.csv", clear varnames(1) delimiters(",")
mata: tp_errsetup()
forvalues e = 1/3 {
    foreach r in 1 0 {
        capture mata: tp_err(`r', "TP_e`e'")
        local rc = _rc
        mata: tp_ok("F: construction `e', " + (`r' ? "rotate_mb" : "se_mb") + ": rc 3498 exactly (got `rc')", `rc' == 3498)
    }
}
capture mata: tp_errkind("TP_bn")
local rc = _rc
mata: tp_ok("F: the classifier accepts the unchanged table (rc `rc')", `rc' == 0)
forvalues e = 1/3 {
    capture mata: tp_errkind("TP_e`e'")
    local rc = _rc
    mata: tp_ok("F: construction `e', the classifier alone: rc 3498 exactly (got `rc')", `rc' == 3498)
}
quietly import delimited using "fixtures/data/esem_mb_mbp.csv", clear varnames(1) delimiters(",")
mata: tp_chart()
display as text "E. key 5 of a predicted block"
mata: tp_key5()
foreach f in dwlsmv_geomin dwlsmv_m11_efa_rot1 dwlsmv_m11_efa_rotloop dwlsmv_m11_efa_rotate_mb {
    capture mata: mata drop `f'()
}
mata:
real matrix dwlsmv_geomin(real matrix A, real scalar eps, real scalar nstart, real matrix Phi, real rowvector info,
                          | real scalar maxit, real matrix Tf, real matrix Boe, real matrix Poe)
{
    Phi  = I(cols(A))
    info = (1, 1, 1, 1, 0, 0, eps, .)
    Tf   = I(cols(A))
    return(A)
}
end
capture noisily mata: tp_key5loop()
local rc = _rc
mata: tp_ok("E9 the loop runs on the hand-written table (rc `rc')", `rc' == 0)
if `rc' == 0 {
    mata: tp_key5read()
}
* E10 (D15b): the same tie under a rotation that is not the identity, T = (1, .6 \ 0, .8): key 5 reads the ROTATED rows
capture mata: mata drop dwlsmv_geomin()
mata:
real matrix dwlsmv_geomin(real matrix A, real scalar eps, real scalar nstart, real matrix Phi, real rowvector info,
                          | real scalar maxit, real matrix Tf, real matrix Boe, real matrix Poe)
{
    Tf   = (1, .6 \ 0, .8)
    Phi  = (1, .6 \ .6, 1)
    info = (1, 1, 1, 1, 0, 0, eps, .)
    return((.5, .5 \ .6, .6))
}
// one block F3 F4; G predicts it, H is predicted by it, J (<- G) covaries with its disturbances
void tp_key5rot(string scalar what, real rowvector c, real rowvector q, real rowvector want)
{
    string matrix stp, s
    real rowvector b, n

    stp = ("y3", "F3" \ "y3", "F4" \ "y4", "F3" \ "y4", "F4" \ "F3", "G" \ "F4", "G" \ "J", "G" \
           "/", "cov(e.F3,e.F4)" \ "/", "cov(e.F3,e.J)" \ "/", "cov(e.F4,e.J)" \ "/", "var(G)" \ "/", "var(e.J)")
    b   = (.8, .4, .96, .48, c, .3, 0, q, 1, 1)
    st_matrix("TP_k5b", b)
    st_matrixcolstripe("TP_k5b", stp)
    dwlsmv_m11_efa_rotate_mb("TP_k5b", "factor F3 F4 G J;ind y3 y4", "F3 F4", "", "", "TP_k5n", "TP_k5l", "TP_k5p", "TP_k5i")
    n = st_matrix("TP_k5n")
    s = st_matrixcolstripe("TP_k5n")
    n = n[(tp_col(s, "F3", "G"), tp_col(s, "F4", "G"), tp_covcol(s, "F3", "J"), tp_covcol(s, "F4", "J"))]
    tp_ok("E10 " + what + ": worst " + strofreal(max(abs(n - want)), "%9.2e"), !missing(n) & max(abs(n - want)) <= 1e-14)
}
end
* raw paths (.5, .4), rotated (.5, .62): exchanged, though the raw ones are in order
capture noisily mata: tp_key5rot("paths in, rotated, decide", (.5, .4), (.1, .1), (.62, .5, .14, .1))
local rc = _rc
mata: tp_ok("E10 the paths-in case runs (rc `rc')", `rc' == 0)
* free paths of value 0 tie before and after the rotation, so the covariances decide: raw covariances (.5, .4), rotated (.5, .62)
capture noisily mata: tp_key5rot("covariances, rotated, decide when the paths tie", (0, 0), (.5, .4), (0, 0, .62, .5))
local rc = _rc
mata: tp_ok("E10 the covariance case runs (rc `rc')", `rc' == 0)
foreach f in dwlsmv_geomin dwlsmv_m11_efa_rot1 dwlsmv_m11_efa_rotloop dwlsmv_m11_efa_rotate_mb {
    capture mata: mata drop `f'()
}
mata: mata mlib index

mata: rmexternal("dwlsmv_m11_st")
mata: tp_hooks(0)
adopath - "`here'/src/ado"
adopath - "`here'/build"
mata: st_local("nchk", strofreal(TP_N))
mata: st_local("nfail", strofreal(TP_NF))
display as text _n "test_esem_mb_pred: `nchk' checks, " `nchk' - `nfail' " passed, `nfail' failed"
if `nfail' {
    display as error "test_esem_mb_pred: `nfail' failure(s)"
    exit 9
}
display as result "test_esem_mb_pred: rotation and covariance of predicted blocks pass"
exit 0
