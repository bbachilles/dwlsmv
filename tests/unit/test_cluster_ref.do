*! Executed under StataMP 18 on 2026-12-30.
*!
*! vce(cluster id), the numbers (spec Module 12, "Clustered data", Checks; derivation cluster-robust.qmd).
*! Reference: fixtures/expected/cluster_ref.csv (gen_cluster_ref.R: base R from other formulas, and lavaan 0.7-2).
*! Data: cluster_one (id 16 unequal clusters, idb 40) and cluster_two (two groups, 12 and 10 clusters).
*!
*!   1  Stage 1 with cluster codes: s, Gamma, Gamma_C and every deleted estimate against R, 1e-8 abs + rel
*!   2  the same against lavaan. A correlation outside 1e-8 passes only by the Newton-step rule of
*!      test_fit_groups.do; Gamma_C is compared at lavaan's own correlations, 1e-12 abs + rel, times (N-1)/N
*!      A pair repaired for an empty cell (three binary items): Gamma_C and Gamma_J with psibar psibar', the deletions
*!   3  from R's own matrices, bound 1e-8 relative: Gamma_J, standard errors and nu with both methods, the
*!      traces with and without the correction, F, e, f, p and nu for d = 1 and d > 1, one and two groups, the floor
*!      binding and not, a restriction in group 2 only
*!   4  nu alone against the J x J matrix B: 16 sets of sizes and design effects, both limits of r; 1e-10
*!   5  uncorrected T3 against lavaan's scaled.shifted, whose traces carry N/(N-1); 1e-6 + 1e-5 rel
*!   6  the commands: e(b), standard errors, e(df_b), e(T3), e(T3_unc), the baseline, r(steps), one and two groups;
*!      standard errors against lavaan with nojackknife; rotated efa() estimates and standard errors against lavaan
*!      Tiers: spec 7.2. nu, e and f have no row there: 1e-4 relative, set before the first run, from the
*!      standard-error row (a ratio of two variances, each good to 2e-5) with room for its derivative
*!   7  negative controls: weights from Gamma_C or Gamma_J, Gamma_J in the test of fit, no correction, and a
*!      baseline that keeps Tr(M_B) = D_B, each outside the tolerance of its check
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16
clear all
set more off
set linesize 200

quietly do tools/build_mlib.do
local here `c(pwd)'
adopath ++ "`here'/build"
adopath ++ "`here'/src/ado"
mata: mata mlib index

import delimited using "fixtures/expected/cluster_ref.csv", clear varnames(1) delimiters(",") stringcols(_all)
mata: CRK = st_sdata(., ("block", "name"))
mata: CRR = strtoreal(st_sdata(., ("row", "col")))
mata: CRV = st_sdata(., "value")
foreach w in one two {
    import delimited using "fixtures/data/cluster_`w'.csv", clear varnames(1) delimiters(",") stringcols(_all)
    quietly destring *, replace
    tempfile `w'
    quietly save ``w''
}
global CR_NF 0

mata:

real matrix cr(string scalar b, string scalar n)
{
    external string matrix CRK, CRV
    external real matrix CRR
    real colvector ix
    real matrix X
    real scalar i

    ix = selectindex((CRK[., 1] :== b) :& (CRK[., 2] :== n))
    if (!length(ix)) {
        _error("no reference " + b + " " + n)
    }
    X = J(max(CRR[ix, 1]), max(CRR[ix, 2]), .)
    for (i = 1; i <= length(ix); i++) {
        X[CRR[ix[i], 1], CRR[ix[i], 2]] = strtoreal(CRV[ix[i]])
    }
    if (missing(X)) {
        _error("a hole in the reference " + b + " " + n)
    }
    return(X)
}

// the largest gap over its tolerance; a missing value or another shape is a failure
real scalar cr_gap(real matrix a, real matrix b, real scalar at, real scalar rt)
{
    if (rows(a) != rows(b) | cols(a) != cols(b)) {
        return(1e99)
    }
    if (missing(a) | missing(b)) {
        return(1e99)
    }
    return(max(abs(a - b) :/ (at :+ rt :* abs(b))))
}

void cr_ok(string scalar what, real matrix a, real matrix b, real scalar at, real scalar rt)
{
    real scalar r

    r = cr_gap(a, b, at, rt)
    printf("%s %-58s ratio %9.2e (abs %g, rel %g)\n", (r <= 1 ? "  ok    " : "  FAILED"), what, r, at, rt)
    if (!(r <= 1)) {
        st_global("CR_NF", strofreal(strtoreal(st_global("CR_NF")) + 1))
    }
}

void cr_not(string scalar what, real matrix a, real matrix b, real scalar at, real scalar rt)
{
    real scalar r

    r = cr_gap(a, b, at, rt)
    printf("%s control: %-49s ratio %9.2e\n", (r > 1 ? "  ok    " : "  FAILED"), what, r)
    if (!(r > 1)) {
        st_global("CR_NF", strofreal(strtoreal(st_global("CR_NF")) + 1))
    }
}

real colvector cr_code(real colvector x)
{
    real colvector u, c
    real scalar i

    u = uniqrows(x)
    c = J(rows(x), 1, .)
    for (i = 1; i <= rows(u); i++) {
        c[selectindex(x :== u[i])] = J(sum(x :== u[i]), 1, i)
    }
    return(c)
}

// the score of a pair at rho, thresholds from the same data (test_fit_groups.do)
real scalar cr_score(real matrix n, real scalar rho)
{
    real colvector ti, tj, a, b

    a  = quadrowsum(n)
    b  = quadcolsum(n)'
    ti = invnormal(quadrunningsum(a)[|1 \ rows(a) - 1|] :/ quadsum(a))
    tj = invnormal(quadrunningsum(b)[|1 \ rows(b) - 1|] :/ quadsum(b))
    return(quadsum(n :* (dwlsmv_dcellprob_rho(ti, tj, rho) :/ dwlsmv_cellprob(ti, tj, rho))) / quadsum(n))
}

// one row of statistics against lavaan's: the tier, else lavaan's own unfinished Newton step
real scalar cr_lav(real colvector s, real colvector v, real matrix Y, struct dwlsmv_statmap scalar m, real scalar nat)
{
    real scalar i, bad, So, Sl, Sp
    real matrix n

    bad = 0
    for (i = 1; i <= m.D; i++) {
        if (cr_gap(s[i], v[i], 1e-8, 1e-8) <= 1) {
            continue
        }
        if (m.stat_type[i] != 2) {
            bad++
            continue
        }
        n  = dwlsmv_crosstab(Y[., m.var_i[i]], Y[., m.var_j[i]], m.K[m.var_i[i]], m.K[m.var_j[i]])
        So = cr_score(n, s[i])
        Sl = cr_score(n, v[i])
        Sp = (cr_score(n, s[i] + 1e-5) - cr_score(n, s[i] - 1e-5)) / 2e-5
        if (abs(So) > 1e-12 | abs(v[i] - s[i]) > 2 * abs(Sl) / abs(Sp) | sign(v[i] - s[i]) != sign(Sl / Sp)) {
            bad++
        }
        nat++
    }
    return(bad)
}

// Gamma_C at given correlations, all else ours
real matrix cr_gcat(real matrix Y, struct dwlsmv_stage1 scalar st, real colvector cl, real colvector rho)
{
    struct dwlsmv_pairfit colvector pairs
    struct dwlsmv_pairfit scalar f
    struct dwlsmv_statmap scalar m
    real colvector ti, tj
    real matrix P
    real scalar k, i, j

    m     = st.map
    pairs = dwlsmv_pairfit(m.P, 1)
    for (k = 1; k <= m.P; k++) {
        i     = m.var_i[m.T + k]
        j     = m.var_j[m.T + k]
        ti    = st.s[|m.Coff[i] + 1 \ m.Coff[i] + m.C[i]|]
        tj    = st.s[|m.Coff[j] + 1 \ m.Coff[j] + m.C[j]|]
        f     = dwls_polychoric(Y[., i], Y[., j], ti, tj)
        f.rho = rho[k]
        dwlsmv_pairinfo(f, ti, tj, rho[k], dwlsmv_crosstab(Y[., i], Y[., j], m.K[i], m.K[j]) :/ rows(Y))
        f.i   = i
        f.j   = j
        pairs[k] = f
    }
    P = dwlsmv_psi_matrix(Y, m, pairs, dwlsmv_psi_tau_stack(Y, m))
    // lavaan does not centre the sums; at its own correlations the mean of psi is about 1e-8 and not zero
    return(dwlsmv_cl_gamma(P, cl, J(m.D, 1, 0)))
}

// checks 1 and 2 for one group; returns Stage 1
struct dwlsmv_stage1 scalar cr_stage(string scalar b, real matrix Y, real colvector id, real scalar withlav)
{
    struct dwlsmv_stage1 scalar st
    real colvector cl
    real matrix S, L, LG
    real scalar c, bad, nat, k
    string rowvector nm

    cl = cr_code(id)
    k  = max(Y) + 1
    st = dwls_sample_stats(Y, J(cols(Y), 1, k), 0, cl)
    nm = "y" :+ strofreal(1..cols(Y))
    S  = dwlsmv_cl_delete(Y, st.map, cl, nm, strofreal(uniqrows(id)), "")
    cr_ok(b + ": s",       st.s,      cr(b, "s"),    1e-8, 1e-8)
    cr_ok(b + ": Gamma",   st.Gamma,  cr(b, "G"),    1e-8, 1e-8)
    cr_ok(b + ": Gamma_C", st.GammaC, cr(b, "GC"),   1e-8, 1e-8)
    cr_ok(b + ": deleted estimates", S, cr(b, "sdel"), 1e-8, 1e-8)
    cr_ok(b + ": cluster sizes", st.nclus, cr(b, "n"), 0, 1e-15)
    LG  = cr_gcat(Y, st, cl, cr(b, "s_lav")[|st.map.T + 1 \ st.map.D|])
    cr_ok(b + ": Gamma_C at lavaan's correlations", LG, cr(b, "GC_lav"), 1e-12, 1e-12)
    nat = 0
    bad = cr_lav(st.s, cr(b, "s_lav"), Y, st.map, nat)
    cr_ok(b + ": s against lavaan, misses", bad, 0, .5, 0)
    if (withlav) {
        L   = cr(b, "sdel_lav")
        bad = 0
        for (c = 1; c <= rows(S); c++) {
            bad = bad + cr_lav(S[c, .]', L[c, .]', Y[selectindex(cl :!= c), .], st.map, nat)
        }
        cr_ok(b + ": deleted estimates against lavaan, misses", bad, 0, .5, 0)
    }
    printf("          %g of the comparisons above by the Newton-step rule\n", nat)
    return(st)
}

// Stage 1 with every number from R, jk = 1 with the deleted estimates
struct dwlsmv_stage1 scalar cr_fromR(string scalar b, struct dwlsmv_statmap scalar map, real scalar jk)
{
    struct dwlsmv_stage1 scalar st

    st.map    = map
    st.s      = cr(b, "s")
    st.Gamma  = cr(b, "G")
    st.GammaC = cr(b, "GC")
    st.nclus  = cr(b, "n")
    st.N      = quadsum(st.nclus)
    st.psibar = J(map.D, 1, 0)
    st.bound  = J(map.P, 1, 0)
    if (jk) {
        st.sdel = cr(b, "sdel")
    }
    return(st)
}

void cr_layers(string scalar b, string scalar tag, string scalar vtag, real matrix D, struct dwlsmv_stage1 vector sc,
               struct dwlsmv_stage1 vector sj)
{
    real rowvector t, r
    real scalar N, G, g
    real matrix V, w
    real scalar df

    G = length(sc)
    N = 0
    for (g = 1; g <= G; g++) {
        N = N + sc[g].N
    }
    w  = 1 :/ diagonal(dwlsmv_omega(sc))
    df = rows(D) - cols(D)
    V  = dwlsmv_acov(D, dwlsmv_omega(sc, 2), w)
    cr_ok(b + tag + ": standard errors, no jackknife", sqrt(diagonal(V) / (N - G)), cr(b, "se" + vtag + "_C"), 0, 1e-8)
    V  = dwlsmv_acov(D, dwlsmv_omega(sj, 2), w)
    cr_ok(b + tag + ": standard errors, jackknife", sqrt(diagonal(V) / (N - G)), cr(b, "se" + vtag + "_J"), 0, 1e-8)
    cr_ok(b + tag + ": nu, no jackknife", dwlsmv_cl_nupar(dwlsmv_cl_vparts(D, sc, 2), dwlsmv_cl_vparts(D, sc, 0), sc)',
          cr(b, "nu" + vtag + "_C"), 0, 1e-8)
    cr_ok(b + tag + ": nu, jackknife", dwlsmv_cl_nupar(dwlsmv_cl_vparts(D, sj, 2), dwlsmv_cl_vparts(D, sj, 0), sj)',
          cr(b, "nu" + vtag + "_J"), 0, 1e-8)
    r = cr(b, "T3" + vtag)
    t = dwlsmv_cl_t3(D, sj, df)
    cr_ok(b + tag + ": traces of T3", t, r[(1, 2, 3)], 0, 1e-8)
    cr_not(b + tag + ": Gamma_J in the test of fit",
           dwlsmv_cl_gtraces(D, w, dwlsmv_omega(sj, 2), rows(D))[2, .], r[(1, 2)], 0, 1e-5)
    cr_not(b + tag + ": weights from Gamma_C", dwlsmv_traces(D, dwlsmv_omega(sc, 1))[(1, 2)], r[(1, 2)], 0, 1e-5)
    cr_not(b + tag + ": weights from Gamma_J", sqrt(diagonal(dwlsmv_acov(D, dwlsmv_omega(sj, 2))) / (N - G)),
           cr(b, "se" + vtag + "_J"), 1e-8, 1e-5)
}

void cr_diffs(string scalar b, string scalar nm, real matrix D1, real matrix D0, real scalar Td,
              struct dwlsmv_stage1 vector sc, struct dwlsmv_stage1 vector sj)
{
    // (F, e, f, p, nu, t1, t2, t2 corrected); R's ninth column says whether the floor binds
    cr_ok(b + " " + nm + ": F, no jackknife", dwlsmv_cl_diff(D1, D0, sc, Td), cr(b, "F_" + nm + "_C")[|1 \ 8|], 0, 1e-8)
    cr_ok(b + " " + nm + ": F, jackknife",    dwlsmv_cl_diff(D1, D0, sj, Td), cr(b, "F_" + nm + "_J")[|1 \ 8|], 0, 1e-8)
}

void cr_one()
{
    struct dwlsmv_stage1 vector sc, sj
    struct dwlsmv_stage1 scalar st
    real matrix Y, D
    real rowvector t, r
    real scalar i, k, df, TB
    string scalar b
    string rowvector v

    Y = st_data(., "y1 y2 y3 y4 y5 y6")
    v = ("id", "idb")
    for (i = 1; i <= 2; i++) {
        b     = "one_" + v[i]
        st    = cr_stage(b, Y, st_data(., v[i]), i == 1)
        sc    = dwlsmv_stage1(1, 1)
        sj    = dwlsmv_stage1(1, 1)
        sc[1] = cr_fromR(b, st.map, 0)
        sj[1] = cr_fromR(b, st.map, 1)
        D     = cr(b, "Delta")
        cr_ok(b + ": effective number from sizes", dwlsmv_cl_effn(sc), cr(b, "eff"), 0, 1e-10)
        cr_layers(b, "", "", D, sc, sj)
        cr_diffs(b, "d1", cr(b, "Delta_d1"), D, cr(b, "Td_d1"), sc, sj)
        cr_diffs(b, "d2", cr(b, "Delta_d2"), D, cr(b, "Td_d2"), sc, sj)
        // 5
        t  = dwlsmv_cl_t3(D, sc, cr(b, "df"))
        df = cr(b, "df")
        k  = cr(b, "lavfac")
        r  = dwlsmv_scaleshift(k * t[1], k^2 * t[2], df)
        cr_ok(b + ": uncorrected T3 against lavaan", r[1] * cr(b, "Traw") + r[2], cr(b, "T3_lav"), 1e-6, 1e-5)
        // the baseline
        r  = dwlsmv_fitidx_base(sc)
        cr_ok(b + ": baseline T3", r[1], cr(b, "base")[1], 1e-6, 1e-8)
        // the baseline that keeps Tr(M_B) = D_B, as without clusters
        TB = cr(b, "base")[2]
        t  = (15, quadsum((sc[1].GammaC[|13, 13 \ 27, 27|] :/ sqrt(diagonal(sc[1].Gamma)[|13 \ 27|] * diagonal(sc[1].Gamma)[|13 \ 27|]')) :^ 2))
        r  = dwlsmv_scaleshift(t[1], t[2], 15)
        cr_not(b + ": baseline with Tr(M_B) = D_B", r[1] * TB + r[2], cr(b, "base")[1], 1e-6, 1e-5)
    }
}

void cr_two()
{
    struct dwlsmv_stage1 vector sc, sj
    struct dwlsmv_stage1 scalar st
    real matrix Y
    real colvector g, id
    real rowvector T
    string rowvector lev
    string scalar b
    real scalar i, k

    Y   = st_data(., "y1 y2 y3 y4 y5")
    g   = st_data(., "g")
    id  = st_data(., "id")
    sc  = dwlsmv_stage1(2, 1)
    sj  = dwlsmv_stage1(2, 1)
    for (i = 1; i <= 2; i++) {
        b     = "two_" + strofreal(i)
        st    = cr_stage(b, Y[selectindex(g :== i), .], id[selectindex(g :== i)], 1)
        sc[i] = cr_fromR(b, st.map, 0)
        sj[i] = cr_fromR(b, st.map, 1)
    }
    cr_ok("two: effective number from sizes", dwlsmv_cl_effn(sc), cr("two", "eff"), 0, 1e-10)
    lev = ("configural", "thresholds", "metric", "scalar")
    T   = cr("two", "Traw")'
    for (k = 1; k <= 4; k++) {
        cr_layers("two", " " + lev[k], "_" + lev[k], cr("two", "Delta_" + lev[k]), sc, sj)
        if (k > 1) {
            cr_diffs("two", lev[k], cr("two", "Delta_" + lev[k - 1]), cr("two", "Delta_" + lev[k]), T[k] - T[k - 1], sc, sj)
        }
    }
    cr_diffs("two", "x1", cr("two", "Delta_metric"), cr("two", "Delta_x1"), 5, sc, sj)
    cr_diffs("two", "x2", cr("two", "Delta_configural"), cr("two", "Delta_x2"), 6, sc, sj)
}

// a repaired pair: psi's mean is not zero, so both of its terms in Gamma_C, and the one in Gamma_J, count (CL4, CS-8)
void cr_rep()
{
    struct dwlsmv_stage1 scalar st
    real matrix Y, y, Z
    real colvector id, cl
    real scalar nJ

    y   = st_data(., "y1 y4 y5")
    id  = st_data(., "id")
    Y   = (y[., 1] :> 0, (y[., 1] :> 0) :& (y[., 2] :> 0), y[., 3] :> 0)
    cl  = cr_code(id)
    st  = dwls_sample_stats(Y, J(3, 1, 2), 0, cl)
    st.sdel = dwlsmv_cl_delete(Y, st.map, cl, ("z1", "z2", "z3"), strofreal(uniqrows(id)), "")
    cr_ok("repaired pair: s", st.s, cr("rep", "s"), 1e-8, 1e-8)
    cr_ok("repaired pair: Gamma", st.Gamma, cr("rep", "G"), 1e-8, 1e-8)
    cr_ok("repaired pair: the mean of psi", st.psibar, cr("rep", "bar"), 1e-8, 1e-8)
    cr_ok("repaired pair: Gamma_C", st.GammaC, cr("rep", "GC"), 1e-8, 1e-8)
    cr_ok("repaired pair: deleted estimates", st.sdel, cr("rep", "sdel"), 1e-8, 1e-8)
    cr_ok("repaired pair: Gamma_J", dwlsmv_cl_gammaj(st), cr("rep", "GJ"), 1e-8, 1e-8)
    nJ = rows(st.nclus)
    Z  = st.sdel :- quadcolsum(st.sdel) :/ nJ
    cr_not("repaired pair: Gamma_J without psibar psibar'", (st.N * (nJ - 1) / nJ) :* quadcross(Z, Z), cr("rep", "GJ"), 1e-8, 1e-5)
}

void cr_nus()
{
    real scalar k
    string scalar s

    for (k = 1; k <= 16; k++) {
        s = strofreal(k)
        cr_ok("nu, set " + s, dwlsmv_cl_nu(cr("nu", "n" + s), cr("nu", "d" + s)), cr("nu", "v" + s), 0, 1e-10)
    }
}

// check 6: a posted fit against R and lavaan, columns matched by name
void cr_post(string scalar b, string scalar v)
{
    external string matrix CRK, CRV
    string colvector key, nm
    string matrix stp
    real colvector ix, est, se, nu
    real rowvector eb, dfb
    real matrix eV
    real scalar i, j

    key = CRV[selectindex((CRK[., 1] :== b) :& (CRK[., 2] :== "key"))]
    // the comma of /cov(F1,F2) would split a line of the file
    key = subinstr(key, ";", ",")
    stp = st_matrixcolstripe("e(b)")
    nm  = stp[., 1] :+ ":" :+ stp[., 2]
    for (i = 1; i <= rows(nm); i++) {
        if (stp[i, 1] == "" | stp[i, 1] == "/") {
            nm[i] = "/" + stp[i, 2]
        }
    }
    eb  = st_matrix("e(b)")
    eV  = st_matrix("e(V)")
    dfb = st_matrix("e(df_b)")
    est = se = nu = J(rows(key), 1, .)
    for (i = 1; i <= rows(key); i++) {
        ix = selectindex(nm :== key[i])
        if (length(ix) != 1) {
            printf("          no column %s\n", key[i])
            continue
        }
        j      = ix[1]
        est[i] = eb[j]
        se[i]  = sqrt(eV[j, j])
        nu[i]  = dfb[j]
    }
    cr_ok(b + ": e(b) against lavaan", est, cr(b, "est"), 1e-5, 1e-4)
    cr_ok(b + ": standard errors of the command, " + v, se, cr(b, "se_" + v), 1e-8, 1e-5)
    cr_ok(b + ": e(df_b), " + v, nu, cr(b, "nu_" + v), 0, 1e-4)
    if (v == "C") {
        cr_ok(b + ": standard errors against lavaan", se, cr(b, "se_lav"), 1e-8, 1e-5)
    }
    cr_ok(b + ": e(T3), e(T3_unc)", (st_numscalar("e(T3)") \ st_numscalar("e(T3_unc)")), cr(b, "T3_val"), 1e-6, 1e-5)
    cr_ok(b + ": e(T3_b)", st_numscalar("e(T3_b)"), cr(b, "base")[1], 1e-6, 1e-5)
}

// the steps of a difftest call: F df1 df2 p nu, against R's names in that order
void cr_steps(string scalar b, string rowvector nm, string scalar v)
{
    real matrix S
    real rowvector ix
    string rowvector want
    string colvector cs
    real scalar i, k
    real matrix R

    cs   = st_matrixcolstripe("r(steps)")[., 2]
    want = ("F", "df1", "df2", "p", "nu")
    ix   = J(1, 5, .)
    for (k = 1; k <= 5; k++) {
        ix[k] = selectindex(cs :== want[k])[1]
    }
    S = st_matrix("r(steps)")
    for (i = 1; i <= length(nm); i++) {
        R = cr(b, "F_" + nm[i] + "_" + v)[(1, 2, 3, 4, 5)]
        cr_ok(b + " difftest " + nm[i] + " " + v + ": F, e, f, p, nu", S[i, ix], R, 1e-6, 1e-4)
    }
}

void cr_efa()
{
    real matrix L, eV
    real rowvector eb
    string matrix stp
    real scalar i, k, j, s, sw
    real colvector est, se
    string rowvector F

    // lavaan's two columns can come in another order and with another sign
    L   = cr("efa", "lam")
    eb  = st_matrix("e(b)")
    eV  = st_matrix("e(V)")
    stp = st_matrixcolstripe("e(b)")
    F   = ("F1", "F2")
    sw  = (abs(eb[selectindex((stp[., 1] :== "y1") :& (stp[., 2] :== "F1"))[1]]) < .4)
    est = se = J(12, 1, .)
    for (i = 1; i <= 12; i++) {
        k      = (sw ? 3 - L[i, 2] : L[i, 2])
        j      = selectindex((stp[., 1] :== "y" + strofreal(L[i, 1])) :& (stp[., 2] :== F[k]))[1]
        est[i] = eb[j]
        se[i]  = sqrt(eV[j, j])
    }
    for (k = 1; k <= 2; k++) {
        s = sign(quadsum(est[|6 * k - 5 \ 6 * k|] :* L[|6 * k - 5, 3 \ 6 * k, 3|]))
        est[|6 * k - 5 \ 6 * k|] = s * est[|6 * k - 5 \ 6 * k|]
    }
    cr_ok("efa: rotated loadings against lavaan", est, L[., 3], 1e-5, 1e-4)
    cr_ok("efa: their standard errors against lavaan", se, L[., 4], 1e-8, 1e-5)
}

end

use `one', clear
mata: cr_one()
mata: cr_rep()
use `two', clear
mata: cr_two()
mata: cr_nus()

* ---- 6. the commands ----------------------------------------------------------------
use `one', clear
local full "(F1 -> y1 y2 y3) (F2 -> y4 y5 y6)"
local d1   "(F1 -> y1 y2 y3) (F2 -> y4 y5 y6 y3)"
local d2   "(F1 -> y1 y2 y3 y4) (F2 -> y4 y5 y6 y3)"
foreach c in id idb {
    foreach v in J C {
        local o = cond("`v'" == "J", "jackknife", "nojackknife")
        foreach m in full d1 d2 {
            quietly dwlsmv ``m'', metric(unitvariance) vce(cluster `c', `o')
            if "`m'" == "full" mata: cr_post("one_`c'", "`v'")
            quietly estimates store m_`m'
        }
        quietly difftest m_full m_d1
        mata: cr_steps("one_`c'", "d1", "`v'")
        quietly difftest m_full m_d2
        mata: cr_steps("one_`c'", "d2", "`v'")
    }
}
quietly dwlsmv (F1 F2 -> y1-y6), efa(F1 F2) epsilon(1e-4) vce(cluster idb)
mata: cr_efa()

use `two', clear
foreach v in J C {
    local o = cond("`v'" == "J", "jackknife", "nojackknife")
    foreach l in configural thresholds metric scalar {
        quietly dwlsmv (F -> y1-y5), metric(unitvariance) group(g) invariance(`l') vce(cluster id, `o')
        mata: cr_ok("two `l': e(T3), e(T3_unc)", (st_numscalar("e(T3)") \ st_numscalar("e(T3_unc)")), cr("two", "T3val_`l'"), 1e-6, 1e-5)
        quietly estimates store g_`l'
    }
    quietly difftest g_configural g_thresholds g_metric g_scalar
    mata: cr_steps("two", ("scalar", "metric", "thresholds"), "`v'")
}

if $CR_NF {
    display as error "test_cluster_ref: $CR_NF failure(s)"
    exit 9
}
display as result "test_cluster_ref: Gamma_C, the deleted estimates, standard errors, df, T3 and the difference test agree with the R references, and with lavaan where it has them"
exit 0
