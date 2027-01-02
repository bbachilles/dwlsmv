*! Executed under StataMP 18 on 2026-12-23 and it passes.
*!
*! The endpoint check for all pairs at once (dwlsmv_rf_endall(),
*! dwlsmv_rf_checkall(); src/mata/dwls_polychoric.mata) against the one-pair
*! route (dwlsmv_rf_end(), dwlsmv_rf_check()), which stays the reference. Every
*! comparison is EXACT, no tolerance: the stack is a speed change only
*! (E-089).
*!
*!   1. Ends. 60 simulated sets (2 to 6 categories, skewed cuts, N 40 to 2,000,
*!      loadings .3 to .99999), all tables in ONE stack, so shapes are mixed.
*!      Per problem: the end's five values (x, usable, S/N, c, tau_S), the
*!      evaluation count and the cap flag. Comparing the end itself matters: a
*!      reordered cell-probability subtraction moves it by an ulp on about 1%
*!      of the problems and leaves rho-hat, status and count alone. Floors:
*!      some ends at +-B and some at the frontier.
*!   2. Verdicts 1, 5 and 6 from rf_checkall(), with the production evaluator:
*!      from rho = 0 on every table; one whose score keeps its sign gives 5.
*!   3. Verdict 7 and the capped ends: the cap set to 10 on both routes.
*!   4. A start that never moves: restarted from the end itself.
*!   5. dwlsmv_rf_verdict() by hand: each status on each side, and equality.
*!   6. dwlsmv_rf_ulpv() against dwlsmv_rf_ulp(), at and beside powers of two;
*!      dwlsmv_rf_usablev() calls a missing cell probability unusable.
*!   7. The zero-probe path: uniform 2x2 and 3x3 tables have S(0) == 0 exactly
*!      (asserted), dwlsmv_rf_root() returns status 0 at three evaluations, and
*!      rf_checkall() completes it as dwlsmv_rootfind() does. In a stack with
*!      an ordinary pair, and alone.
*!   8. Stage 1 as a whole: s equals dwls_polychoric()'s rho-hat pair by pair
*!      and st.psibar and Gamma equal those built from one-pair fits, on data
*!      that mix zero-score, one-empty-cell and ordinary pairs (at least one,
*!      two and one of them); and on one pair alone. The status-2
*!      path, where no pair owes the check, returns 3498, and 0 under
*!      keep_bound with st.bound set.
*!   9. What Stage 1 does with the verdicts, with dwlsmv_rf_checkall() replaced
*!      by a stub: all 1 enters (control), one 5 or one 7 is refused, and a 6
*!      whose check used 3 evaluations enters (the count is added to the root
*!      search's, not put in its place). The first pair is at status 2 under
*!      keep_bound and owes no check, so a result written to the wrong pair
*!      shows. The stub also checks the brackets it is handed: S > 0 at the
*!      lower end, S < 0 at the upper, lower below upper.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16
clear all
set more off
set linesize 255

foreach f in src/mata/dwlsmv_types.mata             ///
             src/mata/dwlsmv_statmap_build.mata     ///
             src/mata/dwlsmv_pos_tau.mata           ///
             src/mata/dwlsmv_pos_rho.mata           ///
             src/mata/dwlsmv_catcounts.mata         ///
             src/mata/dwlsmv_catdegen.mata          ///
             src/mata/dwlsmv_cumprop.mata           ///
             src/mata/dwlsmv_thresholds.mata        ///
             src/mata/dwlsmv_psi_tau_table.mata     ///
             src/mata/dwlsmv_cellprob.mata          ///
             src/mata/dwlsmv_dcellprob_rho.mata     ///
             src/mata/dwlsmv_wmat.mata              ///
             src/mata/dwlsmv_crosstab.mata          ///
             src/mata/dwlsmv_pairinfo.mata          ///
             src/mata/dwls_polychoric.mata          ///
             src/mata/dwlsmv_koff.mata              ///
             src/mata/dwlsmv_psi_tau_stack.mata     ///
             src/mata/dwlsmv_psi_rho_table.mata     ///
             src/mata/dwlsmv_psi_matrix.mata        ///
             src/mata/dwlsmv_psibar.mata            ///
             src/mata/dwls_gamma.mata               ///
             src/mata/dwlsmv_emptycell1.mata        ///
             src/mata/dwlsmv_emptycell_repair.mata  ///
             src/mata/dwlsmv_emptycell_pairs.mata   ///
             src/mata/dwlsmv_cl_gamma.mata          ///
             src/mata/dwls_sample_stats.mata {
    capture noisily do "`f'"
    if _rc {
        display as error "test_rf_endall: `f' failed to load"
        exit 9
    }
}

mata:

// 1 if same shape and every element identical (missing equals missing).
real scalar dwlsmv_t_ea_same(real matrix a, real matrix b)
{
    if (rows(a) != rows(b) | cols(a) != cols(b)) {
        return(0)
    }
    return(!any(a :!= b))
}

// The one-pair route, problem by problem, in rf_endall()'s layout.
real matrix dwlsmv_t_ea_one(pointer(real matrix) colvector T,
                            pointer(real colvector) colvector ta,
                            pointer(real colvector) colvector tb,
                            real colvector d, real matrix E, real scalar capc)
{
    real matrix Z
    real rowvector e
    real scalar j, k, c

    Z = J(rows(d), 7, .)
    for (j = 1; j <= rows(d); j++) {
        e = J(1, 5, .)
        k = .
        c = dwlsmv_rf_end(&dwlsmv_rf_eval(), *T[j], *ta[j], *tb[j], d[j], 0.999,
                          E[j, .], capc, e, k)
        Z[j, .] = (e, k, c)
    }
    return(Z)
}

// One simulated set, 6 items, categories recoded to 0..K-1 with none empty.
real matrix dwlsmv_t_ea_sim(real scalar i)
{
    real matrix Y
    real colvector f, y, cut, u
    real scalar N, lam, j, c

    N   = (40, 100, 300, 1000, 2000)[mod(i, 5) + 1]
    lam = (.3, .7, .9, .97, .995, .9995, .99999)[mod(i, 7) + 1]
    f   = rnormal(N, 1, 0, 1)
    Y   = J(N, 0, .)
    for (j = 1; j <= 6; j++) {
        cut = sort(rnormal(1 + floor(5 * runiform(1, 1)), 1, (mod(i, 3) - 1) * .8, .9), 1)
        y   = (mod(i, 2) & j > 3 ? -1 : 1) * lam * f + sqrt(1 - lam^2) * rnormal(N, 1, 0, 1)
        y   = rowsum(y :> J(N, 1, cut'))
        u   = uniqrows(y)
        if (rows(u) < 2) {
            continue
        }
        Y = Y, J(N, 1, 0)
        for (c = 2; c <= rows(u); c++) {
            Y[., cols(Y)] = Y[., cols(Y)] + (y :>= u[c])
        }
    }
    return(Y)
}

string colvector dwlsmv_t_ea_ends()
{
    struct dwlsmv_statmap scalar map
    pointer(real matrix) colvector T
    pointer(real colvector) colvector ta, tb, th
    string colvector F
    real matrix Y, E, Z, A, V
    real colvector d, one, x, y, cnt, ix
    real scalar i, j, k, m, st, n1, n5, n6

    F = J(0, 1, "")
    T = ta = tb = J(0, 1, NULL)
    for (i = 1; i <= 60; i++) {
        Y = dwlsmv_t_ea_sim(i)
        if (cols(Y) < 2) {
            continue
        }
        map = dwlsmv_statmap_build(colmax(Y)' :+ 1)
        th  = J(cols(Y), 1, NULL)
        for (j = 1; j <= cols(Y); j++) {
            th[j] = &(dwlsmv_thresholds(Y[., j], map.K[j]))
        }
        T  = T \ dwlsmv_pairtabs(Y, map)
        ta = ta \ th[map.var_i[|map.T + 1 \ map.D|]]
        tb = tb \ th[map.var_j[|map.T + 1 \ map.D|]]
    }
    m = rows(T)
    E = J(m, 5, .)
    for (j = 1; j <= m; j++) {
        E[j, .] = dwlsmv_rf_eval(0, *T[j], *ta[j], *tb[j])
    }
    if (m < 500 | any(!E[., 2])) {
        F = F \ "1: too few tables, or rho = 0 unusable: the check is void"
    }
    d = J(m, 1, -1) \ J(m, 1, 1)

    // ---- 1: the ends ------------------------------------------------------
    Z = dwlsmv_t_ea_one(T \ T, ta \ ta, tb \ tb, d, E \ E, 54)
    A = dwlsmv_rf_endall(T \ T, ta \ ta, tb \ tb, d, 0.999, E \ E, 54)
    one = (abs(Z[., 1]) :== 0.999)
    printf("{txt}  1: %g tables, %g ends, %g at +-B; ends that differ: %g\n",
           m, 2 * m, sum(one), sum(rowsum(A :!= Z) :> 0))
    if (sum(one) == 0 | sum(!one) == 0) {
        F = F \ "1: the ends are all at +-B or all at the frontier: the check is void"
    }
    if (!dwlsmv_t_ea_same(A[|1, 1 \ ., 5|], Z[|1, 1 \ ., 5|])) {
        F = F \ "1: an end's evaluation differs from the one-pair route"
    }
    if (!dwlsmv_t_ea_same(A[., 6], Z[., 6])) {
        F = F \ "1: an evaluation count differs from the one-pair route"
    }
    if (any(A[., 7])) {
        F = F \ "1: a problem was capped at 54"
    }

    // ---- 2: verdicts 1 and 5, production evaluator --------------------------
    V  = dwlsmv_rf_checkall(T, ta, tb, 0.999, E, E, 54)
    n1 = n5 = n6 = 0
    for (j = 1; j <= m; j++) {
        k  = 0
        st = dwlsmv_rf_check(&dwlsmv_rf_eval(), *T[j], *ta[j], *tb[j], 0.999,
                             E[j, .], E[j, .], 54, k)
        n1 = n1 + (st == 1)
        n5 = n5 + (st == 5)
        n6 = n6 + (st == 6)
        if (V[j, 1] != st | V[j, 2] != k) {
            F = F \ ("2: table " + strofreal(j) + ": status or count differs")
        }
    }
    printf("{txt}  2: verdict 1 on %g tables, 5 on %g, 6 on %g\n", n1, n5, n6)
    if (n1 == 0 | n5 == 0 | n6 == 0) {
        F = F \ "2: verdict 1, 5 or 6 never occurs: the check is void"
    }

    // ---- 3: the cap ---------------------------------------------------------
    Z = dwlsmv_t_ea_one(T \ T, ta \ ta, tb \ tb, d, E \ E, 10)
    A = dwlsmv_rf_endall(T \ T, ta \ ta, tb \ tb, d, 0.999, E \ E, 10)
    V = dwlsmv_rf_checkall(T, ta, tb, 0.999, E, E, 10)
    printf("{txt}  3: %g problems capped at 10\n", sum(Z[., 7]))
    if (sum(Z[., 7]) == 0 | sum(!Z[., 7]) == 0) {
        F = F \ "3: every problem or none is capped: the check is void"
    }
    if (!dwlsmv_t_ea_same(A, Z)) {
        F = F \ "3: a capped problem differs from the one-pair route"
    }
    one = Z[|1, 7 \ m, 7|] :| Z[|m + 1, 7 \ 2 * m, 7|]
    if (any((V[., 1] :== 7) :!= one)) {
        F = F \ "3: status 7 is not given exactly where a side was capped"
    }

    // the cap at a problem's own count, which no cap of 10 or 54 meets: a problem that stops there by its
    // width is not capped (D15b). At most three problems per count
    A   = dwlsmv_rf_endall(T \ T, ta \ ta, tb \ tb, d, 0.999, E \ E, 54)
    cnt = uniqrows(A[., 6])
    n1  = 0
    for (j = 1; j <= rows(cnt); j++) {
        k  = cnt[j]
        ix = selectindex(A[., 6] :== k)
        ix = ix[|1 \ min((3, rows(ix)))|]
        x  = mod(ix :- 1, m) :+ 1
        Z  = dwlsmv_t_ea_one(T[x], ta[x], tb[x], d[ix], E[x, .], k)
        V  = dwlsmv_rf_endall(T[x], ta[x], tb[x], d[ix], 0.999, E[x, .], k)
        n1 = n1 + rows(ix)
        if (!dwlsmv_t_ea_same(V, Z) | any(V[., 7]) | !dwlsmv_t_ea_same(V, A[ix, .])) {
            F = F \ ("3: a cap equal to the count, " + strofreal(k) + ", changes the problem")
        }
    }
    printf("{txt}  3: %g problems at a cap equal to their own count (%g counts)\n", n1, rows(cnt))

    // ---- 4: a start that never moves ----------------------------------------
    // From its own end the bisection finds no usable midpoint further out, so
    // the starting evaluation itself must come back. It is marked (c = -1) to
    // tell it from a fresh evaluation.
    E = dwlsmv_rf_endall(T \ T, ta \ ta, tb \ tb, d, 0.999, E \ E, 54)[|1, 1 \ ., 5|]
    E[., 4] = J(2 * m, 1, -1)
    Z = dwlsmv_t_ea_one(T \ T, ta \ ta, tb \ tb, d, E, 54)
    A = dwlsmv_rf_endall(T \ T, ta \ ta, tb \ tb, d, 0.999, E, 54)
    printf("{txt}  4: %g problems never moved\n", sum(Z[., 4] :== -1))
    if (sum(Z[., 4] :== -1) == 0) {
        F = F \ "4: every problem moved: the check is void"
    }
    if (!dwlsmv_t_ea_same(A, Z)) {
        F = F \ "4: a restarted problem differs from the one-pair route"
    }

    // ---- 6: the elementwise ulp ---------------------------------------------
    x = 2 :^ (-60::3)
    x = x \ -x \ x * (1 - 2^-53) \ x * (1 + 2^-52) \ 0 \ 0.999 \ -0.999 \ 2^-1030
    y = dwlsmv_rf_ulpv(x)
    for (j = 1; j <= rows(x); j++) {
        if (y[j] != dwlsmv_rf_ulp(x[j])) {
            F = F \ "6: rf_ulpv differs from rf_ulp at " + strofreal(x[j], "%21x")
        }
    }
    // One 2x2 problem, all cells observed: corners (3 x 3, by column) 5 finite,
    // 6 and 8 the margins, 9 one. A missing threshold makes every cell missing.
    y = 0 \ 0 \ 0 \ 0 \ 0 \ .5 \ 0 \ .5 \ 1
    x = 5 \ 6 \ 8 \ 9
    for (j = 0; j <= 1; j++) {
        st = dwlsmv_rf_usablev(.3, y, 5, (j ? . : 0), 0, 1, x, x :- 1, x :- 3, x :- 4, 0, 4)
        if (st != !j) {
            F = F \ "6: rf_usablev misjudges a " + (j ? "missing" : "positive") + " cell probability"
        }
    }
    return(F)
}

// ---- 5: the verdict by hand. lo and hi are (x, usable, S, c, tau_S), tau 2.
string colvector dwlsmv_t_ea_verdict()
{
    real matrix C
    real scalar i
    string colvector F

    F = J(0, 1, "")
    //   S lo, S hi, capped, status
    C = ( 3, -3, 0, 1 \
          2, -3, 0, 6 \
         -2, -3, 0, 6 \
          3, -2, 0, 6 \
          3,  2, 0, 6 \
          0, -3, 0, 6 \
          3,  0, 0, 6 \
         -3, -3, 0, 5 \
          3,  3, 0, 5 \
         -3,  3, 0, 5 \
          3, -3, 1, 7 \
          0,  0, 1, 7 \
          3,  3, 1, 7)
    for (i = 1; i <= rows(C); i++) {
        if (dwlsmv_rf_verdict((-.9, 1, C[i, 1], 1, 2), (.9, 1, C[i, 2], 1, 2), C[i, 3]) != C[i, 4]) {
            F = F \ ("5: verdict row " + strofreal(i) + " is not " + strofreal(C[i, 4]))
        }
    }
    return(F)
}

// ---- 7: the zero-probe path -------------------------------------------------
string colvector dwlsmv_t_ea_zero()
{
    pointer(real matrix) colvector T
    pointer(real colvector) colvector t
    string colvector F
    real matrix L, R, r, ref, V
    real rowvector l, h
    real scalar i

    F = J(0, 1, "")
    T = &(J(2, 2, 25)) \ &(20, 7, 3 \ 6, 15, 9 \ 2, 8, 30) \ &(J(3, 3, 20))
    t = &(0 * J(1, 1, 1)) \ &(-.5 \ .4) \ &(invnormal((1 \ 2) / 3))
    L = R = J(3, 5, .)
    r = ref = J(3, 3, .)
    for (i = 1; i <= 3; i++) {
        l = h = J(1, 5, .)
        r[i, .]   = dwlsmv_rf_root(&dwlsmv_rf_eval(), *T[i], *t[i], *t[i], (., .), 0.999, 40, l, h)
        ref[i, .] = dwlsmv_rootfind(&dwlsmv_rf_eval(), *T[i], *t[i], *t[i], (., .), 0.999, 40, 54)
        L[i, .] = l
        R[i, .] = h
    }
    for (i = 1; i <= 3; i = i + 2) {
        if (dwlsmv_rf_eval(0, *T[i], *t[i], *t[i])[3] != 0 | r[i, 2] != 0 | r[i, 3] != 3) {
            F = F \ "7: a uniform table does not take the zero-probe path: the check is void"
        }
        if (!(L[i, 1] < 0 & L[i, 3] > 0 & R[i, 1] > 0 & R[i, 3] < 0)) {
            F = F \ "7: the zero probes did not come back as the bracket"
        }
    }
    if (r[2, 2] != 0 | r[2, 3] <= 3) {
        F = F \ "7: the ordinary pair did not owe the check: the check is void"
    }
    V = dwlsmv_rf_checkall(T, t, t, 0.999, L, R, 54)
    if (!dwlsmv_t_ea_same((r[., 1], V[., 1], r[., 3] + V[., 2]), ref)) {
        F = F \ "7: root plus stacked check differs from dwlsmv_rootfind()"
    }
    for (i = 1; i <= 3; i++) {
        V = dwlsmv_rf_checkall(T[i], t[i], t[i], 0.999, L[i, .], R[i, .], 54)
        if (V[1] != ref[i, 2] | r[i, 3] + V[2] != ref[i, 3]) {
            F = F \ "7: a stack of one pair differs from dwlsmv_rootfind()"
        }
    }
    return(F)
}

// ---- 8: Stage 1 against fits made pair by pair ------------------------------
// nz, ne: at least this many pairs with an exact zero score at 0, and with the
// one-empty-cell repair; at least one pair must be neither.
string colvector dwlsmv_t_ea_stage1(real matrix Y, real scalar nz, real scalar ne,
                                    string scalar tag)
{
    struct dwlsmv_stage1 scalar st
    struct dwlsmv_pairfit colvector P
    struct dwlsmv_pairfit scalar f
    string colvector F
    real matrix n, psi
    real colvector K, a, b, rep, rho
    real rowvector r
    real scalar k, vi, vj, z

    F   = J(0, 1, "")
    K   = colmax(Y)' :+ 1
    st  = dwls_sample_stats(Y, K)
    P   = dwlsmv_pairfit(st.map.P, 1)
    rho = J(st.map.P, 1, .)
    rep = dwlsmv_emptycell_pairs(Y, st.map)
    z   = 0
    for (k = 1; k <= st.map.P; k++) {
        vi = st.map.var_i[st.map.T + k]
        vj = st.map.var_j[st.map.T + k]
        a  = dwlsmv_thresholds(Y[., vi], K[vi])
        b  = dwlsmv_thresholds(Y[., vj], K[vj])
        n  = dwlsmv_crosstab(Y[., vi], Y[., vj], K[vi], K[vj])
        z  = z + (dwlsmv_rf_eval(0, n, a, b)[3] == 0)
        f  = dwls_polychoric(Y[., vi], Y[., vj], a, b)
        if (rep[k]) {
            r = dwlsmv_rootfind(&dwlsmv_rf_eval(), dwlsmv_emptycell_repair(n), a, b,
                                (., .), 0.999, 40, 54)
            f.rho        = r[1]
            f.status     = r[2]
            f.converged  = (r[2] == 1)
            f.iterations = r[3]
            dwlsmv_pairinfo(f, a, b, f.rho, n :/ rows(Y))
        }
        if (f.status != 1) {
            F = F \ (tag + ": a one-pair fit is not at status 1: the check is void")
        }
        f.i    = vi
        f.j    = vj
        P[k]   = f
        rho[k] = f.rho
    }
    printf("{txt}  %s: %g pairs, %g with S(0) == 0, %g repaired\n", tag, st.map.P, z, sum(rep))
    if (z < nz | sum(rep) < ne | z + sum(rep) >= st.map.P) {
        F = F \ (tag + ": not the intended mix of pairs: the check is void")
    }
    psi = dwlsmv_psi_tau_stack(Y, st.map)
    if (!dwlsmv_t_ea_same(st.s[|st.map.T + 1 \ st.map.D|], rho)) {
        F = F \ (tag + ": s differs from the one-pair fits")
    }
    if (!dwlsmv_t_ea_same(st.Gamma, dwls_gamma(Y, st.map, P, psi))) {
        F = F \ (tag + ": Gamma differs from the one-pair fits")
    }
    if (!dwlsmv_t_ea_same(st.psibar, dwlsmv_psibar(Y, st.map, P, psi, dwlsmv_pairtabs(Y, st.map)))) {
        F = F \ (tag + ": psibar differs from the one-pair fits")
    }
    return(F)
}

// Rows of a table's cells: 0-based (i, j) repeated n[i+1, j+1] times.
real matrix dwlsmv_t_ea_rows(real matrix n)
{
    real matrix Y
    real scalar r, s

    Y = J(0, 2, .)
    for (r = 1; r <= rows(n); r++) {
        for (s = 1; s <= cols(n); s++) {
            if (n[r, s] > 0) {
                Y = Y \ J(n[r, s], 1, (r - 1, s - 1))
            }
        }
    }
    return(Y)
}

// Two identical 3-category items: status 2, so no pair owes the check.
real scalar dwlsmv_t_ea_bound(real scalar kb)
{
    struct dwlsmv_stage1 scalar st
    real colvector y

    y  = J(40, 1, 0) \ J(30, 1, 1) \ J(30, 1, 2)
    st = dwls_sample_stats((y, y), (3 \ 3), kb)
    return(st.bound == 1 & st.s[5] == 0.999)
}

// Check 9: items 1 and 2 are identical (status 2, kept), item 3 is not.
real scalar dwlsmv_t_ea_stub()
{
    struct dwlsmv_stage1 scalar st
    real matrix Y

    Y  = dwlsmv_t_ea_rows((20, 7, 3 \ 6, 15, 9 \ 2, 8, 30))
    st = dwls_sample_stats((Y[., 1], Y), (3 \ 3 \ 3), 1)
    return(st.bound[1] == 1 & st.bound[2] == 0 & st.bound[3] == 0)
}

real scalar dwlsmv_t_ea_main()
{
    string colvector FAIL
    real scalar i

    rseed(20261223)
    FAIL = dwlsmv_t_ea_ends() \ dwlsmv_t_ea_verdict() \ dwlsmv_t_ea_zero()
    for (i = 1; i <= rows(FAIL); i++) {
        printf("{err}%s\n", FAIL[i])
    }
    return(rows(FAIL))
}

// Check 8, called under capture: a refusal by Stage 1 is a failed check here,
// not the end of the test.
real scalar dwlsmv_t_ea_main8()
{
    string colvector FAIL
    real matrix Y
    real scalar i

    FAIL = J(0, 1, "")
    // Six items, N = 200. Items 1, 2: a table with cell (2,1) empty. Items
    // 1, 3: cell (1,2) empty. Items 4 and 5 are crossed in equal numbers, so
    // their score at 0 is exactly 0; item 6 has five categories.
    Y = dwlsmv_t_ea_rows((60, 40 \ 0, 100))
    Y = Y, J(200, 4, 0)
    Y[., 3] = Y[., 1] :* (mod(1::200, 3) :> 0)
    Y[., 4] = mod(1::200, 2)
    Y[., 5] = mod(floor(((1::200) :- 1) / 2), 2)
    Y[., 6] = mod(floor(((1::200) :- 1) / 7) + 2 * Y[., 1], 5)
    FAIL = FAIL \ dwlsmv_t_ea_stage1(Y, 1, 2, "8 mix")
    FAIL = FAIL \ dwlsmv_t_ea_stage1(dwlsmv_t_ea_rows((20, 7, 3 \ 6, 15, 9 \ 2, 8, 30)), 0, 0, "8 one pair")

    for (i = 1; i <= rows(FAIL); i++) {
        printf("{err}%s\n", FAIL[i])
    }
    return(rows(FAIL))
}

end

mata: st_local("nfail", strofreal(dwlsmv_t_ea_main()))

local bad8 ""
capture noisily mata: st_local("bad8", strofreal(dwlsmv_t_ea_main8()))
if _rc | "`bad8'" != "0" {
    display as error "8: Stage 1 differs from the one-pair fits, or refused them (rc " _rc ")"
    local nfail = `nfail' + 1
}

* 8, the status-2 path: refused at rc 3498, included under keep_bound.
capture mata: st_local("ok", strofreal(dwlsmv_t_ea_bound(0)))
if _rc != 3498 {
    display as error "8: an identical pair gave rc " _rc ", not 3498"
    local nfail = `nfail' + 1
}
local ok ""
capture noisily mata: st_local("ok", strofreal(dwlsmv_t_ea_bound(1)))
if _rc | "`ok'" != "1" {
    display as error "8: an identical pair under keep_bound is not kept at the bound"
    local nfail = `nfail' + 1
}

* 9, the verdicts' use. The stub replaces a loaded routine, so drop it first.
mata: mata drop dwlsmv_rf_checkall()
mata:
EA_V = J(0, 0, .)
EA_ok = .
real matrix dwlsmv_rf_checkall(pointer(real matrix) colvector tab,
                               pointer(real colvector) colvector ta,
                               pointer(real colvector) colvector tb,
                               real scalar B, real matrix L, real matrix R,
                               real scalar capc)
{
    external real matrix EA_V
    external real scalar EA_ok

    EA_ok = (rows(tab) == 2 & rows(ta) == 2 & rows(tb) == 2 & B == 0.999 & capc == 54 &
             all(L[., 1] :< R[., 1]) & all(L[., 3] :> 0) & all(R[., 3] :< 0))
    return(EA_V)
}
end
* status of the two owed pairs, evaluations, expected rc
local s1 "1, 50 \ 1, 50"
local r1 0
local s2 "1, 50 \ 5, 50"
local r2 3498
local s3 "7, 50 \ 1, 50"
local r3 3498
local s4 "6, 3 \ 1, 50"
local r4 0
forvalues i = 1/4 {
    mata: EA_V = (`s`i'')
    mata: EA_ok = .
    local ok ""
    capture noisily mata: st_local("ok", strofreal(dwlsmv_t_ea_stub()))
    local rc = _rc
    mata: st_local("okb", strofreal(EA_ok))
    if `rc' != `r`i'' | "`okb'" != "1" | (`r`i'' == 0 & "`ok'" != "1") {
        display as error "9: verdicts (`s`i''): rc `rc', not `r`i'', or the wrong pairs or brackets"
        local nfail = `nfail' + 1
    }
}

* 10 (D15b review): with a pair that owes no check first, the tables handed on are the owing pairs', not the first ones
mata: mata drop dwlsmv_rf_checkall()
mata:
EA_tab = .
real matrix dwlsmv_rf_checkall(pointer(real matrix) colvector tab,
                               pointer(real colvector) colvector ta,
                               pointer(real colvector) colvector tb,
                               real scalar B, real matrix L, real matrix R,
                               real scalar capc)
{
    external real scalar EA_tab
    real scalar j

    EA_tab = (rows(tab) == 2)
    for (j = 1; j <= rows(tab); j++) {
        if (!dwlsmv_t_ea_same(*tab[j], (20, 7, 3 \ 6, 15, 9 \ 2, 8, 30))) {
            EA_tab = 0
        }
    }
    return((1, 50 \ 1, 50))
}
end
capture noisily mata: (void) dwlsmv_t_ea_stub()
local rc = _rc
mata: st_local("okt", strofreal(EA_tab))
if `rc' | "`okt'" != "1" {
    display as error "10: the check is handed another pair's table (rc `rc')"
    local nfail = `nfail' + 1
}

* 11 (D15b review): real tables need more than 15 evaluations; the cap of 40 leaves them converged. The table is one of
* dwlsmv_t_ea_sim()'s pairs (chosen after measuring: 17 evaluations; the largest count seen in 700 data sets was 39)
mata:
void dwlsmv_t_ea_cap()
{
    struct dwlsmv_pairfit scalar f
    real matrix n
    real colvector a, b

    n = (598, 214, 130, 0, 0 \ 0, 11, 209, 1, 0 \ 0, 0, 203, 546, 88)
    a = invnormal(runningsum(rowsum(n))[1::2] :/ sum(n))
    b = invnormal(runningsum(colsum(n)')[1::4] :/ sum(n))
    f = dwlsmv_polychoric_tab(n, a, b)
    st_local("capok", strofreal(f.status == 1 & f.iterations > 15 & abs(f.rho - .98882067) < 1e-6))
    st_local("capit", strofreal(f.iterations))
}
end
local capok 0
capture noisily mata: dwlsmv_t_ea_cap()
display as text "11: a table that needs more than 15 evaluations took `capit'"
if "`capok'" != "1" {
    display as error "11: it did not converge to its root (evaluations `capit')"
    local nfail = `nfail' + 1
}

* 12 (D15b review): the zero-probe ambiguity, status 6 at exactly three evaluations, does not enter Stage 1. The root
* routine is a stub; as control the same call with status 1 completes
mata: mata drop dwlsmv_rf_root()
mata:
EA_r = .
real rowvector dwlsmv_rf_root(pointer(real rowvector function) scalar fe, real matrix n, real colvector a,
                              real colvector b, real rowvector bracket, real scalar B, real scalar cap,
                              real rowvector L, real rowvector R)
{
    external real rowvector EA_r

    return(EA_r)
}
real scalar dwlsmv_t_ea_zp()
{
    struct dwlsmv_stage1 scalar st

    st = dwls_sample_stats(dwlsmv_t_ea_rows((20, 7, 3 \ 6, 15, 9 \ 2, 8, 30)), (3 \ 3))
    return(st.s[5])
}
end
local z1 "0, 6, 3"
local w1 3498
local z2 "0, 1, 8"
local w2 0
forvalues i = 1/2 {
    mata: EA_r = (`z`i'')
    capture noisily mata: (void) dwlsmv_t_ea_zp()
    if _rc != `w`i'' {
        display as error "12: a pair with root result (`z`i'') gives rc " _rc ", not `w`i''"
        local nfail = `nfail' + 1
    }
}

if `nfail' {
    display as error "test_rf_endall: `nfail' check(s) failed"
    exit 9
}
display as text "test_rf_endall: pass"
