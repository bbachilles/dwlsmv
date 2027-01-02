*! itemscreen's calculation below the command: smoothing, network, choice, scores, levels (spec Module 12,
*! Item screening, Checks; derivation @sec-screen).
*!
*! Reference: fixtures/expected/itemscreen_ref.csv (gen_itemscreen.R): Matrix::nearPD for the smoothing, the
*! derivation's own routine with its certificate for the network. Each layer starts from the REFERENCE's result
*! of the layer before it, so a pass at one is not evidence for another.
*!   1  smoothing: number of steps equal, values within 1e-10 (spec; chosen after measuring in R)
*!   2  choice: level and gamma equal, compared before any link; the penalty
*!   3  links: within the sum of the two certificates' bounds, 2d/(1-d); no tolerance is chosen
*!   4  scores: within SC6(d)'s bound for that error in the links
*!   5  EBIC recomputed from the returned network by another formula
*!   6  the certificate: against its definition coded by loops; it grows and still covers the error on a
*!      perturbed network and on one with a link wrongly set to 0; missing without a positive definite K
*!   7  the solver from a start far away gives the same network, within the bounds
*!   8  reversed items: links change sign only, scores not at all, within the bounds
*!   9  the first penalty is the largest correlation exactly, and gives K = I exactly; all correlations 0
*!  10  a level without a certificate stops, rc 3498 (cap on the sweeps), with 400 sweeps as control
*!  12  strong scales, on which sweeps alone need about 400 to 1,000 (R): solved within 10 sweeps (chosen after
*!      measuring: 2 in R), certified by the definition coded by loops; the Newton steps alone reach the solution
*!      from a start with the right pairs, and take out wrong links that are added to it (starts chosen after
*!      measuring: from farther away a step is refused, as it should be, and a sweep has to follow)
*!  11  the score by hand; levels at exactly .20, .25, .30 and just below; the order of the listed pairs; a pair
*!      at the bound is first and never listed twice
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16
clear all
set more off

foreach f in nearcorr glasso_delta glasso netpath overlap scr_level {
    capture noisily do "src/mata/dwlsmv_`f'.mata"
    if _rc {
        display as error "test_itemscreen_net: dwlsmv_`f' failed to load"
        exit 9
    }
}

quietly import delimited using "fixtures/expected/itemscreen_ref.csv", clear stringcols(_all) delimiters(",") varnames(1)
global TIN_NF 0

mata:
void tin_ck(real scalar ok, string scalar what)
{
    if (ok != 1) {
        errprintf("FAIL: %s\n", what)
        st_global("TIN_NF", strofreal(strtoreal(st_global("TIN_NF")) + 1))
    }
    else {
        printf("ok: %s\n", what)
    }
}

real scalar tin_get(string matrix D, string scalar cs, string scalar what)
{
    real colvector at
    at = selectindex((D[., 1] :== cs) :& (D[., 2] :== what))
    if (length(at) != 1) {
        _error("reference value not found")
    }
    return(strtoreal(D[at[1], 5]))
}

real matrix tin_mat(string matrix D, string scalar cs, string scalar what, real scalar p, real scalar dg)
{
    real matrix M
    real colvector at
    real scalar q, i, j
    at = selectindex((D[., 1] :== cs) :& (D[., 2] :== what))
    if (length(at) != p * (p - 1) / 2) {
        _error("reference matrix not found or incomplete")
    }
    M = J(p, p, .)
    for (q = 1; q <= length(at); q++) {
        i = strtoreal(D[at[q], 3])
        j = strtoreal(D[at[q], 4])
        M[i, j] = M[j, i] = strtoreal(D[at[q], 5])
    }
    for (i = 1; i <= p; i++) M[i, i] = dg
    if (missing(M)) {
        _error("reference matrix has missing values")
    }
    return(M)
}

// SC3: the bound on every link; SC6(d): the bound on every score when the links are within e
real scalar tin_eps(real scalar d)
{
    return(2 * d / (1 - d))
}
real matrix tin_werr(real matrix A, real matrix O, real scalar e)
{
    real matrix s, n
    real scalar p, i, j
    p = rows(A)
    s = rowsum(abs(A))
    n = J(p, p, 0)
    for (i = 1; i <= p; i++) {
        for (j = 1; j <= p; j++) {
            n[i, j] = ((s[i] + s[j] - 2 * abs(A[i, j]) + 1) * e + (p - 2) * e^2 + (p - 2) * e * O[i, j]) /
                      (min((s[i], s[j])) + 1 - abs(A[i, j]) - (p - 2) * e)
        }
    }
    return(n)
}
real scalar tin_dist(real matrix A, real matrix B)
{
    if (missing(A) | missing(B)) return(.)
    return(max(abs(A - B)))
}

// SC3's delta from its definition, one element at a time, eta^2 as tr(EKEK)
real scalar tin_delta(real matrix K, real matrix R, real scalar lam)
{
    real matrix W, E
    real scalar i, j, x, eta
    W = invsym(K)
    E = J(rows(K), rows(K), 0)
    for (i = 1; i <= rows(K); i++) {
        for (j = 1; j <= rows(K); j++) {
            x = W[i, j] - R[i, j]
            if (i == j) E[i, j] = W[i, i] - 1
            else if (K[i, j] > 0) E[i, j] = x - lam
            else if (K[i, j] < 0) E[i, j] = x + lam
            else if (x > lam) E[i, j] = x - lam
            else if (x < -lam) E[i, j] = x + lam
        }
    }
    eta = sqrt(sum(diagonal(E * K * E * K)))
    return(eta / (1 - eta))
}

void tin_cases()
{
    string matrix D
    string colvector cs
    real matrix R, S, T, K, A, O, A0, O0, F, B, OB, G
    real rowvector info
    real scalar c, p, N, steps, e, d, sw, i, j, m, far
    string scalar s

    D  = st_sdata(., .)
    cs = uniqrows(D[., 1])
    tin_ck(rows(cs) == 12, "the reference has its 12 cases")
    m = 0
    for (c = 1; c <= rows(cs); c++) {
        s = cs[c]
        N = tin_get(D, s, "N")
        p = tin_get(D, s, "p")
        R = tin_mat(D, s, "r", p, 1)
        S = R
        // 1
        if (tin_get(D, s, "steps") > 0) {
            m = m + 1
            S = tin_mat(D, s, "smooth", p, 1)
            steps = .
            T = dwlsmv_nearcorr(R, steps)
            tin_ck(steps == tin_get(D, s, "steps"), s + ": steps of the smoothing, " + strofreal(steps))
            d = tin_dist(T, S)
            tin_ck(d <= 1e-10, s + ": smoothed matrix, largest difference " + strofreal(d))
            tin_ck(T == T' & diagonal(T) == J(p, 1, 1), s + ": symmetric, unit diagonal, exactly")
            tin_ck(min(symeigenvalues(T)) > 0, s + ": positive definite")
            tin_ck(tin_dist(T, R) > 1e-3, s + ": not vacuous, the smoothing changed the matrix")
        }
        // 2
        info = .
        K = dwlsmv_netpath(S, N, info)
        tin_ck(info[2] == tin_get(D, s, "level"), s + ": level " + strofreal(info[2]))
        tin_ck(info[3] == tin_get(D, s, "gamma"), s + ": gamma " + strofreal(info[3]))
        tin_ck(abs(info[1] / tin_get(D, s, "lambda") - 1) <= 1e-14, s + ": penalty")
        // 3
        A = O = .
        dwlsmv_overlap(K, A, O)
        A0 = tin_mat(D, s, "link", p, 0)
        O0 = tin_mat(D, s, "overlap", p, 0)
        e  = tin_eps(info[5]) + tin_eps(tin_get(D, s, "delta"))
        d  = tin_dist(A, A0)
        tin_ck(info[5] <= 1e-8 & e < 3e-8, s + ": certified, bound on the links " + strofreal(e))
        tin_ck(d <= e, s + ": links, largest difference " + strofreal(d))
        tin_ck((A :!= 0) == (A0 :!= 0), s + ": the same pairs have a link")
        tin_ck(A == A' & O == O' & K == K', s + ": exactly symmetric")
        // 4
        G = abs(O - O0) - tin_werr(A0, O0, e)
        tin_ck(missing(G) == 0 & max(G) <= 0, s + ": scores, largest difference " + strofreal(tin_dist(O, O0)))
        // 5
        d = -N * (ln(det(K)) - trace(S * K)) + (sum(K :!= 0) - p) / 2 * (ln(N) + 4 * info[3] * ln(p))
        tin_ck(abs(d - info[4]) <= 1e-9 * abs(d), s + ": EBIC " + strofreal(d))
        // 6: at a point well away from the solution, where both formulas are far from rounding
        F = .97 * K + .03 * I(p)
        d = dwlsmv_glasso_delta(F, S, info[1])
        tin_ck(d < . & d > 1e-4 & abs(d / tin_delta(F, S, info[1]) - 1) <= 1e-8, s + ": certificate against its definition, " + strofreal(d))
        if (d < 1) {
            B = OB = .
            dwlsmv_overlap(F, B, OB)
            tin_ck(tin_dist(B, A0) <= tin_eps(d) + e, s + ": and it covers the error of that network")
        }
        // 7: another start
        far = info[1]
        F   = I(p) * 3 + J(p, p, .5)
        sw  = .
        d   = dwlsmv_glasso(S, far, F, 1e-8, 400, sw)
        B = OB = .
        dwlsmv_overlap(F, B, OB)
        tin_ck(d <= 1e-8 & sw >= 1 & tin_dist(B, A0) <= tin_eps(d) + tin_eps(tin_get(D, s, "delta")), s + ": from another start, " + strofreal(sw) + " sweeps")
        // 8: items 1, 3, 5, ... reversed
        F = diag((-1) :^ (1::p))
        T = F * S * F
        B = OB = .
        dwlsmv_overlap(dwlsmv_netpath(T, N, info), B, OB)
        e = tin_eps(info[5]) + tin_eps(tin_get(D, s, "delta"))
        tin_ck(info[2] == tin_get(D, s, "level") & tin_dist(F * B * F, A0) <= e, s + ": reversed items, links")
        tin_ck(max(abs(OB - O0) - tin_werr(A0, O0, e)) <= 0, s + ": reversed items, scores")
    }
    tin_ck(m == 3, "three cases are smoothed")
}

void tin_special()
{
    real matrix R, K, A, O, W, S, P
    real rowvector info
    real scalar d, e, lam, sw

    // 6: a link wrongly set to 0 (the derivation's example): the exact solution with k_23 forced to 0
    R   = (1, .6, .6 \ .6, 1, .38 \ .6, .38, 1)
    lam = .06
    W   = (1, .54, .54 \ .54, 1, .54^2 \ .54, .54^2, 1)
    K   = invsym(W)
    K[2, 3] = K[3, 2] = 0
    d   = dwlsmv_glasso_delta(K, R, lam)
    A = O = .
    dwlsmv_overlap(K, A, O)
    S  = I(3)
    sw = .
    e  = dwlsmv_glasso(R, lam, S, 1e-8, 400, sw)
    P  = W = .
    dwlsmv_overlap(S, P, W)
    tin_ck(d > .01 & d < . & P[2, 3] != 0 & tin_dist(A, P) <= tin_eps(d) + tin_eps(e), "a link wrongly set to 0 shows in the certificate")
    tin_ck(dwlsmv_glasso_delta((1, 2 \ 2, 1), I(2), .1) == ., "no certificate for a matrix that is not positive definite")
    tin_ck(dwlsmv_glasso_delta(I(2) * 5, I(2), .1) == ., "no certificate at eta >= 1")

    // 9: tiny correlations and few observations: no links at any gamma, level 1
    R = (1, .01, .02 \ .01, 1, .03 \ .02, .03, 1)
    info = .
    K = dwlsmv_netpath(R, 50, info)
    tin_ck(info[1] == .03 & info[2] == 1 & info[3] == 0, "the first penalty is the largest correlation, exactly")
    tin_ck(K == I(3), "and the network has no link, exactly")
    A = O = .
    dwlsmv_overlap(K, A, O)
    tin_ck(A == J(3, 3, 0) & O == J(3, 3, 0), "links and scores are then 0")
    K = dwlsmv_netpath(I(4), 100, info)
    tin_ck(K == I(4) & missing(info) == 5, "every correlation 0: no network fitted, results missing")

    // 11: the score by hand. K = I - A has links A; items 1 and 2: (.2 * .1 + .3) / (min(.5, .8) + 1 - .3)
    A = (0, .3, .2, 0 \ .3, 0, .1, .4 \ .2, .1, 0, 0 \ 0, .4, 0, 0)
    P = O = .
    dwlsmv_overlap(4 * (I(4) - A), P, O)
    tin_ck(tin_dist(P, A) <= 1e-15 & abs(O[1, 2] - .32 / 1.2) <= 1e-15, "the score by hand, unequal strengths")
    A = (0, -.09, .3 \ -.09, 0, .3 \ .3, .3, 0)
    dwlsmv_overlap(I(3) - A, P, O)
    tin_ck(O[1, 2] <= 1e-15 & P[1, 2] < 0, "a negative link can cancel shared neighbors")

    tin_ck((dwlsmv_scr_level(.3), dwlsmv_scr_level(.25), dwlsmv_scr_level(.2)) == (3, 2, 1), "a score at a limit belongs to the higher level")
    tin_ck((dwlsmv_scr_level(.3 - 1e-15), dwlsmv_scr_level(.25 - 1e-15), dwlsmv_scr_level(.2 - 1e-15)) == (2, 1, 0), "just below a limit it does not")

    // the listed pairs: (1,2) .25, (1,3) .40, (1,4) .19, (2,3) at the bound with .10, (2,4) .25, (3,4) at the bound with .50
    O = (0, .25, .4, .19 \ .25, 0, .1, .25 \ .4, .1, 0, .5 \ .19, .25, .5, 0)
    R = O + I(4) + .1 * (J(4, 4, 1) - I(4))
    S = J(4, 4, 0)
    S[2, 3] = S[3, 2] = S[3, 4] = S[4, 3] = 2
    S[1, 2] = S[2, 1] = 1
    P = dwlsmv_scr_pairs(R, S, O)
    W = (2, 3, 0, 1 \ 3, 4, 3, 1 \ 1, 3, 3, 0 \ 1, 2, 2, 0 \ 2, 4, 2, 0)
    tin_ck(rows(P) == 5, "five pairs are listed, none twice")
    if (rows(P) == 5) {
        tin_ck(P[., (1, 2, 5, 6)] == W, "bound first, then by score, ties by the order of the items")
        tin_ck(P[1, 3] == O[2, 3] & P[1, 4] == R[2, 3] & P[3, 3] == O[1, 3] & P[3, 4] == R[1, 3], "score and correlation in their columns")
    }
    P = dwlsmv_scr_pairs(I(3), J(3, 3, 0), J(3, 3, 0))
    tin_ck(rows(P) == 0 & cols(P) == 6, "no listed pair: 0 x 6")
}

// 12
void tin_strong(real scalar p, real scalar e)
{
    real matrix R, K, F, A, B, O
    real rowvector info
    real colvector l
    real scalar i, j, d, d0
    string scalar s
    l = .9 :+ .08 * ((1::p) :- 1) / (p - 1)
    R = l * l'
    for (i = 1; i <= p; i++) {
        for (j = 1; j <= p; j++) {
            R[i, j] = (i == j ? 1 : R[i, j] + e * sin(7 * i * j))
        }
    }
    s    = "strong scale of " + strofreal(p) + " items, " + strofreal(e)
    info = .
    K    = dwlsmv_netpath(R, 500, info, 10)
    d    = tin_delta(K, R, info[1])
    tin_ck(d <= 1.1e-8 & info[5] <= 1e-8, s + ": solved and certified, " + strofreal(d))
    tin_ck(sum(K :!= 0) > p, s + ": has links")
    // the values of the links moved, the pairs and signs kept
    F = K :* (1 :+ .0005 * (I(p) :- .5))
    d0 = dwlsmv_glasso_delta(F, R, info[1])
    d  = dwlsmv_glasso_newton(R, info[1], F, 1e-8, d0)
    A = B = O = .
    dwlsmv_overlap(K, A, O)
    dwlsmv_overlap(F, B, O)
    tin_ck((d0 > 1e-3) & d <= 1e-8 & tin_dist(A, B) <= tin_eps(d) + tin_eps(info[5]), s + ": Newton steps from nearby, certificate " + strofreal(d0) + " to " + strofreal(d))
    // pairs without a link get a small one, of either sign in turn
    F  = K
    d0 = 0
    for (i = 1; i < p; i++) {
        for (j = i + 1; j <= p; j++) {
            if (K[i, j] == 0) {
                d0 = d0 + 1
                F[i, j] = F[j, i] = .001 * (-1)^d0
            }
        }
    }
    if (e == .01) {
        tin_ck(d0 >= 10, s + ": pairs without a link, " + strofreal(d0))
        d = dwlsmv_glasso_newton(R, info[1], F, 1e-8, .)
        tin_ck(d <= 1e-8 & (F :!= 0) == (K :!= 0), s + ": wrong links are taken out, certificate " + strofreal(d))
    }
}

void tin_cap(real scalar cap)
{
    real rowvector info
    real matrix K
    info = .
    K = dwlsmv_netpath((1, .8, .8 \ .8, 1, .35 \ .8, .35, 1), 500, info, cap)
}
end

* a level that is not solved stops the routine with rc 3498: here that is a failed check
foreach f in "cases()" "special()" "strong(20, .004)" "strong(20, .01)" "strong(30, .004)" {
    capture noisily mata: tin_`f'
    mata: tin_ck(`=_rc' == 0, "tin_`f': every network is solved, rc `=_rc'")
}

* 10
capture mata: tin_cap(400)
mata: tin_ck(`=_rc' == 0, "400 sweeps: solved")
capture mata: tin_cap(0)
mata: tin_ck(`=_rc' == 3498, "no sweep allowed: stops with rc 3498")

if $TIN_NF {
    display as error "test_itemscreen_net: $TIN_NF check(s) failed"
    exit 9
}
display as result "test_itemscreen_net: all checks passed"
exit 0
