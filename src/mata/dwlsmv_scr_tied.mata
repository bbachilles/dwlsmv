*! dwlsmv -- itemscreen step 6: which item of a pair is more strongly tied to the rest (spec Module 12; derivation SC12)
*!
*!     real matrix dwlsmv_scr_tied(real matrix P, real matrix C, real matrix O, real matrix S, real scalar N)
*!     real matrix dwlsmv_scr_pearson(real matrix Y)
*!     real scalar dwlsmv_scr_named(real scalar Ra, real scalar Rb, real scalar N, real scalar z)
*!
*! P has a pair in the first two columns of each row; C the Pearson correlations of the recoded answers, not the
*! polychoric ones; O the overlap scores; S the statuses (2: at the bound). Returns one row per row of P: R_a, R_b, z,
*! and the number of the item named, 0 for about equal.
*!
*! The rest of a pair is every other item except its companions: at the bound with either item, or an unrounded
*! overlap score of .25 or more with either. R is the multiple correlation of an item with the rest. A correlation
*! matrix that is not positive definite is smoothed first (dwlsmv_nearcorr()), separately for the two items: smallest
*! eigenvalue at most epsilon(1), or no Cholesky factor. The second condition matters when the rest holds two identical
*! items: the eigenvalue is then rounding, and may lie just above the limit while the factor does not exist.
*! The limit 1.5 is not a test (SC12(f)).
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

real matrix dwlsmv_scr_tied(real matrix P, real matrix C, real matrix O, real matrix S, real scalar N)
{
    real matrix out
    real rowvector T
    real scalar r, k, a, b, Ra, Rb, z, who

    out = J(rows(P), 4, .)
    for (r = 1; r <= rows(P); r++) {
        a = P[r, 1]
        b = P[r, 2]
        T = J(1, 0, .)
        for (k = 1; k <= rows(C); k++) {
            if (k != a & k != b) {
                if (max((O[a, k], O[b, k])) < .25 & S[a, k] != 2 & S[b, k] != 2) {
                    T = T, k
                }
            }
        }
        out[r, 4] = 0
        if (cols(T)) {
            Ra  = dwlsmv_scr_multiple(C[(a, T), (a, T)])
            Rb  = dwlsmv_scr_multiple(C[(b, T), (b, T)])
            z   = .
            who = dwlsmv_scr_named(Ra, Rb, N, z)
            out[r, .] = (Ra, Rb, z, (who == 1) * a + (who == 2) * b)
        }
    }
    return(out)
}

// The multiple correlation of the first variable of a correlation matrix with the others; missing if there is none.
real scalar dwlsmv_scr_multiple(real matrix M)
{
    real matrix V
    real scalar bad, steps

    if (missing(M)) {
        return(.)
    }
    bad = (min(symeigenvalues(M)) <= epsilon(1))
    if (!bad) {
        bad = missing(cholesky(M))
    }
    V     = M
    steps = 0
    if (bad) {
        V = dwlsmv_nearcorr(M, steps)
    }
    V = cholinv(V)
    if (missing(V)) {
        return(.)
    }
    return(sqrt(max((0, 1 - 1 / V[1, 1]))))
}

// 1: the first item is named, 2: the second, 0: about equal. z is filled; it is missing when a value is, or when one
// is 1, where atanh() is missing. If only one of the two is 1, that item is named.
real scalar dwlsmv_scr_named(real scalar Ra, real scalar Rb, real scalar N, real scalar z)
{
    z = .
    if (missing((Ra, Rb))) {
        return(0)
    }
    if (Ra >= 1 | Rb >= 1) {
        return((Ra >= 1 & Rb < 1) + 2 * (Rb >= 1 & Ra < 1))
    }
    z = sqrt(N) * (atanh(Ra) - atanh(Rb))
    if (missing(z)) {
        return(0)
    }
    return((z > 1.5) + 2 * (z < -1.5))
}

// Pearson correlations of the columns, exactly symmetric with a unit diagonal
real matrix dwlsmv_scr_pearson(real matrix Y)
{
    real matrix D, C
    real rowvector m
    real colvector s
    real scalar j

    m = J(1, cols(Y), 0)
    for (j = 1; j <= cols(Y); j++) {
        m[j] = quadsum(Y[., j]) / rows(Y)
    }
    D = Y :- m
    C = quadcross(D, D)
    s = sqrt(diagonal(C))
    C = C :/ (s * s')
    C = (C + C') / 2
    _diag(C, 1)
    return(C)
}

end
