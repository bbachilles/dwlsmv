*! dwlsmv -- Module 12: the reliability of a sum score (categorical omega; estat reliability)
*!
*! Mathematics: spec/derivations/reliability.qmd, RL1 (value), RL6 and RL7 (gradient), RL8 (items that run
*! against the others). Spec: Module 12, "Reliability of a sum score".
*!
*!   dwlsmv_rel_gam(tj, tk, dj, dk, r)
*!       gamma_jk(r), the covariance of two items' scores when their latent responses correlate r. tj, tk are
*!       the finite thresholds, dj, dk the distances between neighboring codes (negative: reversed item).
*!   dwlsmv_rel_model(T0, nu, om, al, L, B, P, Th, T, C, R, A, Phi, kap)
*!       One group's model-implied quantities on the unit-variance latent responses. Fills T (thresholds,
*!       nI x (most categories - 1), missing beyond an item's last), C (the factors' part), R (all of it,
*!       diagonal 1), A = (I-B)^-1, Phi and the factor means kap. One group: nu = 0, om = 1, al = 0.
*!   dwlsmv_rel_status(T, om, C, R, I, who)
*!       Why the item set I has no value: 0 none, 1 thresholds out of order or a scale factor <= 0,
*!       2 a communality above 1, 3 C_II not positive semidefinite, 4 Theta_II not, 5 R_II not positive
*!       definite. The first that applies. who: the item, for 1 (negative: its scale factor) and 2; else 0.
*!   dwlsmv_rel(T, D, C, R, I)
*!       The coefficient of set I. Only for status 0.
*!   dwlsmv_rel_grad(T, D, C, R, I, G, GD, gt)
*!       RL6's pieces: G = G^N - G^D, G^D, and gt, the derivative by threshold (same shape as T).
*!       Only for status 0 and communalities below 1.
*!   dwlsmv_rel_sign(T, D, C, I)
*!       RL8. One row per item of a connected block that has two sides: (block, item, side, tie); side 1 is
*!       the smaller side, or with a tie the one without the block's first item.
*!
*! Statuses 2, 4 and 5 are dwlsmv_admissible()'s rules, exactly and without a tolerance. C_II is singular in
*! every proper model with more items than factors, so status 3 needs one: 1e-8 of the largest eigenvalue.
*! binormal() is not called at |r| >= 1: Phi2(a, b; 1) = Phi(min(a, b)).
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

// Phi2(a, b; r), with its limits at |r| = 1 (a product of two loadings of size 1 can pass 1 by rounding)
real scalar dwlsmv_rel_phi2(real scalar a, real scalar b, real scalar r)
{
    if (r >= 1) {
        return(normal(a < b ? a : b))
    }
    if (r <= -1) {
        return(normal(a) > normal(-b) ? normal(a) - normal(-b) : 0)
    }
    return(binormal(a, b, r))
}

real scalar dwlsmv_rel_gam(real rowvector tj, real rowvector tk, real rowvector dj, real rowvector dk,
                           real scalar r)
{
    real scalar c, h, s

    s = 0
    for (c = 1; c <= cols(tj); c++) {
        if (tj[c] < .) {
            for (h = 1; h <= cols(tk); h++) {
                if (tk[h] < .) {
                    s = s + dj[c] * dk[h] * (dwlsmv_rel_phi2(tj[c], tk[h], r) - normal(tj[c]) * normal(tk[h]))
                }
            }
        }
    }
    return(s)
}

void dwlsmv_rel_model(real matrix T0, real colvector nu, real colvector om, real colvector al,
                      real matrix L, real matrix B, real matrix P, real matrix Th,
                      real matrix T, real matrix C, real matrix R, real matrix A, real matrix Phi,
                      real colvector kap)
{
    real matrix Bk
    real scalar k, n

    n  = rows(B)
    A  = I(n)
    Bk = I(n)
    for (k = 1; k < n; k++) {
        Bk = Bk * B
        A  = A + Bk
    }
    Phi = A * P * A'
    Phi = (Phi + Phi') / 2
    kap = A * al
    T   = om :* (T0 :- nu :- L * kap)
    C   = (om :* L) * Phi * (om :* L)'
    C   = (C + C') / 2
    R   = C + Th
    _diag(R, 1)
}

real scalar dwlsmv_rel_status(real matrix T, real colvector om, real matrix C, real matrix R,
                              real rowvector I, real scalar who)
{
    real scalar i, j, c
    real rowvector w
    real matrix Q

    who = 0
    for (i = 1; i <= cols(I); i++) {
        j = I[i]
        if (!(om[j] > 0 & om[j] < .)) {
            who = -j
            return(1)
        }
        if (T[j, 1] >= .) {
            _error("dwlsmv: internal error, an item without thresholds")
        }
        for (c = 2; c <= cols(T); c++) {
            if (T[j, c] < .) {
                if (T[j, c] <= T[j, c - 1]) {
                    who = j
                    return(1)
                }
            }
        }
    }
    for (i = 1; i <= cols(I); i++) {
        if (1 - C[I[i], I[i]] < 0) {
            who = I[i]
            return(2)
        }
    }
    w = symeigenvalues(C[I, I])
    if (min(w) < -1e-8 * max(abs(w))) {
        return(3)
    }
    Q = R[I, I] - C[I, I]
    _makesymmetric(Q)
    if (min(symeigenvalues(Q)) < 0) {
        return(4)
    }
    if (min(symeigenvalues(R[I, I])) <= 0) {
        return(5)
    }
    return(0)
}

real scalar dwlsmv_rel(real matrix T, real matrix D, real matrix C, real matrix R, real rowvector I)
{
    real scalar i, h, j, k, m, N, S

    N = S = 0
    for (i = 1; i <= cols(I); i++) {
        for (h = 1; h <= i; h++) {
            j = I[i]
            k = I[h]
            m = (i == h ? 1 : 2)
            N = N + m * dwlsmv_rel_gam(T[j, .], T[k, .], D[j, .], D[k, .], C[j, k])
            S = S + m * dwlsmv_rel_gam(T[j, .], T[k, .], D[j, .], D[k, .], R[j, k])
        }
    }
    if (missing(N) | missing(S)) {
        _error("dwlsmv: internal error, missing value in the reliability of a sum")
    }
    return(N / S)
}

void dwlsmv_rel_grad(real matrix T, real matrix D, real matrix C, real matrix R, real rowvector I,
                     real matrix G, real matrix GD, real matrix gt)
{
    real scalar i, h, j, k, c, e, p, S, w, a, b, r, u, un, ud, s
    real matrix GN

    p  = rows(T)
    w  = dwlsmv_rel(T, D, C, R, I)
    S  = 0
    for (i = 1; i <= cols(I); i++) {
        for (h = 1; h <= cols(I); h++) {
            S = S + dwlsmv_rel_gam(T[I[i], .], T[I[h], .], D[I[i], .], D[I[h], .], R[I[i], I[h]])
        }
    }
    GN = J(p, p, 0)
    GD = J(p, p, 0)
    gt = J(p, cols(T), 0)
    for (i = 1; i <= cols(I); i++) {
        j = I[i]
        for (h = 1; h <= cols(I); h++) {
            k = I[h]
            for (c = 1; c <= cols(T); c++) {
                a = T[j, c]
                if (a < .) {
                    s = 0
                    for (e = 1; e <= cols(T); e++) {
                        b = T[k, e]
                        if (b < .) {
                            // d Phi2 / d r is the bivariate density
                            r = C[j, k]
                            u = 1 - r^2
                            GN[j, k] = GN[j, k] + D[j, c] * D[k, e] *
                                exp(-(a^2 - 2 * r * a * b + b^2) / (2 * u)) / (2 * pi() * sqrt(u)) / S
                            un = normal((b - r * a) / sqrt(u))
                            r  = R[j, k]
                            if (j == k) {
                                // R_jj = 1 is not a parameter; the limit of the conditional probability
                                ud = (b > a ? 1 : (b == a ? .5 : 0))
                            }
                            else {
                                u = 1 - r^2
                                GD[j, k] = GD[j, k] + w * D[j, c] * D[k, e] *
                                    exp(-(a^2 - 2 * r * a * b + b^2) / (2 * u)) / (2 * pi() * sqrt(u)) / S
                                ud = normal((b - r * a) / sqrt(u))
                            }
                            s = s + D[k, e] * ((un - normal(b)) - w * (ud - normal(b)))
                        }
                    }
                    gt[j, c] = gt[j, c] + 2 * D[j, c] * normalden(a) * s / S
                }
            }
        }
    }
    G = GN - GD
}

real matrix dwlsmv_rel_sign(real matrix T, real matrix D, real matrix C, real rowvector I)
{
    real matrix M, X, out
    real rowvector e, link, ix, v, side
    real scalar n, i, h, b, n1, n2, r, tie, ch

    n   = cols(I)
    out = J(0, 4, .)
    M   = J(n, n, 0)
    for (i = 1; i <= n; i++) {
        for (h = 1; h <= i; h++) {
            M[i, h] = dwlsmv_rel_gam(T[I[i], .], T[I[h], .], D[I[i], .], D[I[h], .], C[I[i], I[h]])
            M[h, i] = M[i, h]
        }
    }
    // connected blocks, the link relative to the two items' own terms
    link = (1..n)
    ch   = 1
    while (ch) {
        ch = 0
        for (i = 1; i <= n; i++) {
            for (h = 1; h <= n; h++) {
                if (link[h] < link[i]) {
                    if (M[i, i] > 0 & M[h, h] > 0) {
                        if (abs(M[i, h]) > 1e-6 * sqrt(M[i, i] * M[h, h])) {
                            link[i] = link[h]
                            ch = 1
                        }
                    }
                }
            }
        }
    }
    b = 0
    for (r = 1; r <= n; r++) {
        ix = J(1, 0, .)
        for (i = 1; i <= n; i++) {
            if (link[i] == r) {
                ix = ix, i
            }
        }
        if (cols(ix) >= 2) {
            symeigensystem(M[ix, ix], X = ., e = .)
            v    = X[., 1]'
            side = (v * v[1] :< 0)
            n1   = sum(side)
            n2   = cols(ix) - n1
            if (n1 > 0) {
                b++
                tie = (n1 == n2)
                if (n1 > n2) {
                    side = 1 :- side
                }
                for (i = 1; i <= cols(ix); i++) {
                    out = out \ (b, I[ix[i]], side[i], tie)
                }
            }
        }
    }
    return(out)
}

end
