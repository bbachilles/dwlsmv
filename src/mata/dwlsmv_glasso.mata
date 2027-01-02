*! dwlsmv -- itemscreen step 3: one network at one penalty (spec Module 12; derivation SC4)
*!
*!     real scalar dwlsmv_glasso(real matrix R, real scalar lam, real matrix K, real scalar tol,
*!                               real scalar cap, real scalar sweeps)
*!
*! Minimises -log det K + tr(RK) + lam * sum over j != k of |k_jk|; the diagonal is not penalised. K is the
*! start on entry, any positive definite matrix, and the solution on return. Sweeps over the columns, each
*! column a lasso in b = K[-j, j] with the matrix A = (K without row and column j)^-1. Stops when the
*! certificate dwlsmv_glasso_delta() is at most tol and returns it; returns missing when cap sweeps do not
*! reach it. Never stops on the change between sweeps. sweeps is filled with the number of sweeps.
*!
*! A column's lasso is solved exactly on its present support: b_S = -A_SS^-1 (r_S + lam sign_S), accepted if the
*! signs hold and no item outside S violates |r_i + (Ab)_i| <= lam. If not, one pass of SC4's coordinate steps
*! changes the support and the solve is tried again. This is SC4's column problem, not another one; it is
*! solved this way because Mata is slow on scalar loops (in R, 60 items: 100,000 solves in place of 65 million
*! coordinate steps, the same K to 5e-10). The certificate judges the result either way.
*!
*! After each sweep the links are improved with their number and signs held fixed (derivation, "Finishing a level"):
*! Newton steps on the pairs that have a link. On scales of many strong items sweeps alone need hundreds of
*! rounds per level, with the steps one to three. A step never brings a link in; only a sweep does.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

real scalar dwlsmv_glasso(real matrix R, real scalar lam, real matrix K, real scalar tol,
                          real scalar cap, real scalar sweeps)
{
    real matrix A, W
    real colvector b, g
    real scalar p, j, delta

    p      = rows(R)
    sweeps = 0
    delta  = .
    while (sweeps < cap) {
        W = cholinv(K)
        if (missing(W)) {
            return(.)
        }
        for (j = 1; j <= p; j++) {
            // row and column j of A are 0 and take no part
            A = W - W[., j] * W[j, .] / W[j, j]
            A[., j] = J(p, 1, 0)
            A[j, .] = J(1, p, 0)
            b = K[., j]
            b[j] = 0
            b = dwlsmv_glasso_col(A, R[., j], lam, b, j)
            g = A * b
            K[., j] = b
            K[j, .] = b'
            K[j, j] = 1 + quadsum(b :* g)
            W = A + g * g'
            W[., j] = -g
            W[j, .] = -g'
            W[j, j] = 1
        }
        sweeps = sweeps + 1
        delta  = dwlsmv_glasso_delta(K, R, lam)
        if (delta <= tol) {
            return(delta)
        }
        delta = dwlsmv_glasso_newton(R, lam, K, tol, delta)
        if (delta <= tol) {
            return(delta)
        }
    }
    return(.)
}

// Newton steps for the pairs with a link, signs fixed: there the objective is -log det K + tr((R + lam S)K), S = sign(K)
// off the diagonal. The step D solves (WDW) = -(R + lam S - W) on these pairs, W = K^-1, by conjugate gradients
// preconditioned with G -> KGK, the exact solution when every pair has a link. A step that would change a sign stops
// at the first zero, and that link is taken out. K changes only to a positive definite matrix; returns its certificate.
real scalar dwlsmv_glasso_newton(real matrix R, real scalar lam, real matrix K, real scalar tol, real scalar start)
{
    real matrix W, S, M, D, G, Z, Q, H, T, X
    real scalar p, it, k, a, rz, r0, rn, t, d, delta

    p     = rows(R)
    delta = start
    for (it = 1; it <= 50; it++) {
        W = cholinv(K)
        if (missing(W)) {
            return(delta)
        }
        S = sign(K)
        _diag(S, 0)
        M  = (K :!= 0)
        D  = J(p, p, 0)
        G  = -(R + lam * S - W) :* M
        Z  = (K * G * K) :* M
        Q  = Z
        rz = quadsum(G :* Z)
        r0 = rz
        if (missing(rz) | rz <= 0) {
            return(delta)
        }
        for (k = 1; k <= 200; k++) {
            H  = (W * Q * W) :* M
            a  = rz / quadsum(Q :* H)
            D  = D + a * Q
            G  = G - a * H
            Z  = (K * G * K) :* M
            rn = quadsum(G :* Z)
            // a hundredth of the start in the norm of the certificate: Newton's next step does the rest
            if (missing(rn) | rn <= 1e-4 * r0) {
                break
            }
            Q  = Z + rn / rz * Q
            rz = rn
        }
        if (missing(D)) {
            return(delta)
        }
        D = (D + D') / 2
        T = K + D
        // links whose sign would change; a diagonal entry that would is caught by the certificate below
        X = (K :!= 0) :* (sign(T) :!= sign(K))
        _diag(X, 0)
        if (any(X)) {
            Q = (-K :/ D) :/ X
            t = min(Q)
            T = (K + t * D) :* (Q :> t * (1 + 1e-12))
            if (missing(cholesky(T))) {
                return(delta)
            }
            K     = T
            delta = dwlsmv_glasso_delta(K, R, lam)
        }
        else {
            if (missing(cholesky(T))) {
                return(delta)
            }
            d = dwlsmv_glasso_delta(T, R, lam)
            // no gain: rounding, or links are missing, which only a sweep can add
            if (d >= delta & delta < .) {
                return(delta)
            }
            K     = T
            delta = d
        }
        if (delta <= tol) {
            return(delta)
        }
    }
    return(delta)
}

// The lasso of column j from the start b: min b'Ab/2 + r'b + lam sum |b|, b[j] = 0 throughout.
real colvector dwlsmv_glasso_col(real matrix A, real colvector r, real scalar lam,
                                 real colvector b, real scalar j)
{
    real colvector x, z, sg, g, at
    real scalar p, t, i, u, nw, ok

    p = rows(A)
    x = b
    for (t = 1; t <= 200; t++) {
        // the exact solution on the support of x, if it is one
        z  = J(p, 1, 0)
        ok = 1
        if (any(x :!= 0)) {
            at = selectindex(x :!= 0)
            sg = sign(x[at])
            z[at] = -cholsolve(A[at, at], r[at] + lam * sg)
            ok = (missing(z) == 0)
            if (ok) {
                ok = all(sign(z[at]) :== sg)
            }
        }
        if (ok) {
            g = (abs(r + A * z) :* (z :== 0))
            g[j] = 0
            // 1e-13: rounding at a boundary must not reopen a solved column
            if (max(g) <= lam * (1 + 1e-13)) {
                return(z)
            }
        }
        // one pass of coordinate steps
        g = A * x
        for (i = 1; i <= p; i++) {
            if (i == j) continue
            u   = A[i, i] * x[i] - r[i] - g[i]
            nw  = 0
            if (abs(u) > lam) {
                nw = (u - lam * sign(u)) / A[i, i]
            }
            if (nw != x[i]) {
                g    = g + A[., i] * (nw - x[i])
                x[i] = nw
            }
        }
    }
    return(x)
}

end
