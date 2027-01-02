*! dwlsmv -- itemscreen step 2: smoothing a correlation matrix (spec Module 12; derivation SC11)
*!
*!     real matrix dwlsmv_nearcorr(real matrix R, real scalar steps)
*!
*! What Matrix::nearPD(corr = TRUE) returns, its constants included, since that is what EGAnet calls (owner,
*! 2026-12-28), in SC11(b)'s form with one vector y in place of a matrix of corrections. Constants: eigenvalues
*! up to 1e-6 of the largest are cut; the loop stops at a relative change of 1e-7 in the largest absolute row
*! sum, or after 100 steps, which is not an error (SC11(d)); at the end eigenvalues are raised to at least 1e-8
*! of the largest and the diagonal is scaled back to 1. steps is filled with the number of steps.
*! Whether R needs smoothing is the caller's decision. For the screen only; estimation never uses the result.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

real matrix dwlsmv_nearcorr(real matrix R, real scalar steps)
{
    real matrix X, X0, P, V
    real colvector y
    real rowvector d, u
    real scalar p, conv, k, floorval

    p     = rows(R)
    X     = R
    y     = J(p, 1, 0)
    steps = 0
    conv  = .
    V = d = .
    while (steps < 100 & conv > 1e-7) {
        symeigensystem(R + diag(y), V, d)
        k  = sum(d :> 1e-6 * d[1])
        P  = V[|1, 1 \ p, k|]
        P  = (P :* d[|1 \ k|]) * P'
        P  = (P + P') / 2
        y  = y + (1 :- diagonal(P))
        X0 = X
        X  = P
        _diag(X, 1)
        conv  = max(rowsum(abs(X - X0))) / max(rowsum(abs(X0)))
        steps = steps + 1
    }
    symeigensystem(X, V, d)
    floorval = 1e-8 * d[1]
    if (d[p] < floorval) {
        u = d :* (d :>= floorval) + floorval * (d :< floorval)
        X = (V :* u) * V'
        X = (X + X') / 2
        y = sqrt(diagonal(X))
        X = X :/ (y * y')
        _diag(X, 1)
    }
    return(X)
}

end
