*! dwlsmv -- itemscreen steps 3 and 4: the 100 networks and the choice by EBIC (spec Module 12; derivation SC5)
*!
*!     real matrix dwlsmv_netpath(real matrix R, real scalar N, real rowvector info, | real scalar cap)
*!
*! R is positive definite with a unit diagonal. Returns the chosen network K. info is filled with
*! (penalty, its number 1 to 100, gamma, EBIC, certificate). The settings are fixed (spec): with m the largest
*! absolute correlation, lambda_i = m * .1^((i - 1)/99), so lambda_1 is m itself; EBIC with gamma .5, then .25,
*! then 0 while some item has no link. If an item still has none at 0, that network is kept. The networks are
*! the same at every gamma, so nothing is refitted. An exact tie goes to the larger penalty.
*! m = 0: K = I and info is missing. A level that ends without a certificate within cap sweeps (400; the
*! argument is for the test of this exit) is a numerical failure: rc 3498, naming the level.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

real matrix dwlsmv_netpath(real matrix R, real scalar N, real rowvector info, | real scalar cap)
{
    pointer(real matrix) colvector net
    real matrix K
    real colvector q, fit, delta, lam, e
    real rowvector gs
    real scalar p, m, i, h, g, best, sweeps, most

    p    = rows(R)
    most = (args() < 4 ? 400 : cap)
    info = J(1, 5, .)
    K    = I(p)
    m    = max(abs(R - diag(diagonal(R))))
    if (m == 0) {
        return(K)
    }
    net = J(100, 1, NULL)
    q = fit = delta = lam = J(100, 1, .)
    sweeps = 0
    for (i = 1; i <= 100; i++) {
        lam[i]   = m * .1^((i - 1) / 99)
        delta[i] = dwlsmv_glasso(R, lam[i], K, 1e-8, most, sweeps)
        if (missing(delta[i])) {
            errprintf("itemscreen: the network at penalty %g of 100 (%9.0g) was not solved", i, lam[i])
            errprintf(" within %g sweeps.\n", most)
            errprintf("This is a numerical failure. No result is given.\n")
            exit(3498)
        }
        // a copy: K goes on to the next level
        net[i] = &(K :+ 0)
        q[i]   = (sum(K :!= 0) - p) / 2
        fit[i] = 2 * quadsum(ln(diagonal(cholesky(K)))) - quadsum(R :* K)
    }
    gs = (.5, .25, 0)
    for (h = 1; h <= 3; h++) {
        g    = gs[h]
        e    = -N * fit + q * ln(N) + 4 * g * q * ln(p)
        best = 1
        for (i = 2; i <= 100; i++) {
            if (e[i] < e[best]) {
                best = i
            }
        }
        K = *net[best]
        if (min(colsum(K :!= 0)) > 1) {
            break
        }
    }
    info = (lam[best], best, g, e[best], delta[best])
    return(K)
}

end
