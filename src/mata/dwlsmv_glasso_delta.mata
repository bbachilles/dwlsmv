*! dwlsmv -- itemscreen: the certificate of a computed network (spec Module 12; derivation SC3)
*!
*!     real scalar dwlsmv_glasso_delta(real matrix K, real matrix R, real scalar lam)
*!
*! delta = eta / (1 - eta), eta = ||L' E L||_F with K = L L' and E the amount by which SC1(b)'s optimality
*! conditions fail. Every link of K is then within 2 delta / (1 - delta) of the exact one. Missing if K is not
*! positive definite or eta >= 1: no certificate. It needs K, R and lam only, whatever routine made K, so a test
*! can call it on another program's result.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

real scalar dwlsmv_glasso_delta(real matrix K, real matrix R, real scalar lam)
{
    real matrix L, G, E
    real scalar eta

    if (missing(K)) {
        return(.)
    }
    L = cholesky(K)
    if (missing(L)) {
        return(.)
    }
    G = cholinv(K) - R
    if (missing(G)) {
        return(.)
    }
    // where a pair has a link, w - r - lam sign(k); where it has none, what |w - r| exceeds lam by
    E = (K :!= 0) :* (G - lam * sign(K)) + (K :== 0) :* sign(G) :* (abs(G) :- lam) :* (abs(G) :> lam)
    _diag(E, diagonal(G))
    E   = L' * E * L
    eta = sqrt(quadsum(E :^ 2))
    if (eta >= 1) {
        return(.)
    }
    return(eta / (1 - eta))
}

end
