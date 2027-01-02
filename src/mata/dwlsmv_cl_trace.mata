*! dwlsmv -- clustered data: the corrected second trace and the F reference (derivation CL6, CL8, CL16)
*!
*! Executed under StataMP 18 on 2026-12-30: test_cluster.do, test_cluster_ref.do
*!
*!     real matrix    dwlsmv_cl_gtraces(real matrix Delta, real colvector w, real matrix Om, real colvector dg)
*!     real rowvector dwlsmv_cl_trace(real matrix R, real colvector nu, real scalar D)
*!
*! dwlsmv_cl_gtraces(): with U = W - W Delta (Delta' W Delta)^-1 Delta' W, W = diag(w), and Om block diagonal with
*! blocks of dg[1], dg[2], ... rows, row g is (Tr(U_gg Om_g), Tr((U_gg Om_g)^2)) and row G + 1 is
*! (Tr(U Om), Tr((U Om)^2)). U is not formed. w is given and not read off Om's diagonal: with clusters the two come
*! from different matrices. With w = 1/diag(Om) the last row is dwlsmv_traces().
*!
*! dwlsmv_cl_trace(): R is that matrix, nu one df per group, D the degrees of freedom of the test. Returns
*!
*!     (t2 corrected, e, f)
*!     q~_g = nu^2 / ((nu - 1)(nu + 2)) (q_g - r_g^2 / nu)
*!     t2~  = max(t2 - sum(q_g - q~_g), t1^2 / D),  e = t1^2 / t2~
*!     f    = t1^2 / sum_g max(q~_g, r_g^2 / D) / nu_g
*!
*! nu_g <= 1 + 1e-8 in any group: q~_g is 0/0 there, t2~ is the floor, and that group's term in f is r_g^2 / D.
*! A group with r_g <= 1e-12 t1 contributes nothing and is left out.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

real matrix dwlsmv_cl_gtraces(real matrix Delta, real colvector w, real matrix Om, real colvector dg)
{
    real matrix R, WD, Ei, Gg, Bg, Cg, EB, B, C, Og
    real colvector ix, wg
    real scalar g, G, o, a, s

    if (rows(Delta) != rows(w) | rows(Om) != rows(w) | cols(Om) != rows(w) | sum(dg) != rows(w)) {
        _error("dwlsmv_cl_gtraces: Delta, w, Om and the blocks are not conformable")
    }
    if (missing(Delta) | missing(w) | missing(Om)) {
        _error("dwlsmv_cl_gtraces: an input has missing values")
    }
    if (min(w) <= 0) {
        _error("dwlsmv_cl_gtraces: a weight is not positive")
    }
    G  = rows(dg)
    WD = w :* Delta
    Ei = cholinv(quadcross(Delta, w, Delta))
    if (missing(Ei)) {
        _error("dwlsmv_cl_gtraces: Delta' W_D Delta is not positive definite")
    }
    R = J(G + 1, 2, 0)
    B = C = J(cols(Delta), cols(Delta), 0)
    s = 0
    o = 0
    for (g = 1; g <= G; g++) {
        ix = (o + 1)::(o + dg[g])
        Og = Om[ix, ix]
        wg = w[ix]
        Gg = quadcross(Og, WD[ix, .])
        Bg = quadcross(WD[ix, .], Gg)
        Cg = quadcross(Gg, wg, Gg)
        EB = quadcross(Ei, Bg)
        a  = quadcross(wg, quadcross(Og :* Og, wg))
        R[g, 1] = quadcross(wg, diagonal(Og)) - quadsum(diagonal(EB))
        R[g, 2] = a - 2 * quadsum(diagonal(quadcross(Ei, Cg))) + quadsum(diagonal(quadcross(EB', EB)))
        R[G + 1, 1] = R[G + 1, 1] + R[g, 1]
        s = s + a
        B = B + Bg
        C = C + Cg
        o = o + dg[g]
    }
    EB = quadcross(Ei, B)
    R[G + 1, 2] = s - 2 * quadsum(diagonal(quadcross(Ei, C))) + quadsum(diagonal(quadcross(EB', EB)))
    return(R)
}

real rowvector dwlsmv_cl_trace(real matrix R, real colvector nu, real scalar D)
{
    real scalar G, g, t1, t2, fl, bind, qt, v, r, q

    G = rows(R) - 1
    if (G < 1 | cols(R) != 2 | rows(nu) != G) {
        _error("dwlsmv_cl_trace: the traces and nu are not conformable")
    }
    t1 = R[G + 1, 1]
    if (missing(R) | missing(D) | t1 <= 0 | D < 1) {
        _error("dwlsmv_cl_trace: a trace is missing or not positive, or D < 1")
    }
    t2   = R[G + 1, 2]
    fl   = t1^2 / D
    bind = 0
    v    = 0
    for (g = 1; g <= G; g++) {
        r = R[g, 1]
        q = R[g, 2]
        if (r <= 1e-12 * t1) {
            continue
        }
        if (missing(nu[g])) {
            _error("dwlsmv_cl_trace: nu is missing for a group that contributes")
        }
        if (nu[g] <= 1 + 1e-8) {
            bind = 1
            v    = v + r^2 / D / nu[g]
            continue
        }
        qt = nu[g]^2 / ((nu[g] - 1) * (nu[g] + 2)) * (q - r^2 / nu[g])
        t2 = t2 - q + qt
        v  = v + max((qt, r^2 / D)) / nu[g]
    }
    t2 = (bind ? fl : max((t2, fl)))
    return((t2, t1^2 / t2, t1^2 / v))
}

end
