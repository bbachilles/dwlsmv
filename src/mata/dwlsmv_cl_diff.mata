*! dwlsmv -- clustered data: the traces of a fit's own test, and the difference test (derivation CL6, CL8, CL9, CL16)
*!
*! Executed under StataMP 18 on 2026-12-30: test_cluster.do, test_cluster_ref.do
*!
*!     real rowvector dwlsmv_cl_t3(real matrix Delta, struct dwlsmv_stage1 vector sts, real scalar D)
*!         (t1, t2, t2 corrected) of the test of fit: always Gamma_C, nu_g = J_g - 1, never the jackknife (CR-3)
*!
*!     real rowvector dwlsmv_cl_diff(real matrix Delta1, real matrix Delta0, struct dwlsmv_stage1 vector sts,
*!                                   real scalar Td)
*!         (F, e, f, p, nu, t1, t2, t2 corrected), nu the smallest nu_g of the groups that contribute
*!
*! Delta1 and Delta0 are the stacked Jacobians of the larger and the smaller model at their own estimates, Td = T0 - T1
*! with T = (N - G) F, as for dwlsmv_difftest(), which stays the routine of an unclustered pair. With the
*! deleted estimates present Gamma_J is used and nu_g is the effective number at the group's design effect; without
*! them Gamma_C and J_g - 1. The group's part of the restriction matrix uses
*!
*!     E1 = P1^-1 - h (h' P1 h)^-1 h',  A_g = (W Delta1)_g' Om_g (W Delta1)_g,  r_g = Tr(E1 A_g),  q_g = Tr((E1 A_g)^2)
*!
*! W comes from the person-level Gamma in every place.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

real rowvector dwlsmv_cl_t3(real matrix Delta, struct dwlsmv_stage1 vector sts, real scalar D)
{
    real matrix R
    real colvector dg, nu
    real scalar g, G

    G  = length(sts)
    dg = nu = J(G, 1, .)
    for (g = 1; g <= G; g++) {
        dg[g] = sts[g].map.D
        nu[g] = rows(sts[g].nclus) - 1
    }
    R = dwlsmv_cl_gtraces(Delta, 1 :/ diagonal(dwlsmv_omega(sts)), dwlsmv_omega(sts, 1), dg)
    if (D == 0) {
        return((R[G + 1, .], .))
    }
    return((R[G + 1, .], dwlsmv_cl_trace(R, nu, D)[1]))
}

real rowvector dwlsmv_cl_diff(real matrix Delta1, real matrix Delta0, struct dwlsmv_stage1 vector sts,
                              real scalar Td)
{
    real matrix Om, Op, P1, Pi, h, K, E1, X, A, As, M, R
    real colvector w, nu, ix
    real rowvector t
    real scalar g, G, o, d, F, u, jk, D

    G  = length(sts)
    w  = 1 :/ diagonal(dwlsmv_omega(sts))
    d  = cols(Delta1) - cols(Delta0)
    if (rows(Delta1) != rows(w) | rows(Delta0) != rows(w)) {
        _error("dwlsmv_cl_diff: the Jacobians and Stage 1 are not conformable")
    }
    if (cols(Delta0) < 1 | d < 1) {
        _error("dwlsmv_cl_diff: need 1 <= q0 < q1")
    }
    if (missing(Delta1) | missing(Delta0) | missing(Td)) {
        _error("dwlsmv_cl_diff: a Jacobian or Td is missing")
    }
    Op = dwlsmv_omega(sts)
    Om = dwlsmv_omega(sts, 2)
    P1 = quadcross(Delta1, w, Delta1)
    Pi = cholinv(P1)
    h  = quadcross(pinv(Delta1)', Delta0)
    K  = cholinv(quadcross(h, quadcross(P1, h)))
    if (missing(Pi) | missing(K)) {
        _error("dwlsmv_cl_diff: P1 or h' P1 h is not positive definite")
    }
    E1 = Pi - quadcross(h', quadcross(K, h'))
    X  = w :* Delta1
    R  = J(G + 1, 2, 0)
    As = J(cols(Delta1), cols(Delta1), 0)
    nu = J(G, 1, .)
    o  = 0
    for (g = 1; g <= G; g++) {
        D  = sts[g].map.D
        ix = (o + 1)::(o + D)
        jk = (rows(sts[g].sdel) > 0)
        A  = quadcross(X[ix, .], quadcross(Om[ix, ix], X[ix, .]))
        M  = quadcross(E1, A)
        R[g, 1] = quadsum(diagonal(M))
        R[g, 2] = quadsum(M :* M')
        nu[g]   = rows(sts[g].nclus) - 1
        if (jk) {
            // the same trace at the person level: the design effect of this group's part
            u     = quadsum(diagonal(quadcross(E1, quadcross(X[ix, .], quadcross(Op[ix, ix], X[ix, .])))))
            nu[g] = .
            if (u > 0) {
                nu[g] = dwlsmv_cl_nu(sts[g].nclus, R[g, 1] / u)
            }
        }
        As = As + A
        o  = o + D
    }
    M = quadcross(E1, As)
    R[G + 1, .] = (quadsum(R[|1, 1 \ G, 1|]), quadsum(M :* M'))
    for (g = 1; g <= G; g++) {
        if (R[g, 1] <= 1e-12 * R[G + 1, 1]) {
            nu[g] = .
        }
    }
    t = dwlsmv_cl_trace(R, nu, d)
    F = Td / R[G + 1, 1]
    return((F, t[2], t[3], Ftail(t[2], t[3], max((F, 0))), min(nu), R[G + 1, .], t[1]))
}

end
