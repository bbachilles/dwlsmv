*! dwlsmv -- clustered data: the effective number of clusters (derivation CL15, CL18)
*!
*! Executed under StataMP 18 on 2026-12-30: test_cluster.do, test_cluster_ref.do
*!
*!     real scalar    dwlsmv_cl_nu(real colvector n, real scalar delta)
*!     real scalar    dwlsmv_cl_nur(real colvector n, real scalar r)
*!     real scalar    dwlsmv_cl_effn(struct dwlsmv_stage1 vector sts)
*!     real scalar    dwlsmv_cl_kappa(struct dwlsmv_stage1 scalar st)
*!     real rowvector dwlsmv_cl_nupar(real matrix v, real matrix u, struct dwlsmv_stage1 vector sts)
*!     real matrix    dwlsmv_cl_vparts(real matrix Delta, struct dwlsmv_stage1 vector sts, real scalar which)
*!
*! n: cluster sizes of one group. delta: a design effect, variance with clustering over variance without.
*!
*!     r  = min(1, max(0, (delta - 1) N / sum n(n-1))), 0 when every cluster has one person
*!     h  = n (1 + (n - 1) r),  nu = Tr(B)^2 / Tr(B^2),  B = C'C,  C = (I - p 1') diag(sqrt(h)),  p = n/N
*!
*! CC' = diag(h) - p h' - h p' + (sum h) p p' has the same two traces as B, so only sums over clusters are needed.
*! The largest cluster's row is taken from the others, since the rows sum to zero: no cancellation when it dominates.
*! Equal sizes give J - 1.
*!
*! dwlsmv_cl_nur() takes r itself. dwlsmv_cl_effn() is the effective number from sizes alone: nu at r = 1, plus
*! 1, the smallest over the groups. It decides on the jackknife and on the warning (CS-6, CS-7).
*! dwlsmv_cl_nupar(): v and u are G x q, each group's part of q variances with clustering and at the person
*! level. delta is v/u, divided by kappa only when Gamma_C is the clustered matrix. Groups are combined by
*! Satterthwaite's rule; a group whose share of the variance is at most 1e-12 is left out; a quantity without
*! variance is fixed and gets a missing nu.
*! dwlsmv_cl_vparts(): those parts for the free parameters, on ACOV's scale, which = 0, 1 or 2 as in dwlsmv_omega().
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

real scalar dwlsmv_cl_nu(real colvector n, real scalar delta)
{
    real scalar d

    if (missing(delta)) {
        _error("dwlsmv_cl_nu: the design effect is missing")
    }
    d = quadsum(n :* (n :- 1))
    if (d == 0) {
        return(dwlsmv_cl_nur(n, 0))
    }
    return(dwlsmv_cl_nur(n, (delta - 1) * quadsum(n) / d))
}

real scalar dwlsmv_cl_nur(real colvector n, real scalar r)
{
    real colvector h, p, a, ix
    real scalar i, S, H, P, pp, ph, hh, s, b1, b2

    if (rows(n) < 2 | missing(n) | missing(r)) {
        _error("dwlsmv_cl_nur: need two or more cluster sizes and r")
    }
    if (min(n) < 1) {
        _error("dwlsmv_cl_nur: a cluster size is below 1")
    }
    h  = n :* (1 :+ (n :- 1) :* min((1, max((0, r)))))
    p  = n :/ quadsum(n)
    S  = quadsum(h)
    // the rows of CC' sum to zero, so the largest cluster's row is minus the sum of the others. Without this,
    // one dominating cluster (5000, 5, 5) loses eleven digits
    i  = selectindex(n :== max(n))[1]
    ix = selectindex((1::rows(n)) :!= i)
    h  = h[ix]
    p  = p[ix]
    H  = quadsum(h)
    P  = quadsum(p)
    pp = quadcross(p, p)
    ph = quadcross(p, h)
    hh = quadcross(h, h)
    a  = h :- p :* H :- h :* P :+ (S * P) :* p
    s  = quadsum(a)
    b1 = H - 2 * ph + S * pp + s
    b2 = hh + 2 * quadsum(h :* (S :* p :^ 2 - 2 :* p :* h)) + 2 * (pp * hh + ph^2) +
         S^2 * pp^2 - 4 * S * pp * ph + 2 * quadcross(a, a) + s^2
    return(b1^2 / b2)
}

real scalar dwlsmv_cl_effn(struct dwlsmv_stage1 vector sts)
{
    real scalar g, m

    m = .
    for (g = 1; g <= length(sts); g++) {
        m = min((m, dwlsmv_cl_nur(sts[g].nclus, 1) + 1))
    }
    return(m)
}

real scalar dwlsmv_cl_kappa(struct dwlsmv_stage1 scalar st)
{
    real scalar J

    J = rows(st.nclus)
    return(J / (J - 1) * (st.N - 1) / st.N)
}

real rowvector dwlsmv_cl_nupar(real matrix v, real matrix u, struct dwlsmv_stage1 vector sts)
{
    real rowvector nu
    real scalar G, g, k, s, d, kap

    G = length(sts)
    if (rows(v) != G | rows(u) != G | cols(v) != cols(u) | missing(v) | missing(u)) {
        _error("dwlsmv_cl_nupar: the variance parts are not G x q, or missing")
    }
    nu = J(1, cols(v), .)
    for (k = 1; k <= cols(v); k++) {
        s = quadsum(v[., k])
        if (s <= 0) {
            continue
        }
        d = 0
        for (g = 1; g <= G; g++) {
            if (v[g, k] <= 1e-12 * s) {
                continue
            }
            kap = (rows(sts[g].sdel) ? 1 : dwlsmv_cl_kappa(sts[g]))
            d   = d + v[g, k]^2 / dwlsmv_cl_nu(sts[g].nclus, v[g, k] / u[g, k] / kap)
        }
        nu[k] = s^2 / d
    }
    return(nu)
}

real matrix dwlsmv_cl_vparts(real matrix Delta, struct dwlsmv_stage1 vector sts, real scalar which)
{
    real matrix Om, At, Bi, X, v
    real colvector w, ix
    real scalar g, k, o

    w  = 1 :/ diagonal(dwlsmv_omega(sts))
    Om = dwlsmv_omega(sts, which)
    Bi = cholinv(quadcross(Delta, w, Delta))
    if (missing(Bi)) {
        _error("dwlsmv_cl_vparts: Delta' W_D Delta is not positive definite")
    }
    At = quadcross((w :* Delta)', Bi)
    v  = J(length(sts), cols(Delta), 0)
    o  = 0
    for (g = 1; g <= length(sts); g++) {
        ix = (o + 1)::(o + sts[g].map.D)
        X  = At[ix, .] :* quadcross(Om[ix, ix], At[ix, .])
        for (k = 1; k <= cols(Delta); k++) {
            v[g, k] = quadsum(X[., k])
        }
        o  = o + sts[g].map.D
    }
    return(v)
}

end
