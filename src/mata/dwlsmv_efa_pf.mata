*! dwlsmv -- the start of an efa() block, part 1: one principal-factor pass (dwlsmv_efa_pf)
*!
*! Spec 4.8, "The start of an efa() block", steps 1 (h) and 2; derivation @sec-efa-start (ST2, ST6).
*! Written and executed under StataMP 18 on 2026-12-24 (D14e): tests/unit/test_efa_start.do.
*!
*!     real matrix dwlsmv_efa_pf(real matrix R, real scalar m)
*!
*! R: k x k correlations of the block's items. h: the squared multiple correlations 1 - 1/(R^-1)_jj, or
*! each item's largest absolute correlation when R's smallest eigenvalue is at most 1e-8. Returns the
*! m leading eigenvectors of R with diagonal h, each times the root of its eigenvalue, an eigenvalue
*! below .01 raised to .01: k x m, unrotated, with the signs the eigenvectors came with.
*! A step that fails gives a k x m matrix of missing values, never an abort: the caller,
*! dwlsmv_efa_start(), turns that into status 1. Missing values are looked for explicitly, since
*! rowmax((., .01)) is .01 and would hide a failed eigenvalue.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

real matrix dwlsmv_efa_pf(real matrix R, real scalar m)
{
    real matrix X, V, bad
    real rowvector ev
    real colvector h
    real scalar k

    k   = rows(R)
    bad = J(k, m, .)
    if (missing(R) | k < m) {
        return(bad)
    }
    ev = symeigenvalues(R)
    if (missing(ev)) {
        return(bad)
    }
    if (min(ev) > 1e-8) {
        // invsym() sets a row it finds dependent to 0; 1/0 is then missing, and so is h
        h = 1 :- 1 :/ diagonal(invsym(R))
    }
    else {
        h = rowmax(abs(R - diag(diagonal(R))))
    }
    if (missing(h)) {
        return(bad)
    }
    X = R - diag(diagonal(R)) + diag(h)
    V = J(0, 0, .)
    symeigensystem(X, V, ev)
    if (missing(V) | missing(ev)) {
        return(bad)
    }
    return(V[., 1..m] :* sqrt(rowmax((ev[1..m]', J(m, 1, .01))))')
}

end
