*! dwlsmv -- efacompare's r(R) and r(Rstatus) from one converged fit (Module 12, efacompare)
*!
*! Written by the main session 2026-12-22 (D14b; owner decisions of 2026-12-22,
*! E-129, Design choices 2 and 3).
*!
*!     void dwlsmv_efacompare_r(string scalar rname, string scalar sname)
*!
*! Reads the active e(Lambda_b1), e(Phi_b1), e(Resid), e(Nresid), e(bound) and e(indicators) of a
*! converged one-block efa() fit and writes two p x p Stata matrices, rows and columns named by the
*! indicators:
*!   rname  the polychoric correlations the fit is based on: Lambda Phi Lambda' + e(Resid) off the
*!          diagonal (e(Resid) is r - rho(theta-hat), and rho = Lambda Phi Lambda' for any rotation),
*!          exactly 1 on it, exactly symmetric. It does not depend on m
*!   sname  0 ordinary, 1 one-empty-cell repair, 2 held at the bound (keepbound); diagonal 0
*! e(Nresid) is missing for both special kinds (O1, O2). e(bound) tells them apart: it is 1 x P, its
*! columns found by the stripe varA:varB, never by position. A missing or mis-sized matrix, a
*! different item order, or a pair not in e(bound) is an internal error, rc 3498.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

void dwlsmv_efacompare_r(string scalar rname, string scalar sname)
{
    real matrix L, F, E, Z, B, R, S
    string rowvector ind
    string matrix bs, stp
    real colvector at
    real scalar p, i, j

    L   = st_matrix("e(Lambda_b1)")
    F   = st_matrix("e(Phi_b1)")
    E   = st_matrix("e(Resid)")
    Z   = st_matrix("e(Nresid)")
    B   = st_matrix("e(bound)")
    bs  = st_matrixcolstripe("e(bound)")
    ind = tokens(st_global("e(indicators)"))
    p   = cols(ind)
    if (rows(E) != p | cols(E) != p | rows(Z) != p | cols(Z) != p) {
        errprintf("efacompare: internal error: e(Resid) or e(Nresid) is not %g x %g.\n", p, p)
        _error("efacompare: internal error, residual matrices")
    }
    if (rows(L) != p | rows(F) != cols(L) | cols(F) != cols(L)) {
        errprintf("efacompare: internal error: e(Lambda_b1) or e(Phi_b1) does not fit %g items.\n", p)
        _error("efacompare: internal error, loading matrices")
    }
    if (st_matrixrowstripe("e(Lambda_b1)")[., 2] != ind' | st_matrixrowstripe("e(Resid)")[., 2] != ind') {
        errprintf("efacompare: internal error: the items are not in e(indicators) order.\n")
        _error("efacompare: internal error, item order")
    }
    R = L * F * L' + E
    S = J(p, p, 0)
    for (i = 1; i <= p; i++) {
        R[i, i] = 1
        for (j = i + 1; j <= p; j++) {
            R[i, j] = R[j, i]
            at = selectindex((bs[., 1] :== ind[i]) :& (bs[., 2] :== ind[j]))
            if (length(at) != 1) {
                errprintf("efacompare: internal error: pair %s, %s is not in e(bound).\n", ind[i], ind[j])
                _error("efacompare: internal error, e(bound)")
            }
            if (B[1, at[1]] == 1) {
                S[i, j] = 2
            }
            else if (missing(Z[j, i])) {
                S[i, j] = 1
            }
            S[j, i] = S[i, j]
        }
    }
    stp = (J(p, 1, ""), ind')
    st_matrix(rname, R)
    st_matrixrowstripe(rname, stp)
    st_matrixcolstripe(rname, stp)
    st_matrix(sname, S)
    st_matrixrowstripe(sname, stp)
    st_matrixcolstripe(sname, stp)
}

end
