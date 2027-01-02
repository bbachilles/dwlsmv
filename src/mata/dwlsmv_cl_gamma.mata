*! dwlsmv -- clustered data: the clustered Gamma from psi and the cluster codes (spec Module 12, Clustered data)
*!
*! Executed under StataMP 18 on 2026-12-30: test_cluster.do, test_cluster_ref.do
*!
*!     real matrix dwlsmv_cl_gamma(real matrix Psi, real colvector cl, real colvector psibar)
*!
*! Psi is N x D, cl holds the codes 1..J (every code used), psibar is Stage 1's D x 1 mean of psi.
*! Derivation @sec CL2 to CL4:
*!
*!     Gamma_C = (kappa/N) sum_c (Psi_c - n_c psibar)(Psi_c - n_c psibar)' + psibar psibar'
*!     kappa   = J/(J - 1) (N - 1)/N
*!
*! With one person per cluster kappa is 1 and Gamma_C is Gamma. It is never the source of the weights W_D: those
*! come from the person-level Gamma (CL6's trap).
*!
*!     real matrix dwlsmv_cl_gammaj(struct dwlsmv_stage1 scalar st)
*!
*! Gamma_J from the deleted estimates st.sdel (CL17), formed when needed and never stored; psibar psibar' is the
*! same term as above (CS-8).
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

real matrix dwlsmv_cl_gamma(real matrix Psi, real colvector cl, real colvector psibar)
{
    real matrix S, X
    real colvector o
    real scalar N, nJ, c, i, a

    N = rows(Psi)
    if (rows(cl) != N | rows(psibar) != cols(Psi)) {
        _error("dwlsmv_cl_gamma: Psi, the cluster codes and psibar are not conformable")
    }
    nJ = max(cl)
    if (missing(cl) | min(cl) < 1 | nJ < 2 | rows(uniqrows(cl)) != nJ) {
        _error("dwlsmv_cl_gamma: the cluster codes must be 1..J, all used, with J >= 2")
    }
    // the row number breaks ties, so the order within a cluster is fixed
    o = order((cl, (1::N)), (1, 2))
    S = J(nJ, cols(Psi), 0)
    a = 1
    for (c = 1; c <= nJ; c++) {
        i = a
        while (i < N) {
            if (cl[o[i + 1]] != c) {
                break
            }
            i++
        }
        X       = Psi[o[|a \ i|], .]
        S[c, .] = quadcolsum(X) - (i - a + 1) :* psibar'
        a       = i + 1
    }
    return((nJ / (nJ - 1) * (N - 1) / N / N) :* quadcross(S, S) + psibar * psibar')
}

real matrix dwlsmv_cl_gammaj(struct dwlsmv_stage1 scalar st)
{
    real matrix Z
    real scalar nJ

    nJ = rows(st.sdel)
    if (nJ < 2 | cols(st.sdel) != rows(st.psibar)) {
        _error("dwlsmv_cl_gammaj: the deleted estimates do not match Stage 1")
    }
    Z = st.sdel :- quadcolsum(st.sdel) :/ nJ
    return((st.N * (nJ - 1) / nJ) :* quadcross(Z, Z) + st.psibar * st.psibar')
}

end
