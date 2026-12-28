*! dwlsmv -- Module 11: the total-factor matrix of a predicted efa() block (release D, session D13c)
*!
*! Executed under StataMP 18 on 2026-12-21: tests/unit/test_esem_mb_pred_post.do.
*!
*!     void dwlsmv_m11_efa_total(string scalar bn, string scalar canon, string scalar blocks,
*!                               string scalar roles, string scalar phistem, string scalar psistem)
*!
*! The rotation returns phistem<k> = Psi_kk for every block: for a predicted block that is the DISTURBANCE
*! correlation matrix, which its rotation normalizes and which dwlsmv_m11_efa_se_mb() reads. This routine runs
*! after both, just before posting. For every block k whose role is "predicted" it creates psistem<k>, that
*! matrix unchanged (e(Psi_bk)), and REPLACES phistem<k> by the block's part of
*!
*!     Phi = (I - B)^-1 Psi (I - B)^-T
*!
*! at the rotated table bn (e(Phi_bk), the derived total-factor matrix: spec Module 12, Release D, Names;
*! derivation ES-MB5(b), ES-MB6(e)). An exogenous block has Phi_kk = Psi_kk and its matrix is not touched.
*!
*! bn holds every row of the table but the block factors' variances (fixed at 1, not posted): those enter as
*! 1 here, the disturbance variance of a predicted factor. Every other factor must have its variance in bn.
*! The model is recursive (spec 4.8), so (I - B)^-1 is the finite series I + B + ... , as in dwlsmv_m11_std().
*! roles: one word per block, exogenous or predicted.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

void dwlsmv_m11_efa_total(string scalar bn, string scalar canon, string scalar blocks,
                          string scalar roles, string scalar phistem, string scalar psistem)
{
    string rowvector lines, fac, blk, role, lab
    string matrix stp, pe
    real rowvector b, ix
    real matrix B, Psi, A, Bk, Phi, P
    real scalar i, j, k, r, c, nf, K
    string scalar pn, qn

    blk  = dwlsmv_m11_efa_blocklist(blocks)
    K    = cols(blk)
    role = tokens(roles)
    if (cols(role) != K) {
        _error(3498, "dwlsmv: internal error, the block roles do not match the blocks")
    }
    lines = tokens(canon, ";")
    fac   = tokens(substr(lines[1], 8, .))
    nf    = cols(fac)
    b     = st_matrix(bn)
    stp   = st_matrixcolstripe(bn)

    // a variance starts at missing, so one that the table does not give is found below
    B   = J(nf, nf, 0)
    Psi = J(nf, nf, 0)
    for (j = 1; j <= nf; j++) {
        Psi[j, j] = .
    }
    for (k = 1; k <= K; k++) {
        lab = tokens(blk[k])
        for (j = 1; j <= cols(lab); j++) {
            r = dwlsmv_m11_efa_pos(fac, lab[j])
            if (r == 0) {
                _error(3498, "dwlsmv: internal error, a block factor is not in the factor line")
            }
            Psi[r, r] = 1
        }
    }
    for (i = 1; i <= cols(b); i++) {
        if (stp[i, 1] == "/") {
            pe = dwlsmv_m11_efa_psiends(stp[i, 2])
            r  = dwlsmv_m11_efa_pos(fac, pe[1, 1])
            c  = dwlsmv_m11_efa_pos(fac, pe[1, 2])
            if (r > 0 & c > 0) {
                Psi[r, c] = b[i]
                Psi[c, r] = b[i]
            }
        }
        else {
            r = dwlsmv_m11_efa_pos(fac, stp[i, 1])
            c = dwlsmv_m11_efa_pos(fac, stp[i, 2])
            if (r > 0 & c > 0) {
                B[r, c] = b[i]
            }
        }
    }
    if (missing(Psi) | missing(B)) {
        _error(3498, "dwlsmv: internal error, a factor variance is not in the rotated table")
    }

    A  = I(nf)
    Bk = I(nf)
    for (k = 1; k < nf; k++) {
        Bk = Bk * B
        A  = A + Bk
    }
    if (any(Bk * B)) {
        _error(3498, "dwlsmv: internal error, B is not nilpotent")
    }
    Phi = A * Psi * A'
    Phi = (Phi + Phi') / 2

    for (k = 1; k <= K; k++) {
        if (role[k] == "exogenous") {
            continue
        }
        if (role[k] != "predicted") {
            _error(3498, "dwlsmv: internal error, an unknown block role")
        }
        pn  = phistem + strofreal(k)
        qn  = psistem + strofreal(k)
        lab = tokens(blk[k])
        ix  = J(1, cols(lab), 0)
        for (j = 1; j <= cols(lab); j++) {
            ix[j] = dwlsmv_m11_efa_pos(fac, lab[j])
        }
        P   = st_matrix(pn)
        pe  = st_matrixcolstripe(pn)
        if (rows(P) != cols(lab)) {
            _error(3498, "dwlsmv: internal error, a block's correlation matrix has the wrong size")
        }
        st_matrix(qn, P)
        st_matrixrowstripe(qn, pe)
        st_matrixcolstripe(qn, pe)
        st_matrix(pn, Phi[ix, ix])
        st_matrixrowstripe(pn, pe)
        st_matrixcolstripe(pn, pe)
    }
}

end
