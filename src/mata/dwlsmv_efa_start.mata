*! dwlsmv -- the start of the efa() blocks (dwlsmv_efa_start)
*!
*! Spec 4.8, "The start of an efa() block" (0.10.0; owner, 2026-12-24 and 2026-12-25); derivation
*! @sec-efa-start; evidence E-128.
*! Written and executed under StataMP 18 on 2026-12-24 (D14e): tests/unit/test_efa_start.do.
*!
*!     real scalar dwlsmv_efa_start(struct dwlsmv_stage1 scalar st, struct dwlsmv_parmap scalar par,
*!                                  string scalar canon, string scalar efalist, real colvector start)
*!
*! Called by dwlsmv_m11_estimate() after dwls_identify() has returned and before the fit. canon is the
*! echelon canonical text dwls_identify() read (dwlsmv_m11_efa_canon()), efalist the block list
*! ("F1 F2 | F3 F4"). Changes par.value for the blocks' FREE loadings and nothing else: everything
*! outside keeps what Module 3 left there (theta2's shifted values for any block of two or more
*! factors, ST5(b)). The start is not written into the canonical text, which would change those.
*!
*! A block's columns are in the FACTOR LINE's order, whatever the order in efa(): the echelon zeros
*! follow the factor line. (The study's es_start() took efa()'s order, which puts a zero on an anchor
*! under efa(F2 F1); the study's blocks were all listed in the factor line's order.)
*!
*! The rank check is made at dwlsmv_fit_start(st, par), the function dwlsmv_fit_uls() starts the optimizer
*! from, so the check and the fit cannot use different starts: Module 7's start for the paths of a
*! one-item outside factor (dwlsmv_hof_start()) is included (owner, 2026-12-24).
*!
*! Returns 0; 1 when the start cannot be computed (a missing value, or a failed eigenvalue, inverse or
*! QR step); 2 when Delta is rank deficient at it (dwlsmv_numrank()'s criterion). No message and no
*! abort for either: the caller owns them. par is meaningless after 1 or 2. start is filled with the
*! vector the rank was checked at (0 x 1 after status 1 from a block).
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

real scalar dwlsmv_efa_start(struct dwlsmv_stage1 scalar st, struct dwlsmv_parmap scalar par,
                             string scalar canon, string scalar efalist, real colvector start)
{
    string rowvector fac, blk, nm
    real matrix R, F, L, D, V
    real colvector it, sv
    real rowvector fc
    real scalar i, j, k, b, m

    start = J(0, 1, .)
    fac   = tokens(substr(tokens(canon, ";")[1], 8, .))
    blk   = tokens(efalist, "|")
    blk   = select(blk, blk :!= "|")

    // Stage 1's correlations, all items, with a unit diagonal
    R = I(st.map.p)
    for (i = 1; i <= st.map.D; i++) {
        if (st.map.stat_type[i] == 2) {
            R[st.map.var_i[i], st.map.var_j[i]] = st.s[i]
            R[st.map.var_j[i], st.map.var_i[i]] = st.s[i]
        }
    }
    // F[item, factor]: the table row of a free loading, 0 when there is none
    F = J(st.map.p, cols(fac), 0)
    for (i = 1; i <= par.nall; i++) {
        if (par.ptype[i] == 1 & par.free[i]) {
            F[par.row[i], par.col[i]] = i
        }
    }

    for (b = 1; b <= cols(blk); b++) {
        nm = tokens(blk[b])
        fc = J(1, 0, .)
        for (j = 1; j <= cols(fac); j++) {
            if (anyof(nm, fac[j])) {
                fc = fc, j
            }
        }
        m  = cols(fc)
        // the block's items: a free loading on the block, shared items included, in the ind line's order
        it = J(0, 1, .)
        for (i = 1; i <= st.map.p; i++) {
            if (m > 0) {
                if (any(F[i, fc] :> 0)) {
                    it = it \ i
                }
            }
        }
        k = rows(it)
        if (m == 0 | m != cols(nm) | k < m) {
            _error("dwlsmv_efa_start: the block list does not match the canonical text")
        }
        for (i = 1; i <= k; i++) {
            for (j = 1; j <= m; j++) {
                if ((F[it[i], fc[j]] > 0) != (j <= i)) {
                    _error("dwlsmv_efa_start: a block's free loadings are not in echelon form")
                }
            }
        }
        L = dwlsmv_efa_ech(dwlsmv_efa_pf(R[it, it], m))
        if (missing(L)) {
            return(1)
        }
        for (i = 1; i <= k; i++) {
            for (j = 1; j <= min((i, m)); j++) {
                par.value[F[it[i], fc[j]]] = L[i, j]
            }
        }
    }

    start = dwlsmv_fit_start(st, par)
    D     = dwls_delta(start, par, st.map)
    if (missing(D)) {
        return(1)
    }
    sv = J(0, 1, .)
    V  = J(0, 0, .)
    if (dwlsmv_numrank(D, sv, V) < par.npar) {
        return(2)
    }
    return(0)
}

end
