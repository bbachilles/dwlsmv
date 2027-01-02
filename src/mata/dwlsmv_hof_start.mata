*! dwlsmv -- Module 7: the optimizer's start for the paths of a one-item outside factor
*!
*! Written for 0.11.0 and executed under StataMP 18 on 2026-12-29 (test_fit_hof_start.do).
*!
*! Spec Module 7, "Start of a one-item outside factor's paths, from the data" (owner, 2026-12-28); derivation
*! spec/derivations/hof-start-sign.qmd (HS1-HS8); evidence E-135. It replaces the
*! fixed 0.7 used through 0.10.0 (owner, 2026-11-20, option A-R; @sec-so-hof, Result SO7).
*!
*!     real scalar dwlsmv_hof_start(struct dwlsmv_stage1 vector sts, struct dwlsmv_parmap scalar par,
*!                                  real colvector start)
*!
*! THE PROBLEM. A factor G measured by ONE item y0, with two or more free paths out (G -> F_k), has a ridge at
*! infinity: with c_k = b_k psi_GG held fixed and |psi_GG| -> infinity, every implied correlation tends to a
*! finite limit. Module 3's start (every b at 0, or within .05 of it) points along it. A fixed +0.7 avoids it
*! only when the paths have the signs the data ask for; those depend on how y0 is coded (HS4).
*!
*! THE RULE. In each group, for each factor of the shape in dwlsmv_hof_shape(), each free outgoing beta starts
*! at 0.7 with the sign of c_k, the covariance of y0 with F_k that dwlsmv_hof_c() reads off Stage 1's
*! correlations. The sign is used however small c_k is; an exact 0 (or a missing value) gives +0.7.
*!   Two such factors that share two or more of the factors they predict are NOT covered (owner, 2026-12-28):
*!   0.7 when psi is free, Module 3's start otherwise, as in 0.10.0.
*!   A beta tied over groups is one theta element: it takes the sign of the N-weighted sum of its c_k.
*! With a 0/1 covariate, Stage 1's correlations are the residual ones, and nothing else changes.
*!
*! start is modified in place; the return value is the number of beta rows whose start this rule set.
*!
*! WHAT IT DOES NOT TOUCH. par.value, and so Module 3's rank check, which has already run. The rank check of an
*! efa() block's start (dwlsmv_efa_start()) does see the result, since it is made at the vector
*! dwlsmv_fit_start() returns; the block's loadings in par.value are then its factor solution's, which is what
*! dwlsmv_hof_c() reads.
*!
*! Load order: dwlsmv_types. Calls dwlsmv_numrank().
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

// Factor f in group g: (kind, y0). kind 0: not a one-item factor with two or more free paths out. kind 1: psi_ff
// free. kind 2: psi_ff fixed and the item's loading free (metric(unitvariance)). With both fixed (a known
// reliability) kind is 0. y0 is the item, 0 when kind is 0.
real rowvector dwlsmv_hof_shape(struct dwlsmv_parmap scalar par, real scalar g, real scalar f)
{
    real scalar i, nlam, nb, psifree, lamfree, y0

    nlam = nb = psifree = lamfree = y0 = 0
    for (i = 1; i <= par.nall; i++) {
        if (par.grp[i] == g) {
            if (par.ptype[i] == 1 & par.col[i] == f) {
                nlam++
                y0      = par.row[i]
                lamfree = par.free[i]
            }
            if (par.ptype[i] == 3 & par.col[i] == f & par.free[i]) {
                nb++
            }
            if (par.ptype[i] == 2 & par.row[i] == f & par.col[i] == f) {
                psifree = par.free[i]
            }
        }
    }
    if (nlam != 1 | nb < 2) {
        return((0, 0))
    }
    if (psifree) {
        return((1, y0))
    }
    if (lamfree) {
        return((2, y0))
    }
    return((0, 0))
}

// c_k, nf x 1: the least-squares regression, without a constant, of y0's Stage 1 correlations with the other
// items on those items' start loadings, one column per other factor with items; the column sums sum_i lambda_ik
// r_0i when the columns are linearly dependent; times the sign of y0's loading on f. 0 for a factor without
// items, and for f itself.
real colvector dwlsmv_hof_c(struct dwlsmv_stage1 scalar st, struct dwlsmv_parmap scalar par,
                            real scalar g, real scalar f, real scalar y0, real scalar nf)
{
    real matrix R, L, fr, X, V
    real colvector c, b, r, sv, it
    real rowvector has, ks
    real scalar i, k, m, p, lam0

    p = st.map.p
    R = I(p)
    for (i = 1; i <= st.map.D; i++) {
        if (st.map.stat_type[i] == 2) {
            R[st.map.var_i[i], st.map.var_j[i]] = st.s[i]
            R[st.map.var_j[i], st.map.var_i[i]] = st.s[i]
        }
    }

    // the start loadings; the items that enter: not y0, and none whose residual covariance with y0 is free
    L   = J(p, nf, 0)
    fr  = J(p, nf, 0)
    has = J(1, nf, 0)
    it  = J(p, 1, 1)
    it[y0] = 0
    for (i = 1; i <= par.nall; i++) {
        if (par.grp[i] == g) {
            if (par.ptype[i] == 1) {
                L[par.row[i], par.col[i]]  = par.value[i]
                fr[par.row[i], par.col[i]] = par.free[i]
                if (par.free[i] | par.value[i] != 0) {
                    has[par.col[i]] = 1
                }
            }
            if (par.ptype[i] == 10 & par.free[i]) {
                if (par.row[i] == y0) {
                    it[par.col[i]] = 0
                }
                if (par.col[i] == y0) {
                    it[par.row[i]] = 0
                }
            }
        }
    }
    lam0   = L[y0, f]
    has[f] = 0

    // a factor with a fixed nonzero loading (its first, on item m): for this regression only, a free loading
    // takes the sign of its item's correlation with m times the sign of m's loading
    for (k = 1; k <= nf; k++) {
        m = 0
        for (i = p; i >= 1; i--) {
            if (!fr[i, k] & L[i, k] != 0) {
                m = i
            }
        }
        if (m > 0) {
            for (i = 1; i <= p; i++) {
                if (fr[i, k]) {
                    L[i, k] = abs(L[i, k]) * (R[i, m] < 0 ? -1 : 1) * (L[m, k] < 0 ? -1 : 1)
                }
            }
        }
    }

    c  = J(nf, 1, 0)
    ks = J(1, 0, .)
    for (k = 1; k <= nf; k++) {
        if (has[k]) {
            ks = ks, k
        }
    }
    if (cols(ks) == 0 | sum(it) == 0) {
        return(c)
    }
    it = selectindex(it)
    X  = L[it, ks]
    r  = R[it, y0]
    sv = J(0, 1, .)
    V  = J(0, 0, .)
    m  = 0
    // svd() needs at least as many rows as columns; fewer rows are dependent columns anyway
    if (rows(X) >= cols(X)) {
        m = dwlsmv_numrank(X, sv, V)
    }
    if (m < cols(X)) {
        b = quadcross(X, r)
    }
    else {
        b = qrsolve(X, r)
    }
    for (k = 1; k <= cols(ks); k++) {
        c[ks[k]] = b[k] * (lam0 < 0 ? -1 : 1)
    }
    return(c)
}

real scalar dwlsmv_hof_start(struct dwlsmv_stage1 vector sts, struct dwlsmv_parmap scalar par,
                             real colvector start)
{
    real matrix shape, child
    real colvector acc, how, c
    real scalar ng, nf, g, f, h, i, j, nchg, shared

    ng = max(par.grp)
    if (length(sts) != ng) {
        _error("dwlsmv_hof_start: one Stage 1 result per group is needed")
    }
    nf = 0
    for (i = 1; i <= par.nall; i++) {
        if (par.ptype[i] == 1) {
            nf = max((nf, par.col[i]))
        }
        if (par.ptype[i] == 2 | par.ptype[i] == 3) {
            nf = max((nf, par.row[i], par.col[i]))
        }
    }

    // per theta element: how = 2 signed, 1 plain 0.7, 0 untouched; acc = the N-weighted sum of c_k
    acc  = J(par.npar, 1, 0)
    how  = J(par.npar, 1, 0)
    nchg = 0
    for (g = 1; g <= ng; g++) {
        shape = J(nf, 2, 0)
        child = J(nf, nf, 0)
        for (f = 1; f <= nf; f++) {
            shape[f, .] = dwlsmv_hof_shape(par, g, f)
        }
        for (i = 1; i <= par.nall; i++) {
            if (par.grp[i] == g & par.ptype[i] == 3 & par.free[i]) {
                child[par.row[i], par.col[i]] = 1
            }
        }
        for (f = 1; f <= nf; f++) {
            if (shape[f, 1] == 0) {
                continue
            }
            shared = 0
            for (h = 1; h <= nf; h++) {
                if (h != f & shape[h, 1] > 0) {
                    if (sum(child[., f] :* child[., h]) >= 2) {
                        shared = 1
                    }
                }
            }
            if (shared & shape[f, 1] == 2) {
                continue
            }
            c = J(nf, 1, 0)
            if (!shared) {
                c = dwlsmv_hof_c(sts[g], par, g, f, shape[f, 2], nf)
            }
            for (i = 1; i <= par.nall; i++) {
                if (par.grp[i] == g & par.ptype[i] == 3 & par.col[i] == f & par.free[i]) {
                    j      = par.fidx[i]
                    how[j] = max((how[j], (shared ? 1 : 2)))
                    acc[j] = acc[j] + sts[g].N * c[par.row[i]]
                    nchg++
                }
            }
        }
    }
    for (j = 1; j <= par.npar; j++) {
        if (how[j] > 0) {
            start[j] = 0.7 * (acc[j] < 0 ? -1 : 1)
        }
    }
    return(nchg)
}

end
