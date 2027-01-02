*! dwlsmv -- Module 12: estat reliability from the results in e() (dwlsmv_estat.ado calls it)
*!
*!   dwlsmv_rel_codes(touse, items, gvar, gvals, cn)
*!       e(codes): the distinct values of each item in the estimation sample, ascending, one row per item
*!       (per group, the group's value as row equation), padded with missing. gvar "" for one group.
*!   dwlsmv_rel_post(items, total, reverse, level, tn, sn)
*!       The scores of the fit in e(): fills the Stata matrices tn (r(table)) and sn (r(sets)) and sets
*!       these locals in the caller: rel_ns (scores), rel_ng (groups), rel_lab<i> (labels),
*!       rel_nn and rel_note<i> (notes, in the spec's order), rel_against.
*!       items, reverse: names already checked against e(indicators).
*!   dwlsmv_rel_sets(tab, b, V, ind, fac, S, nm, lab, note)
*!       The default scores: one per factor, or per efa() block, with at least two items and none shared.
*!   dwlsmv_rel_advice(xs, ind, rev)     what to do about items that run against the others
*!   dwlsmv_rel_list(s)      "a", "a and b", "a, b and c"
*!   dwlsmv_rel_ci(w, se, level [, df])     (lower, upper) on the log(1 - w) scale, lower limit not below 0;
*!       with a df the quantile is t's (after vce(cluster): e(df_r))
*!
*! The table tab has dwlsmv_m11_ptab_g()'s kinds for any number of groups, plus 7 beta and 8 rescov,
*! which only one group can have.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

void dwlsmv_rel_codes(string scalar touse, string scalar items, string scalar gvar, string scalar gvals,
                      string scalar cn)
{
    string rowvector ind, gv
    string matrix rs
    real matrix X, out
    real colvector g, u
    real scalar i, j, G, r, m
    pointer(real colvector) rowvector U

    ind = tokens(items)
    gv  = (gvar == "" ? "" : tokens(gvals))
    G   = cols(gv)
    X   = st_data(., ind, touse)
    if (gvar != "") {
        g = st_data(., gvar, touse)
    }
    U = J(1, G * cols(ind), NULL)
    m = 0
    for (i = 1; i <= G; i++) {
        for (j = 1; j <= cols(ind); j++) {
            u = uniqrows(gvar == "" ? X[., j] : select(X[., j], g :== strtoreal(gv[i])))
            U[(i - 1) * cols(ind) + j] = &(u :+ 0)
            m = max((m, rows(u)))
        }
    }
    out = J(cols(U), m, .)
    rs  = J(cols(U), 2, "")
    for (r = 1; r <= cols(U); r++) {
        u = *U[r]
        out[|r, 1 \ r, rows(u)|] = u'
        i = floor((r - 1) / cols(ind)) + 1
        rs[r, 1] = gv[i]
        rs[r, 2] = ind[r - (i - 1) * cols(ind)]
    }
    st_matrix(cn, out)
    st_matrixrowstripe(cn, rs)
    st_matrixcolstripe(cn, (J(m, 1, ""), ("c" :+ strofreal(1::m))))
}

string scalar dwlsmv_rel_list(string rowvector s)
{
    string scalar r
    real scalar i

    r = ""
    for (i = 1; i <= cols(s); i++) {
        if (i > 1) {
            r = r + (i == cols(s) ? " and " : ", ")
        }
        r = r + s[i]
    }
    return(r)
}

real rowvector dwlsmv_rel_ci(real scalar w, real scalar se, real scalar level, | real scalar df)
{
    real scalar h, lo, q

    if (missing(w) | missing(se) | w >= 1) {
        return((., .))
    }
    q  = invnormal(.5 + level / 200)
    if (args() >= 4) {
        if (df < .) {
            q = invttail(df, (100 - level) / 200)
        }
    }
    h  = q * se / (1 - w)
    lo = 1 - (1 - w) * exp(h)
    if (missing(lo) | lo < 0) {
        lo = 0
    }
    return((lo, 1 - (1 - w) * exp(-h)))
}

void dwlsmv_rel_sets(real matrix tab, real rowvector b, real matrix V, string rowvector ind,
                     string rowvector fac, real matrix S, string rowvector nm, string rowvector lab,
                     string rowvector note)
{
    real matrix U
    real rowvector unit, bad, two
    string rowvector un, ul, bf, seen, xs, fs, none
    string scalar key
    real scalar nI, i, k, f, j, K, isfree, u
    real matrix n

    nI   = cols(ind)
    note = J(1, 0, "")
    S    = J(0, nI, 0)
    nm   = lab = J(1, 0, "")

    // the units: each factor outside the blocks, in the table's order, then each block
    unit = J(1, cols(fac), 0)
    un   = ul = J(1, 0, "")
    n    = st_numscalar("e(n_efa)")
    K    = (rows(n) ? n : 0)
    for (k = 1; k <= K; k++) {
        bf = tokens(st_global("e(efa_b" + strofreal(k) + ")"))
        for (f = 1; f <= cols(fac); f++) {
            if (anyof(bf, fac[f])) {
                unit[f] = -k
            }
        }
    }
    for (f = 1; f <= cols(fac); f++) {
        if (unit[f] == 0) {
            un      = un, fac[f]
            ul      = ul, fac[f]
            unit[f] = cols(un)
        }
    }
    for (k = 1; k <= K; k++) {
        un = un, ("efa_b" + strofreal(k))
        ul = ul, ("efa(" + strtrim(st_global("e(efa_b" + strofreal(k) + ")")) + ")")
        for (f = 1; f <= cols(fac); f++) {
            if (unit[f] == -k) {
                unit[f] = cols(un)
            }
        }
    }

    // which item loads where: a loading that is free, or fixed at a value other than 0
    U = J(cols(un), nI, 0)
    for (i = 1; i <= rows(tab); i++) {
        if (tab[i, 1] == 2) {
            isfree = 0
            if (rows(V)) {
                isfree = (V[i, i] > 0)
            }
            if (b[i] != 0 | isfree) {
                U[unit[tab[i, 4]], tab[i, 3]] = 1
            }
        }
    }
    bad = J(1, cols(un), 0)
    two = colsum(U)
    seen = J(1, 0, "")
    for (j = 1; j <= nI; j++) {
        if (two[j] > 1) {
            key = invtokens(strofreal(U[., j]'))
            bad = bad :| U[., j]'
            if (!anyof(seen, key)) {
                seen = seen, key
                xs = fs = J(1, 0, "")
                for (i = j; i <= nI; i++) {
                    if (invtokens(strofreal(U[., i]')) == key) {
                        xs = xs, ind[i]
                    }
                }
                for (u = 1; u <= cols(un); u++) {
                    if (U[u, j]) {
                        fs = fs, ul[u]
                    }
                }
                note = note, (dwlsmv_rel_list(xs) + (cols(xs) == 1 ? " loads on " : " load on ") +
                    dwlsmv_rel_list(fs) + ", so no score is shown for them. Name the items of the score in items().")
            }
        }
    }
    none = J(1, 0, "")
    for (u = 1; u <= cols(un); u++) {
        if (!any(U[u, .])) {
            none = none, ul[u]
        }
        else if (!bad[u]) {
            if (sum(U[u, .]) >= 2) {
                S   = S \ U[u, .]
                nm  = nm, un[u]
                lab = lab, ul[u]
            }
        }
    }
    if (cols(none)) {
        note = note, (dwlsmv_rel_list(none) + (cols(none) == 1 ? " has no items of its own" : " have no items of their own") +
            ", so no score is shown for " + (cols(none) == 1 ? "it" : "them") +
            ". The option total or items() gives the score over the items under it.")
    }
}

// what to do about items that run against the others: reverse() for one that is not in it, and for one that
// is, to take it out (it was reversed although it already pointed the right way)
string scalar dwlsmv_rel_advice(string rowvector xs, string rowvector ind, real rowvector rev)
{
    string rowvector add, out
    string scalar w
    real scalar i

    add = out = J(1, 0, "")
    for (i = 1; i <= cols(xs); i++) {
        if (rev[dwlsmv_sg_at(xs[i], ind)]) {
            out = out, xs[i]
        }
        else {
            add = add, xs[i]
        }
    }
    w = ""
    if (cols(add)) {
        w = w + " If " + (cols(xs) == 1 ? "it was" : (cols(out) ? dwlsmv_rel_list(add) + (cols(add) == 1 ? " was" : " were") : "they were")) +
            " not recoded, add reverse(" + invtokens(add) + ")."
    }
    if (cols(out)) {
        w = w + " You named " + dwlsmv_rel_list(out) + " in reverse(); check whether " +
            (cols(out) == 1 ? "it needs" : "they need") + " reversing."
    }
    return(w)
}

// why a set has no value, in words
string scalar dwlsmv_rel_why(real scalar st, real scalar who, string rowvector ind)
{
    if (st == 1) {
        if (who < 0) {
            return("the scale factor of " + ind[-who] + " is not positive")
        }
        return("the thresholds of " + ind[who] + " are out of order")
    }
    if (st == 2) {
        return(ind[who] + " has a negative residual variance")
    }
    if (st == 3) {
        return("the factors' part of the items' covariances is impossible, for example because of a factor correlation beyond 1 or a negative factor variance")
    }
    if (st == 4) {
        return("the items' residual covariances are impossible (their matrix is not positive semidefinite)")
    }
    return("the model-implied correlations of the items are impossible (their matrix is not positive definite)")
}

void dwlsmv_rel_post(string scalar items, real scalar total, string scalar reverse, real scalar level,
                     string scalar tn, string scalar sn)
{
    real rowvector b, kind, r1, r2, I, grad, ci, rev, who, all
    real matrix V, tab, codes, S, S1, TT, T0, T, D, L, B, P, Th, C, R, A, Phi, G, GD, H, gt, Z, hv
    real colvector nu, om, al, kap, gs, q1
    string matrix stp, rs, rstab
    string rowvector ind, fac, nm, lab, note, tags, gv, xs, ys, nn, against, set2, line, rn
    string scalar gvar, w, pre
    real scalar dfr, q, nI, nf, nb, ng, i, j, k, g, s, st, wh, om1, se, m, c, bk, nbad, nval, ok, big, same, tk

    b     = st_matrix("e(b)")
    V     = st_matrix("e(V)")
    // e(df_r) after vce(cluster) only; no other fit posts it
    dfr   = .
    if (st_global("e(vce)") == "cluster") {
        // a clustered fit without e(V) has none
        if (rows(st_numscalar("e(df_r)"))) {
            dfr = st_numscalar("e(df_r)")
        }
    }
    stp   = st_matrixcolstripe("e(b)")
    ind   = tokens(st_global("e(indicators)"))
    codes = st_matrix("e(codes)")
    gvar  = st_global("e(groupvar)")
    q     = cols(b)
    nI    = cols(ind)
    note  = J(1, 0, "")
    against = J(1, 0, "")

    // ---- one table for any number of groups ---------------------------------
    nb = 0
    if (gvar == "") {
        ng = 1
        gv = ""
        dwlsmv_m11_ptab(b, stp, ind, fac, nb, kind, r1, r2)
        tab = J(q, 4, 1)
        for (i = 1; i <= q; i++) {
            if (kind[i] == 4) {
                tab[i, .] = (1, 1, dwlsmv_sg_at(substr(stp[i, 1], 2, .), ind), strtoreal(substr(stp[i, 2], 4, .)))
            }
            else {
                k = (kind[i] == 1 ? 2 : (kind[i] == 2 ? 7 : (kind[i] == 3 ? 3 : 8)))
                tab[i, .] = (k, 1, r1[i], r2[i])
            }
        }
    }
    else {
        rs = st_matrixrowstripe("e(K)")
        gv = rs[., 2]'
        ng = cols(gv)
        tags = J(1, ng, "")
        for (g = 1; g <= ng; g++) {
            tags[g] = gv[g] + (g == 1 ? "bn." : ".") + gvar
        }
        dwlsmv_m11_ptab_g(stp, ind, tags, fac, tab)
    }
    nf = cols(fac)
    if (missing(tab) | any(tab[., 3] :== 0)) {
        _error("dwlsmv: internal error, e(b) stripe not recognized")
    }
    if (rows(codes) != ng * nI) {
        _error("dwlsmv: internal error, e(codes) does not fit the groups and items")
    }
    rs = st_matrixrowstripe("e(codes)")
    for (i = 1; i <= rows(codes); i++) {
        g = floor((i - 1) / nI) + 1
        if (rs[i, 2] != ind[i - (g - 1) * nI] | (gvar != "" & rs[i, 1] != gv[g])) {
            _error("dwlsmv: internal error, e(codes) is not in the order of the groups and items")
        }
    }

    // ---- the scores ----------------------------------------------------------
    if (items == "") {
        dwlsmv_rel_sets(tab, b, V, ind, fac, S, nm, lab, note)
    }
    else {
        xs = tokens(items)
        S  = J(1, nI, 0)
        for (i = 1; i <= cols(xs); i++) {
            S[1, dwlsmv_sg_at(xs[i], ind)] = 1
        }
        nm = lab = "items"
    }
    if (total) {
        S   = S \ J(1, nI, 1)
        nm  = nm, "total"
        lab = lab, "Total"
    }
    rev = J(1, nI, 0)
    xs  = tokens(reverse)
    for (i = 1; i <= cols(xs); i++) {
        rev[dwlsmv_sg_at(xs[i], ind)] = 1
    }

    m    = max(tab[., 4] :* (tab[., 1] :== 1))
    TT   = J(ng * rows(S), 6, .)
    who  = J(1, ng * rows(S), 0)
    all  = J(1, ng, 0)
    // the lines of note 2, one entry per group and score, for merging groups that say the same
    set2 = J(1, ng, "")
    for (g = 1; g <= ng; g++) {
        // ---- this group's parameters
        T0 = J(nI, m, .)
        nu = J(nI, 1, 0)
        om = J(nI, 1, 1)
        al = J(nf, 1, 0)
        L  = J(nI, nf, 0)
        B  = J(nf, nf, 0)
        P  = J(nf, nf, 0)
        Th = J(nI, nI, 0)
        for (k = nf - nb + 1; k <= nf; k++) {
            P[k, k] = 1
        }
        for (i = 1; i <= q; i++) {
            if (tab[i, 2] == g) {
                k = tab[i, 1]
                j = tab[i, 3]
                c = tab[i, 4]
                if (k == 1) {
                    T0[j, c] = b[i]
                }
                else if (k == 2) {
                    L[j, c] = b[i]
                }
                else if (k == 3) {
                    P[j, c] = b[i]
                    P[c, j] = b[i]
                }
                else if (k == 4) {
                    nu[j] = b[i]
                }
                else if (k == 5) {
                    om[j] = b[i]
                }
                else if (k == 6) {
                    al[j] = b[i]
                }
                else if (k == 7) {
                    B[j, c] = b[i]
                }
                else {
                    Th[j, c] = b[i]
                    Th[c, j] = b[i]
                }
            }
        }
        dwlsmv_rel_model(T0, nu, om, al, L, B, P, Th, T, C, R, A, Phi, kap)
        // distances between neighboring codes
        D = J(nI, m, .)
        for (j = 1; j <= nI; j++) {
            hv = codes[(g - 1) * nI + j, .]
            if (nonmissing(hv) != nonmissing(T0[j, .]) + 1) {
                _error("dwlsmv: internal error, e(codes) does not fit e(b)'s thresholds")
            }
            for (c = 1; c <= nonmissing(T0[j, .]); c++) {
                D[j, c] = (hv[c + 1] - hv[c]) * (rev[j] ? -1 : 1)
            }
        }
        wh     = 0
        all[g] = (dwlsmv_rel_status(T, om, C, R, (1..nI), wh) > 0)
        if (min(symeigenvalues(Phi)) <= 0) {
            all[g] = 1
        }

        for (s = 1; s <= rows(S); s++) {
            I  = selectindex(S[s, .])
            k  = (g - 1) * rows(S) + s
            st = dwlsmv_rel_status(T, om, C, R, I, wh)
            who[k]   = wh
            TT[k, 1] = cols(I)
            TT[k, 6] = st
            if (st) {
                continue
            }
            TT[k, 2] = dwlsmv_rel(T, D, C, R, I)
            // items that run against the others
            Z = dwlsmv_rel_sign(T, D, C, I)
            if (rows(Z)) {
                for (bk = 1; bk <= max(Z[., 1]); bk++) {
                    xs = ys = J(1, 0, "")
                    tk = 0
                    for (i = 1; i <= rows(Z); i++) {
                        if (Z[i, 1] == bk) {
                            tk = Z[i, 4]
                            if (Z[i, 3]) {
                                xs = xs, ind[Z[i, 2]]
                            }
                            else {
                                ys = ys, ind[Z[i, 2]]
                            }
                        }
                    }
                    for (i = 1; i <= cols(xs); i++) {
                        if (!anyof(against, xs[i])) {
                            against = against, xs[i]
                        }
                    }
                    if (tk) {
                        w = dwlsmv_rel_list(xs) + (cols(xs) == 1 ? " runs" : " run") + " against " + dwlsmv_rel_list(ys) +
                            ". If one side was not recoded, name it in reverse()."
                    }
                    else {
                        w = dwlsmv_rel_list(xs) + (cols(xs) == 1 ? " runs" : " run") + " against the other items of " +
                            (nm[s] == "items" ? "the score" : (nm[s] == "total" ? "the total" : lab[s])) + "." +
                            dwlsmv_rel_advice(xs, ind, rev)
                    }
                    set2[g] = set2[g] + (set2[g] == "" ? "" : char(10)) + w
                }
            }
            // the standard error
            big = 0
            for (i = 1; i <= cols(I); i++) {
                if (C[I[i], I[i]] > 1 - 1e-10) {
                    big = I[i]
                }
            }
            if (rows(V) == 0 | big) {
                TT[k, 6] = 6
                who[k]   = big
                continue
            }
            dwlsmv_rel_grad(T, D, C, R, I, G, GD, gt)
            H    = L' * (om :* G :* om') * L
            gs   = rowsum(gt)
            q1   = -L' * (om :* gs)
            grad = J(1, q, 0)
            Z    = 2 * (om :* G :* om') * L * Phi - (om :* gs) * kap'
            nu   = -om :* gs
            hv   = 2 * diagonal(G * (om :* (L * Phi * L'))) + rowsum(gt :* editmissing(T, 0)) :/ om
            for (i = 1; i <= q; i++) {
                if (tab[i, 2] == g) {
                    j   = tab[i, 3]
                    c   = tab[i, 4]
                    om1 = tab[i, 1]
                    if (om1 == 1) {
                        grad[i] = om[j] * gt[j, c]
                    }
                    else if (om1 == 2) {
                        grad[i] = Z[j, c]
                    }
                    else if (om1 == 3) {
                        grad[i] = (j == c ? 1 : 2) * (A[., j]' * H * A[., c])
                    }
                    else if (om1 == 4) {
                        grad[i] = nu[j]
                    }
                    else if (om1 == 5) {
                        grad[i] = hv[j]
                    }
                    else if (om1 == 6) {
                        grad[i] = A[., j]' * q1
                    }
                    else if (om1 == 7) {
                        grad[i] = 2 * (A[., j]' * H * Phi[., c]) + (A[., j]' * q1) * kap[c]
                    }
                    else {
                        grad[i] = -2 * GD[j, c]
                    }
                }
            }
            se = grad * V * grad'
            if (missing(se)) {
                _error("dwlsmv: internal error, missing value in a standard error")
            }
            TT[k, 3] = sqrt(se > 0 ? se : 0)
            ci = dwlsmv_rel_ci(TT[k, 2], TT[k, 3], level, dfr)
            TT[k, 4] = ci[1]
            TT[k, 5] = ci[2]
        }
    }

    // ---- the notes, in the spec's order (1 is in note already) ---------------
    same = 1
    for (g = 2; g <= ng; g++) {
        same = same & (set2[g] == set2[1])
    }
    for (g = 1; g <= (same ? 1 : ng); g++) {
        if (set2[g] != "") {
            nn  = J(1, 0, "")
            line = tokens(set2[g], char(10))
            for (i = 1; i <= cols(line); i++) {
                if (line[i] != char(10)) {
                    // the same sentence for two scores (an even split) is said once
                    if (!anyof(nn, line[i])) {
                        nn   = nn, line[i]
                        note = note, ((same ? "" : "Group " + gv[g] + ": ") + line[i])
                    }
                }
            }
        }
    }
    xs = ys = J(1, 0, "")
    for (j = 1; j <= nI; j++) {
        if (rev[j]) {
            if (rows(S) ? any(S[., j]) : 0) {
                xs = xs, ind[j]
            }
            else {
                ys = ys, ind[j]
            }
        }
    }
    if (cols(xs)) {
        note = note, ("Reversed in the score: " + dwlsmv_rel_list(xs) + ".")
    }
    if (cols(ys)) {
        note = note, (dwlsmv_rel_list(ys) + (cols(ys) == 1 ? " is" : " are") + " named in reverse() but " +
            (cols(ys) == 1 ? "is" : "are") + " in no score shown.")
    }
    xs = J(1, 0, "")
    for (j = 1; j <= nI; j++) {
        if (rows(S) ? any(S[., j]) : 0) {
            for (g = 2; g <= ng; g++) {
                if (codes[(g - 1) * nI + j, .] != codes[j, .]) {
                    xs = xs, ind[j]
                    break
                }
            }
        }
    }
    if (cols(xs)) {
        note = note, (dwlsmv_rel_list(xs) + (cols(xs) == 1 ? " takes" : " take") +
            " different values in the groups, so the groups' scores are not on one scale.")
    }
    nbad = nval = 0
    for (ok = 1; ok <= 2; ok++) {
        for (k = 1; k <= rows(TT); k++) {
            g   = floor((k - 1) / rows(S)) + 1
            s   = k - (g - 1) * rows(S)
            st  = TT[k, 6]
            pre = (ng > 1 ? "Group " + gv[g] + ", " : "") + (nm[s] == "items" ? "items()" : lab[s])
            if (ok == 1) {
                nval = nval + (st == 0 | st == 6)
            }
            if (ok == 1 & st > 0 & st < 6) {
                note = note, (pre + ": not available, because " + dwlsmv_rel_why(st, who[k], ind) + ".")
            }
            if (ok == 2 & st == 6) {
                if (rows(V)) {
                    note = note, (pre + ": no standard error, because the residual variance of " + ind[who[k]] + " is practically 0.")
                }
                else {
                    nbad++
                }
            }
        }
    }
    if (nbad) {
        note = note, "No standard errors, because the fit has none; see help dwlsmv."
    }
    xs = J(1, 0, "")
    for (g = 1; g <= ng; g++) {
        if (all[g] & nval > 0) {
            xs = xs, gv[g]
        }
    }
    if (cols(xs)) {
        note = note, ("The solution as a whole is inadmissible" + (ng > 1 ? " in group " + dwlsmv_rel_list(xs) : "") +
            ": some of its estimates are impossible, for example a negative variance. The values shown passed the checks for their own items, but read them with care.")
    }

    // ---- to Stata -------------------------------------------------------------
    st_local("rel_ns", strofreal(rows(S)))
    st_local("rel_ng", strofreal(ng))
    st_local("rel_against", invtokens(against))
    st_local("rel_nn", strofreal(cols(note)))
    for (i = 1; i <= cols(note); i++) {
        st_local("rel_note" + strofreal(i), note[i])
    }
    for (s = 1; s <= rows(S); s++) {
        st_local("rel_lab" + strofreal(s), (nm[s] == "items" ? "items()" : lab[s]))
    }
    if (rows(S) == 0) {
        return
    }
    rstab = J(rows(TT), 2, "")
    for (k = 1; k <= rows(TT); k++) {
        g = floor((k - 1) / rows(S)) + 1
        rstab[k, 1] = gv[g]
        rstab[k, 2] = nm[k - (g - 1) * rows(S)]
    }
    st_matrix(tn, TT)
    st_matrixrowstripe(tn, rstab)
    st_matrixcolstripe(tn, (J(6, 1, ""), ("items" \ "omega" \ "se" \ "ll" \ "ul" \ "status")))
    S1 = S
    for (j = 1; j <= nI; j++) {
        if (rev[j]) {
            S1[., j] = -S[., j]
        }
    }
    rn = nm
    st_matrix(sn, S1)
    st_matrixrowstripe(sn, (J(rows(S), 1, ""), rn'))
    st_matrixcolstripe(sn, (J(nI, 1, ""), ind'))
}

end
