*! dwlsmv -- Module 11: the echelon canonical text of one or several efa() blocks,
*! alone or inside a structural model (0.3.0, Unit 6; release C, unit C5, 2026-12-07;
*! release D, session D10: K blocks; session D13a: predicted blocks)
*!
*! Executed under StataMP 18 on 2026-12-18 in its K-block form (release D, D10; drafted by a
*! read-only agent, one fix by the main session: the "|" split): test_esem_mb_surface.do,
*! test_esem_mb_seam.do, test_esem_canon.do, test_efa_surface.do.
*! The one-block release C form was executed under StataMP 18 on 2026-12-07:
*! tests/unit/test_esem_canon.do, test_efa_surface.do. The 0.3.0 form was
*! executed under StataMP 18 on 2026-10-29: tests/unit/test_efa_surface.do.
*!
*!     string scalar dwlsmv_m11_efa_canon(string scalar canon,
*!                                        string scalar efalist)
*!
*! canon is _dwlsmv_translate's text for the user's paths, lines separated by
*! ';' (block factors scaled by 'metric unitvariance', dwlsmv_inject_efa);
*! efalist is the block list: the namelists of the efa() options, separated by
*! '|' ("F1 F2 | F3 F4"; spaces around '|' are optional). Without '|' it is one
*! block, and the function is release C's. Blocks are named b1...bK in efalist
*! order. Spec Module 12, ESEM, *Release C, Gate B accepted class*, *Gate C
*! conventions* and the D-release multi-block text (*Closed is not admitted*,
*! *Surface (G-surface)*, *Canonical form (G-canon)*; owner texts O3,
*! 2026-12-17). A block is predicted when a path leads into one of its factors. This
*! function writes a predicted block's echelon text (its Psi is the DISTURBANCE
*! covariance, Psi_kk = I); dwlsmv.ado fits it since D13c.
*! A path is 'present' when it is free or fixed at a nonzero value (spec 4.8).
*!
*! Returns the echelon text dwls_identify() fits. Per block, block items are the
*! items with a free loading on that block, in the ind line's order, shared
*! items included (derivation ES4.4(a)); an item can be a block item of two
*! blocks. The k-th factor of a block (factor line's order within the block) is
*! fixed at 0 on the first k-1 items of that block; every covariance between two
*! factors of the same block is fixed at 0, so each block's Psi is I. Every
*! other line is copied, a covariance between factors of two blocks included.
*! Rows are fixed, never dropped, so every name in sem's stripe is still built (D6).
*! A block factor is a factor of any block; an outside factor is in no block.
*!
*! Refusals (dwlsmv.ado prints efamsg, then "No model was fitted.", and exits
*! 198), the first that applies, in this order:
*!   1  per block in order, per name in order: not a latent variable; listed
*!      twice within its block; named in an earlier block (names both blocks);
*!      with several blocks, a block that names no factor;
*!   2  paths into a block factor (ES-MB5): in line order, a path within a block;
*!      then per block predicted, per other block predicting it, a partial set of
*!      paths; then per outside factor, one that predicts some factors only;
*!   3  in line order: a block parameter fixed at a nonzero value -- a loading,
*!      a marker on a block factor, a path into or out of a block, a covariance with an
*!      outside factor or between factors of two blocks -- or a block variance
*!      line (pattern (h)); a fixed covariance between two factors of the same
*!      block (release A's text; its own text when the block is predicted, where it
*!      is a disturbance covariance); a directive this function does not know. A
*!      covariance between two blocks fixed at 0 is an absent one;
*!   4  per block in order, items in ind order: an item loading on some factors
*!      of the block only (g); in a predicted block, an item that also loads on an
*!      outside factor (G-shared), a marker or a fixed nonzero loading included;
*!   5  per block in order, per outside factor in factor order: predicted by
*!      some factors of the block only (b); covarying with some only (d); both
*!      predicted by and covarying with the block (e). For an exogenous block sem
*!      refuses (e) itself at rc 498 (probed 2026-12-07); for a predicted one the
*!      text is reached from the surface. An endogenous outside factor that
*!      PREDICTS the block and covaries with its disturbances is admitted
*!      (owner, 2026-12-17: identified, verified only);
*!   6  per block: a covariance between two of its factors missing. sem frees them
*!      all in an exogenous block and dwlsmv_inject_efacov() in a predicted one, so
*!      a missing row is a user constraint;
*!   7  per pair of blocks k < l: the free covariances between their factors are
*!      neither all present nor all absent (ES-MB1, F1); then the (e)-pair, paths
*!      and covariances between the same two blocks. With an exogenous block sem
*!      refuses that pair itself at rc 498;
*!   8  per block in order: fewer items than factors (owner, 2026-12-25, D15c). The
*!      block's items are counted as for the anchors, shared items included; as many
*!      items as factors is allowed;
*!   9  df < 0, df = p(p-1)/2 - (free lines of the echelon text): thresholds
*!      are saturated.
*! A fixed-0 line and an absent line are the same restriction (ES2: whole-row
*! zeros are closed); sem drops a fixed-0 path or covariance from its stripe.
*! Equalities never reach here: dwlsmv_tr_efatie refuses one that touches a
*! block, the translation every other.
*!
*! Also sets the local efaout: "1" when the model has a factor outside every
*! block, a 'rescov' line, or more than one block; "0" for a single pure block
*! (release A's model).
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

// (factor index of w[2], of w[3], block of w[2], block of w[3]); 0 when the
// token is not a factor, or the line has fewer than three tokens
real rowvector dwlsmv_m11_efa_ix(string rowvector fac, real rowvector blockof, string rowvector w)
{
    real rowvector r, t
    r = J(1, 4, 0)
    if (cols(w) >= 3) {
        t = selectindex(fac :== w[2])
        if (length(t) > 0) {
            r[1] = t[1]
            r[3] = blockof[t[1]]
        }
        t = selectindex(fac :== w[3])
        if (length(t) > 0) {
            r[2] = t[1]
            r[4] = blockof[t[1]]
        }
    }
    return(r)
}

string scalar dwlsmv_m11_efa_canon(string scalar canon, string scalar efalist)
{
    string rowvector lines, w, fac, ind, tk, nm, fkv
    string scalar out, hmsg, g, other, pmsg, dmsg
    real matrix lam, C, Ckl, pos, B, Bkl
    real rowvector isb, pb, cb, blockof, bk, rk, mk, npsi, fk, fl, ix, pred
    real scalar i, j, k, l, f, y, n, p, m, df, nl, nfree, a, d, c, a2, nb, nK, cur, cnt
    real scalar outside, hasres, b2, b3, fi2, fi3, s, cs

    st_local("efamsg", "")
    st_local("efaout", "0")
    lines = select(tokens(canon, ";"), tokens(canon, ";") :!= ";")
    nl    = cols(lines)
    fac   = tokens(substr(lines[1], 8, .))
    ind   = tokens(substr(lines[2], 5, .))
    p     = cols(ind)
    hmsg  = " is constrained. The rotation sets the block's parameters, so a path, covariance" +
            " or loading involving the block can be free or fixed at 0, never constrained or fixed elsewhere."
    pmsg  = ". The rotation mixes each block's factors, so paths between two blocks run from every" +
            " factor of one to every factor of the other, or there are none."
    dmsg  = " is fixed. The rotation sets the disturbance correlations of a predicted block."

    // 0  the block list: names nm, each with its block number bk. tokens() with a
    //    parse character keeps spaces inside a token, so each piece between two
    //    '|' is split again on spaces
    tk  = tokens(efalist, "|")
    nK  = 1 + sum(tk :== "|")
    nm  = J(1, 0, "")
    bk  = J(1, 0, .)
    cur = 1
    for (i = 1; i <= cols(tk); i++) {
        if (tk[i] == "|") {
            cur++
        }
        else {
            w  = tokens(tk[i])
            nm = nm, w
            bk = bk, J(1, cols(w), cur)
        }
    }
    mk = J(1, nK, 0)
    for (n = 1; n <= cols(nm); n++) {
        mk[bk[n]] = mk[bk[n]] + 1
    }

    // 1  the names in efa(), per block in order, per name in order
    for (n = 1; n <= cols(nm); n++) {
        k = bk[n]
        if (!anyof(fac, nm[n])) {
            st_local("efamsg", "efa(): " + nm[n] + " is not a latent variable of the model.")
            return("")
        }
        if (sum((nm :== nm[n]) :& (bk :== k)) > 1) {
            st_local("efamsg", "efa(): " + nm[n] + " is listed twice.")
            return("")
        }
        if (sum((nm :== nm[n]) :& (bk :< k)) > 0) {
            l = bk[selectindex((nm :== nm[n]) :& (bk :< k))[1]]
            st_local("efamsg", "efa(): " + nm[n] + " is named in blocks b" + strofreal(l) + " and b" +
                     strofreal(k) + ". A factor belongs to one block.")
            return("")
        }
    }
    if (nK > 1) {
        for (k = 1; k <= nK; k++) {
            if (mk[k] == 0) {
                st_local("efamsg", "efa(): block b" + strofreal(k) + " names no factor.")
                return("")
            }
        }
    }
    // block number of each factor (0 = outside), and its rank within its block
    // in the factor line's order (release A's column order)
    blockof = J(1, cols(fac), 0)
    for (n = 1; n <= cols(nm); n++) {
        blockof[selectindex(fac :== nm[n])] = bk[n]
    }
    isb = (blockof :> 0)
    rk  = J(1, cols(fac), 0)
    for (k = 1; k <= nK; k++) {
        cnt = 0
        for (f = 1; f <= cols(fac); f++) {
            if (blockof[f] == k) {
                cnt++
                rk[f] = cnt
            }
        }
    }

    // 2  paths into a block factor. B[f, h] = 1: a path h -> f, free or fixed nonzero
    //    (a fixed zero is no path); pred[k]: block k has a path into it
    B = J(cols(fac), cols(fac), 0)
    for (i = 3; i <= nl; i++) {
        w = tokens(lines[i])
        if (w[1] == "beta") {
            ix = dwlsmv_m11_efa_ix(fac, blockof, w)
            if (w[4] == "free") {
                B[ix[1], ix[2]] = 1
            }
            else if (strtoreal(w[5]) != 0) {
                B[ix[1], ix[2]] = 1
            }
            if (ix[3] > 0 & ix[3] == ix[4] & B[ix[1], ix[2]]) {
                st_local("efamsg", "efa(): " + w[2] + " is predicted by " + w[3] +
                         ", a factor of the same block b" + strofreal(ix[3]) +
                         ". The rotation mixes a block's factors, so there are no paths within a block.")
                return("")
            }
        }
    }
    pred = J(1, nK, 0)
    for (l = 1; l <= nK; l++) {
        fl = selectindex(blockof :== l)
        if (cols(fl) == 0) {
            continue
        }
        pred[l] = (sum(B[fl, .]) > 0)
        // paths from block k into block l: rows the predicted factors, columns the predictors.
        // The first mixed row; when every row is all 1 or all 0, the first mixed column
        for (k = 1; k <= nK; k++) {
            fk = selectindex(blockof :== k)
            if (k == l | cols(fk) == 0) {
                continue
            }
            Bkl = B[fl, fk]
            for (a = 1; a <= rows(Bkl); a++) {
                s = sum(Bkl[a, .])
                if (s > 0 & s < cols(Bkl)) {
                    st_local("efamsg", "efa(): " + fac[fl[a]] + " of b" + strofreal(l) +
                             " is predicted by " + fac[fk[selectindex(Bkl[a, .])[1]]] + " of b" + strofreal(k) +
                             " but not by " + fac[fk[selectindex(!Bkl[a, .])[1]]] + pmsg)
                    return("")
                }
            }
            for (d = 1; d <= cols(Bkl); d++) {
                s = sum(Bkl[., d])
                if (s > 0 & s < rows(Bkl)) {
                    st_local("efamsg", "efa(): " + fac[fk[d]] + " of b" + strofreal(k) +
                             " predicts " + fac[fl[selectindex(Bkl[., d])[1]]] + " of b" + strofreal(l) +
                             " but not " + fac[fl[selectindex(!Bkl[., d])[1]]] + pmsg)
                    return("")
                }
            }
        }
        // an outside factor predicts every factor of block l or none
        for (f = 1; f <= cols(fac); f++) {
            if (isb[f]) {
                continue
            }
            s = sum(B[fl, f])
            if (s > 0 & s < cols(fl)) {
                st_local("efamsg", "efa(): " + fac[f] + " predicts " + fac[fl[selectindex(B[fl, f])[1]]] +
                         " of b" + strofreal(l) + " but not " + fac[fl[selectindex(!B[fl, f])[1]]] +
                         ". The rotation mixes a block's factors, so an outside factor predicts every factor of a block or none.")
                return("")
            }
        }
    }

    // 3  line by line: pattern (h), a fixed block covariance, an unknown directive.
    //    lam[f, y] = 1: factor f (an index into fac) has a free loading on item y (an
    //    outside factor: a free or fixed nonzero one, its marker included);
    //    C[f, f'] = 1: a free covariance between two block factors;
    //    npsi[k]: free covariances inside block k
    lam    = J(cols(fac), p, 0)
    C      = J(cols(fac), cols(fac), 0)
    npsi   = J(1, nK, 0)
    hasres = 0
    for (i = 3; i <= nl; i++) {
        w   = tokens(lines[i])
        ix  = dwlsmv_m11_efa_ix(fac, blockof, w)
        fi2 = ix[1]
        fi3 = ix[2]
        b2  = ix[3]
        b3  = ix[4]
        if (w[1] == "lambda") {
            if (b2 > 0) {
                if (w[4] == "free") {
                    lam[fi2, selectindex(ind :== w[3])] = 1
                }
                else if (strtoreal(w[5]) != 0) {
                    st_local("efamsg", "efa(): the loading of " + w[3] + " on " + w[2] + hmsg)
                    return("")
                }
            }
            else if (w[4] == "free") {
                lam[fi2, selectindex(ind :== w[3])] = 1
            }
            else if (strtoreal(w[5]) != 0) {
                lam[fi2, selectindex(ind :== w[3])] = 1
            }
        }
        else if (w[1] == "metric") {
            if (w[2] == "marker") {
                if (b3 > 0) {
                    st_local("efamsg", "efa(): the loading of " + w[4] + " on " + w[3] + hmsg)
                    return("")
                }
                lam[fi3, selectindex(ind :== w[4])] = 1
            }
        }
        else if (w[1] == "beta") {
            if (b2 > 0 | b3 > 0) {
                if (w[4] == "fixed") {
                    if (strtoreal(w[5]) != 0) {
                        st_local("efamsg", "efa(): the path " + w[2] + " <- " + w[3] + hmsg)
                        return("")
                    }
                }
            }
        }
        else if (w[1] == "psi") {
            if (b2 > 0 & b3 > 0) {
                if (b2 == b3) {
                    // two factors of the same block
                    if (w[2] == w[3]) {
                        st_local("efamsg", "efa(): the variance of " + w[2] + hmsg)
                        return("")
                    }
                    if (w[4] != "free" & pred[b2]) {
                        st_local("efamsg", "efa(): the covariance of the disturbances of " + fac[min((fi2, fi3))] +
                                 " and " + fac[max((fi2, fi3))] + " in b" + strofreal(b2) + dmsg)
                        return("")
                    }
                    if (w[4] != "free") {
                        st_local("efamsg", "efa(): constraints on the factor covariances are not available with efa();" +
                                 " the rotation sets the factor correlations.")
                        return("")
                    }
                    npsi[b2] = npsi[b2] + 1
                    C[fi2, fi3] = 1
                    C[fi3, fi2] = 1
                }
                else {
                    // two factors of different blocks: fixed nonzero is (h);
                    // fixed 0 is an absent line; free is recorded
                    if (w[4] == "fixed") {
                        if (strtoreal(w[5]) != 0) {
                            st_local("efamsg", "efa(): the covariance of " + w[2] + " and " + w[3] + hmsg)
                            return("")
                        }
                    }
                    else if (w[4] == "free") {
                        C[fi2, fi3] = 1
                        C[fi3, fi2] = 1
                    }
                }
            }
            else if (b2 > 0 | b3 > 0) {
                if (w[4] == "fixed") {
                    if (strtoreal(w[5]) != 0) {
                        st_local("efamsg", "efa(): the covariance of " + (b2 > 0 ? w[2] : w[3]) + " and " +
                                 (b2 > 0 ? w[3] : w[2]) + hmsg)
                        return("")
                    }
                }
            }
        }
        else if (w[1] == "rescov") {
            hasres = 1
        }
        else {
            st_local("efamsg", "efa(): '" + lines[i] + "' is not available with efa() in this version.")
            return("")
        }
    }

    // 4  pattern (g): per block, an item loads on every factor of the block or on none
    for (k = 1; k <= nK; k++) {
        fk = selectindex(blockof :== k)
        m  = cols(fk)
        if (m == 0) {
            continue
        }
        for (y = 1; y <= p; y++) {
            nb = sum(lam[fk, y])
            if (nb > 0 & nb < m) {
                st_local("efamsg", "efa(): " + ind[y] + " loads on " + fac[fk[selectindex(lam[fk, y])[1]]] +
                         " but not on " + fac[fk[selectindex(!lam[fk, y])[1]]] +
                         ". The rotation mixes a block's factors, so an item loads on every factor of the block or on none.")
                return("")
            }
        }
    }

    //    then, in a predicted block, an item that also loads on an outside factor (G-shared)
    for (k = 1; k <= nK; k++) {
        if (!pred[k]) {
            continue
        }
        fk = selectindex(blockof :== k)
        for (y = 1; y <= p; y++) {
            if (sum(lam[fk, y]) == 0) {
                continue
            }
            for (f = 1; f <= cols(fac); f++) {
                if (!isb[f] & lam[f, y]) {
                    st_local("efamsg", "efa(): " + ind[y] + " loads on " + fac[f] +
                             " and on the predicted block b" + strofreal(k) +
                             ". An item of a predicted block cannot load on an outside factor in this version.")
                    return("")
                }
            }
        }
    }

    // 5  per block, per outside factor: patterns (b), (d), (e)
    outside = 0
    for (f = 1; f <= cols(fac); f++) {
        if (!isb[f]) {
            outside = 1
        }
    }
    for (k = 1; k <= nK; k++) {
        fk  = selectindex(blockof :== k)
        m   = cols(fk)
        fkv = fac[fk]
        if (m == 0) {
            continue
        }
        for (f = 1; f <= cols(fac); f++) {
            if (isb[f]) {
                continue
            }
            g  = fac[f]
            pb = J(1, m, 0)
            cb = J(1, m, 0)
            for (i = 3; i <= nl; i++) {
                w = tokens(lines[i])
                if (w[1] == "beta") {
                    if (w[2] == g & anyof(fkv, w[3]) & w[4] == "free") {
                        pb[selectindex(fkv :== w[3])] = 1
                    }
                }
                else if (w[1] == "psi") {
                    if (w[4] == "free") {
                        other = (w[2] == g ? w[3] : (w[3] == g ? w[2] : ""))
                        if (other != "") {
                            if (anyof(fkv, other)) {
                                cb[selectindex(fkv :== other)] = 1
                            }
                        }
                    }
                }
            }
            if (sum(pb) > 0 & sum(pb) < m) {
                st_local("efamsg", "efa(): " + g + " is predicted by " + fkv[selectindex(pb)[1]] +
                         " but not by " + fkv[selectindex(!pb)[1]] +
                         ". The rotation mixes a block's factors, so an outside factor is predicted by every factor of the block or by none.")
                return("")
            }
            if (sum(cb) > 0 & sum(cb) < m) {
                st_local("efamsg", "efa(): " + g + " covaries with " + fkv[selectindex(cb)[1]] +
                         " but not with " + fkv[selectindex(!cb)[1]] +
                         ". The rotation mixes a block's factors, so an outside factor covaries with every factor of the block or with none.")
                return("")
            }
            if (sum(pb) == m & sum(cb) == m) {
                st_local("efamsg", "efa(): " + g + " has both a path from the block and a covariance with it." +
                         " With both, the model is not identified after rotation. Declare either the paths or the covariances.")
                return("")
            }
        }
    }

    // 6  sem frees every covariance among exogenous factors by default, so a
    //    missing row between two factors of a block is a user constraint
    //    (cov(F1*F2@0) leaves no row at all). In a predicted block Module 11 frees
    //    them (dwlsmv_inject_efacov()), so there too the user fixed the missing one
    for (k = 1; k <= nK; k++) {
        if (pred[k]) {
            fk = selectindex(blockof :== k)
            for (a = 1; a < cols(fk); a++) {
                for (d = a + 1; d <= cols(fk); d++) {
                    if (!C[fk[a], fk[d]]) {
                        st_local("efamsg", "efa(): the covariance of the disturbances of " + fac[fk[a]] +
                                 " and " + fac[fk[d]] + " in b" + strofreal(k) + dmsg)
                        return("")
                    }
                }
            }
        }
        if (npsi[k] != mk[k] * (mk[k] - 1) / 2) {
            st_local("efamsg", "efa(): constraints on the factor covariances are not available with efa();" +
                     " the rotation sets the factor correlations.")
            return("")
        }
    }

    // 7  per pair of blocks k < l: the free covariances between their factors are
    //    all present or all absent. C[a, d] is the indicator for factor a of bk and
    //    factor d of bl. Report the first row (in block order) that is mixed; when
    //    every row is all 1 or all 0, the first mixed column.
    for (k = 1; k < nK; k++) {
        for (l = k + 1; l <= nK; l++) {
            fk  = selectindex(blockof :== k)
            fl  = selectindex(blockof :== l)
            Ckl = C[fk, fl]
            s   = sum(Ckl)
            if (s == 0) {
                continue
            }
            if (s == rows(Ckl) * cols(Ckl)) {
                // the (e)-pair: paths between the same two blocks, in either direction
                if (sum(B[fl, fk]) > 0 | sum(B[fk, fl]) > 0) {
                    a = (sum(B[fl, fk]) > 0 ? k : l)
                    d = (a == k ? l : k)
                    st_local("efamsg", "efa(): b" + strofreal(d) + " has both a path from b" + strofreal(a) +
                             " and a covariance between their disturbances. With both, the model is not identified in general." +
                             " Declare either the paths or the covariances.")
                    return("")
                }
                continue
            }
            for (a = 1; a <= rows(Ckl); a++) {
                if (sum(Ckl[a, .]) > 0) {
                    for (d = 1; d <= cols(Ckl); d++) {
                        if (Ckl[a, d] == 0) {
                            c = selectindex(Ckl[a, .])[1]
                            st_local("efamsg", "efa(): " + fac[fk[a]] + " of b" + strofreal(k) +
                                     " covaries with " + fac[fl[c]] + " of b" + strofreal(l) +
                                     " but not with " + fac[fl[d]] +
                                     ". The rotation mixes each block's factors, so two blocks covary through every pair of their factors or through none.")
                            return("")
                        }
                    }
                }
            }
            for (d = 1; d <= cols(Ckl); d++) {
                cs = sum(Ckl[., d])
                if (cs > 0 & cs < rows(Ckl)) {
                    c  = selectindex(Ckl[., d])[1]
                    a2 = selectindex(!Ckl[., d])[1]
                    st_local("efamsg", "efa(): " + fac[fl[d]] + " of b" + strofreal(l) +
                             " covaries with " + fac[fk[c]] + " of b" + strofreal(k) +
                             " but not with " + fac[fk[a2]] +
                             ". The rotation mixes each block's factors, so two blocks covary through every pair of their factors or through none.")
                    return("")
                }
            }
        }
    }

    // the echelon text: per block, anchors among that block's items, in ind order.
    // pos[k, y] = rank of item y among block k's items (0: not a block item)
    pos = J(nK, p, 0)
    for (k = 1; k <= nK; k++) {
        fk  = selectindex(blockof :== k)
        cnt = 0
        if (cols(fk) > 0) {
            for (y = 1; y <= p; y++) {
                if (sum(lam[fk, y]) > 0) {
                    cnt++
                    pos[k, y] = cnt
                }
            }
            // 8  fewer items than factors: such a fit never gave a result (its rotation has no minimum to
            //    converge to), and dwlsmv_efa_start() has no start for it (D15c, finding F2)
            if (cnt < cols(fk)) {
                st_local("efamsg", "efa(" + invtokens(nm[selectindex(bk :== k)]) + "): the block has " +
                         strofreal(cols(fk)) + (cols(fk) == 1 ? " factor" : " factors") + " but only " +
                         strofreal(cnt) + (cnt == 1 ? " item" : " items") +
                         ". A block needs at least as many items as factors. Use fewer factors or add items.")
                return("")
            }
        }
    }
    out   = lines[1] + ";" + lines[2]
    nfree = 0
    for (i = 3; i <= nl; i++) {
        w   = tokens(lines[i])
        ix  = dwlsmv_m11_efa_ix(fac, blockof, w)
        fi2 = ix[1]
        b2  = ix[3]
        b3  = ix[4]
        // nested, not &: Mata's & does not short-circuit, and a metric line
        // has three tokens
        if (w[1] == "lambda") {
            if (b2 > 0) {
                if (w[4] == "free") {
                    k = rk[fi2]
                    j = pos[b2, selectindex(ind :== w[3])]
                    out = out + ";lambda " + w[2] + " " + w[3] + (j < k ? " fixed 0" : " free")
                    nfree = nfree + (j >= k)
                    continue
                }
            }
        }
        if (w[1] == "psi") {
            if (b2 > 0 & b2 == b3) {
                out = out + ";psi " + w[2] + " " + w[3] + " fixed 0"
                continue
            }
        }
        out = out + ";" + lines[i]
        if (w[1] != "metric") {
            nfree = nfree + (w[4] == "free")
        }
    }
    outside = (outside | hasres | nK > 1)

    // 9  df: thresholds are saturated
    df = p * (p - 1) / 2 - nfree
    if (df < 0) {
        if (outside) {
            st_local("efamsg", "efa(): the model leaves df = " + strofreal(df) + "; it is not identified.")
        }
        else {
            st_local("efamsg", "efa(): " + strofreal(mk[1]) + " factors on " + strofreal(p) +
                     " indicators leave df = " + strofreal(df) + "; the model is not identified.")
        }
        return("")
    }
    st_local("efaout", strofreal(outside))
    return(out)
}

end
