*! dwlsmv -- itemscreen step 1: the pairwise polychoric correlations (spec Module 12, Item screening)
*!
*!     void dwlsmv_scr_corr(real matrix Y, real colvector K, string rowvector nm,
*!                          real matrix R, real matrix S, real matrix E)
*!
*! Y is N x p with categories 0..K-1, listwise complete; nm holds the item names for the message. Filled:
*!   R  p x p, unit diagonal, exactly symmetric. The correlations are those of Stage 1's s, from the same
*!      routine (dwlsmv_ss_pairs()), so they are equal to it exactly
*!   S  0 ordinary, 1 one-empty-cell repair, 2 entered at the bound, +-.999; diagonal 0
*!   E  1 for a pair at the bound that a fit accepts with keepbound, else 0
*!
*! A fit refuses a pair without an interior estimate; the screen must not, because extreme near-duplicates
*! are what it looks for (owner, 2026-12-28, IS-2). Entered at the bound: status 2, a repaired pair whose
*! repaired correlation reaches the bound included; and a pair of binary items with two empty cells on a
*! diagonal, read from its table and not from a status, with the sign of the filled diagonal. Any other pair
*! that Stage 1 refuses has no usable estimate: rc 3498, after ALL such pairs are named.
*! Gamma is not computed.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

void dwlsmv_scr_corr(real matrix Y, real colvector K, string rowvector nm,
                     real matrix R, real matrix S, real matrix E)
{
    struct dwlsmv_statmap scalar map
    struct dwlsmv_pairfit colvector pairs
    pointer(real matrix) colvector tabs
    real matrix n
    real colvector s, tau, cls, ecell, rep
    real scalar j, c, k, i, h, r, kind, keep, nbad

    map = dwlsmv_statmap_build(K)
    if (cols(Y) != map.p | cols(nm) != map.p) {
        _error("dwlsmv_scr_corr: Y, K and the names disagree on the number of items")
    }
    s = J(map.D, 1, .)
    for (j = 1; j <= map.p; j++) {
        tau = dwlsmv_thresholds(Y[., j], map.K[j])
        for (c = 1; c <= map.C[j]; c++) {
            s[dwlsmv_pos_tau(map, j, c)] = tau[c]
        }
    }
    // kb = 1, so that cls tells the pairs keepbound admits (1) from the others (2)
    cls = ecell = rep = J(0, 1, .)
    tabs  = J(0, 1, NULL)
    pairs = dwlsmv_ss_pairs(Y, map, s, 1, cls, ecell, rep, tabs)

    R = I(map.p)
    S = J(map.p, map.p, 0)
    E = J(map.p, map.p, 0)
    nbad = 0
    for (k = 1; k <= map.P; k++) {
        i    = pairs[k].i
        h    = pairs[k].j
        r    = pairs[k].rho
        kind = 0
        keep = 0
        if (cls[k] == 0) {
            if (rep[k]) {
                kind = 1
            }
        }
        else {
            n = *tabs[k]
            if (dwlsmv_scr_perfect(n)) {
                kind = 2
                r    = (n[1, 1] > 0 ? .999 : -.999)
            }
            else if (pairs[k].status == 2) {
                kind = 2
                keep = (cls[k] == 1)
                r    = .999 * sign(r)
            }
            else {
                if (!nbad) {
                    errprintf("itemscreen: no usable polychoric correlation for:\n")
                }
                nbad = nbad + 1
                errprintf("  %s, %s (%s)\n", nm[i], nm[h],
                          dwlsmv_ss_statusword(pairs[k].status, pairs[k].iterations))
            }
        }
        R[i, h] = R[h, i] = r
        S[i, h] = S[h, i] = kind
        E[i, h] = E[h, i] = keep
    }
    if (nbad) {
        errprintf("Leave out one item of each pair, or combine sparse categories.\n")
        exit(3498)
    }
}

// 1 for a 2 x 2 table with two empty cells on a diagonal: two binary items that agree, or disagree, throughout.
real scalar dwlsmv_scr_perfect(real matrix n)
{
    if (rows(n) != 2 | cols(n) != 2) {
        return(0)
    }
    return((n[1, 1] == 0 & n[2, 2] == 0) | (n[1, 2] == 0 & n[2, 1] == 0))
}

end
