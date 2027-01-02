*! dwlsmv -- itemscreen: the level of an overlap score (spec Module 12, The table)
*!
*!     real scalar dwlsmv_scr_level(real scalar w)
*!     real matrix dwlsmv_scr_pairs(real matrix R, real matrix S, real matrix O)
*!
*! Level 3 at .30 or more, 2 from .25, 1 from .20, else 0, from the unrounded score; a score exactly at a limit
*! belongs to the higher level. The three are labels, not cutoffs. dwlsmv_scr_pairs() gives the listed pairs in
*! the order shown, one per row: item, item, score, correlation, level, at the bound (0/1). Pairs at the bound
*! come first, whatever their score, in the order of the items. Then every other pair at .20 or more, highest
*! score first, ties in the order of the items. 0 x 6 when no pair is listed.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

real scalar dwlsmv_scr_level(real scalar w)
{
    if (w >= .30) return(3)
    if (w >= .25) return(2)
    if (w >= .20) return(1)
    return(0)
}

real matrix dwlsmv_scr_pairs(real matrix R, real matrix S, real matrix O)
{
    real matrix B, L
    real scalar p, i, j, lev

    p = rows(R)
    B = L = J(0, 6, .)
    for (i = 1; i < p; i++) {
        for (j = i + 1; j <= p; j++) {
            lev = dwlsmv_scr_level(O[i, j])
            if (S[i, j] == 2) {
                B = B \ (i, j, O[i, j], R[i, j], lev, 1)
            }
            else if (lev) {
                L = L \ (i, j, O[i, j], R[i, j], lev, 0)
            }
        }
    }
    if (rows(L) > 1) {
        L = sort(L, (-3, 1, 2))
    }
    return(B \ L)
}

end
