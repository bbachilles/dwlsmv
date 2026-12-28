*! dwlsmv -- Module 11: the disturbance covariances of a predicted efa() block
*! (release D, session D13a, 2026-12-21)
*!
*! Executed under StataMP 18 on 2026-12-21: tests/unit/test_esem_mb_surface.do (S4),
*! test_esem_mb_seam.do (part 3).
*!
*!     string scalar dwlsmv_inject_efacov(string scalar efalist)
*!
*! Spec Module 12, ESEM, Release D, "Disturbance covariances within a predicted
*! block (O1)" (owner, 2026-12-17). sem fixes cov(e.F1*e.F2) at 0 by default and
*! leaves it out of e(b), so a user's own @0 could not be told from no line at all.
*! Called by _dwlsmv_translate.ado after the forcenoanchor pass, whose e(lyvars) it
*! reads, this returns " cov(e.Fi*e.Fj)" for every pair of factors of one block that
*! sem reads as endogenous. The caller puts it AHEAD of the user's options: of two
*! lines on one pair the later wins (E-127), so a
*! user's free line changes nothing and a user's @0 stands and is refused by
*! dwlsmv_m11_efa_canon.
*!
*! efalist is the block list, "F1 F2 | F3 F4"; without '|' it is one block. A pair
*! with an exogenous factor is skipped, since sem refuses e.F for it (rc 198): a
*! block predicted in part is refused by dwlsmv_m11_efa_canon with its own text.
*! Empty for exogenous blocks and for a block of one factor.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

string scalar dwlsmv_inject_efacov(string scalar efalist)
{
    string rowvector tk, fk, endo
    string scalar inj
    real scalar i, a, d

    endo = tokens(st_global("e(lyvars)"))
    inj  = ""
    // tokens() with a parse character keeps spaces inside a token, so each piece
    // between two '|' is split again on spaces
    tk   = tokens(efalist, "|")
    for (i = 1; i <= cols(tk); i++) {
        if (tk[i] == "|") {
            continue
        }
        fk = tokens(tk[i])
        for (a = 1; a < cols(fk); a++) {
            for (d = a + 1; d <= cols(fk); d++) {
                // the same name twice in a block is dwlsmv_m11_efa_canon's refusal
                if (fk[a] != fk[d] & anyof(endo, fk[a]) & anyof(endo, fk[d])) {
                    inj = inj + " cov(e." + fk[a] + "*e." + fk[d] + ")"
                }
            }
        }
    }
    return(strtrim(inj))
}

end
