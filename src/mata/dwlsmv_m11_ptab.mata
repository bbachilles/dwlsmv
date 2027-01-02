*! dwlsmv -- Module 11: the parameter table of posted results, read from e(b)'s names
*!
*!   dwlsmv_m11_ptab(b, stp, ind, fac, nb, kind, r1, r2)
*!       One group. Fills fac (the factors, block factors last), nb (how many of them have no posted
*!       variance), kind (1 loading, 2 path, 3 psi, 4 threshold, 5 rescov) and r1, r2, each entry's row
*!       and column. Reads the efa() blocks from e().
*!   dwlsmv_m11_ptab_g(cs, ind, tags, fac, tab)
*!       Several groups. Fills fac and tab: kind (1 tau, 2 lambda, 3 psi, 4 nu, 5 omega, 6 alpha),
*!       group, row, column. tags holds each group's factor-variable tag.
*!
*! Both bodies stood inside dwlsmv_m11_std() and dwlsmv_m11_std_gc() until 0.11.0 and were moved here
*! unchanged, so that estat reliability reads the same table (spec Module 12, Reliability of a sum score).
*! What each row means, and the fail-closed rules at G > 1, are in those files' headers.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

void dwlsmv_m11_ptab(real rowvector b, string matrix stp, string rowvector ind, string rowvector fac,
                     real scalar nb, real rowvector kind, real rowvector r1, real rowvector r2)
{
    string rowvector blk
    string scalar eq, nm, x, y
    real scalar q, i, k

    q = cols(b)

    // factors, in the order of their psi_ff entries
    fac = J(1, 0, "")
    for (i = 1; i <= q; i++) {
        if (stp[i, 1] == "/" & substr(stp[i, 2], 1, 4) == "var(") {
            x = substr(stp[i, 2], 5, strlen(stp[i, 2]) - 5)
            if (substr(x, 1, 2) == "e.") {
                x = substr(x, 3, .)
            }
            fac = fac, x
        }
    }
    // an efa() block factor has no /var() column: its psi_ff is fixed at 1 and not
    // posted (release C, Gate H; derivation @sec-esem-std ESS3(c)). It joins the
    // factor list after the posted ones, with psi_ff = 1 set below as a constant.
    // every block's factors, b1...bK in order (D12b)
    blk = dwlsmv_m11_efa_allfac()
    nb  = 0
    for (k = 1; k <= cols(blk); k++) {
        if (!anyof(fac, blk[k])) {
            fac = fac, blk[k]
            nb++
        }
    }

    // kind: 1 loading, 2 path, 3 psi, 4 threshold, 5 rescov; r1, r2 its row and column
    kind = J(1, q, 0)
    r1   = J(1, q, 0)
    r2   = J(1, q, 0)
    for (i = 1; i <= q; i++) {
        eq = stp[i, 1]
        nm = stp[i, 2]
        if (eq == "/") {
            kind[i] = 3
            // a residual covariance among indicators, /cov(e.yc,e.yr) (ptype 10, D6):
            // kind 5, r1 the row (later) and r2 the column (earlier) indicator
            if (substr(nm, 1, 4) == "cov(") {
                x = substr(nm, 5, strlen(nm) - 5)
                y = subinstr(substr(x, strpos(x, ",") + 1, .), "e.", "")
                x = subinstr(substr(x, 1, strpos(x, ",") - 1), "e.", "")
                if (anyof(ind, x)) {
                    kind[i] = 5
                    r1[i]   = selectindex(ind :== y)
                    r2[i]   = selectindex(ind :== x)
                    continue
                }
            }
            if (substr(nm, 1, 4) == "var(") {
                x = subinstr(substr(nm, 5, strlen(nm) - 5), "e.", "")
                y = x
            }
            else {
                x = substr(nm, 5, strlen(nm) - 5)
                y = substr(x, strpos(x, ",") + 1, .)
                x = substr(x, 1, strpos(x, ",") - 1)
                x = subinstr(x, "e.", "")
                y = subinstr(y, "e.", "")
            }
            r1[i] = selectindex(fac :== x)
            r2[i] = selectindex(fac :== y)
        }
        else if (substr(eq, 1, 1) == "/") {
            kind[i] = 4
        }
        else if (anyof(ind, eq)) {
            kind[i] = 1
            r1[i] = selectindex(ind :== eq)
            r2[i] = selectindex(fac :== nm)
        }
        else {
            kind[i] = 2
            r1[i] = selectindex(fac :== eq)
            r2[i] = selectindex(fac :== nm)
        }
    }
    if (anyof(kind, 0)) {
        _error("dwlsmv: internal error, e(b) stripe not recognized")
    }
}

void dwlsmv_m11_ptab_g(string matrix cs, string rowvector ind, string rowvector tags,
                       string rowvector fac, real matrix tab)
{
    string scalar eq, nm, head, x, y
    real scalar q, nf, i, f, gr, r, cc, a

    q = rows(cs)

    // ---- factors, from the psi_ff rows --------------------------------------
    fac = J(1, 0, "")
    for (i = 1; i <= q; i++) {
        if (cs[i, 1] == "/" & substr(cs[i, 2], 1, 4) == "var(") {
            gr = dwlsmv_sg_tag(cs[i, 2], tags, head)
            if (gr == 1) {
                x = substr(head, 5, strlen(head) - 5)
                fac = fac, x
            }
        }
    }
    nf = cols(fac)
    if (nf == 0) {
        _error("dwlsmv: internal error, no factor variance row in e(b)")
    }
    for (f = 1; f <= nf; f++) {
        if (dwlsmv_sg_at(fac[f], fac) == 0 | anyof(ind, fac[f])) {
            _error("dwlsmv: internal error, ambiguous factor name in e(b)")
        }
    }

    // ---- one group and one kind per row ------------------------------------
    tab = J(q, 4, 0)
    for (i = 1; i <= q; i++) {
        eq = cs[i, 1]
        nm = cs[i, 2]
        gr = dwlsmv_sg_tag(nm, tags, head)
        if (gr == 0) {
            _error("dwlsmv: internal error, e(b) row has no group")
        }
        if (eq == "/") {
            if (substr(head, 1, 4) == "var(" | substr(head, 1, 4) == "cov(") {
                x = substr(head, 5, strlen(head) - 5)
                y = x
                if (substr(head, 1, 4) == "cov(") {
                    a = strpos(x, ",")
                    if (a == 0) {
                        _error("dwlsmv: internal error, e(b) cov row not recognized")
                    }
                    y = substr(x, a + 1, .)
                    x = substr(x, 1, a - 1)
                }
                r  = dwlsmv_sg_at(x, fac)
                cc = dwlsmv_sg_at(y, fac)
                if (r == 0 | cc == 0) {
                    _error("dwlsmv: internal error, e(b) psi row not recognized")
                }
                tab[i, .] = (3, gr, max((r, cc)), min((r, cc)))
            }
            else if (substr(head, 1, 6) == "scale(") {
                r = dwlsmv_sg_at(substr(head, 7, strlen(head) - 7), ind)
                if (r == 0) {
                    _error("dwlsmv: internal error, e(b) omega row not recognized")
                }
                tab[i, .] = (5, gr, r, 1)
            }
            else if (substr(head, 1, 5) == "mean(") {
                r = dwlsmv_sg_at(substr(head, 6, strlen(head) - 6), fac)
                if (r == 0) {
                    _error("dwlsmv: internal error, e(b) alpha row not recognized")
                }
                tab[i, .] = (6, gr, r, 1)
            }
            else {
                _error("dwlsmv: internal error, e(b) row not recognized")
            }
        }
        else if (substr(eq, 1, 1) == "/") {
            r = dwlsmv_sg_at(substr(eq, 2, .), ind)
            if (r == 0 | substr(head, 1, 5) != "c.cut") {
                _error("dwlsmv: internal error, e(b) threshold row not recognized")
            }
            cc = strtoreal(substr(head, 6, .))
            if (cc >= . | cc != floor(cc) | cc < 1) {
                _error("dwlsmv: internal error, e(b) threshold row not recognized")
            }
            tab[i, .] = (1, gr, r, cc)
        }
        else if (anyof(fac, eq)) {
            _error("dwlsmv: internal error, a structural path reached standardization")
        }
        else {
            r = dwlsmv_sg_at(eq, ind)
            if (r == 0) {
                _error("dwlsmv: internal error, e(b) row not recognized")
            }
            if (head == "") {
                tab[i, .] = (4, gr, r, 1)
            }
            else {
                cc = (substr(head, 1, 2) == "c." ? dwlsmv_sg_at(substr(head, 3, .), fac) : 0)
                if (cc == 0) {
                    _error("dwlsmv: internal error, e(b) loading row not recognized")
                }
                tab[i, .] = (2, gr, r, cc)
            }
        }
        if (i > 1) {
            if (dwlsmv_sg_find(tab[1..i - 1, .], tab[i, 1], tab[i, 2], tab[i, 3], tab[i, 4])) {
                _error("dwlsmv: internal error, e(b) has a row twice")
            }
        }
    }
}

end
