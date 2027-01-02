*! dwlsmv -- the colored panels of efacompare's network graph (spec Module 12, The colored graph of efacompare)
*!
*!     real matrix     dwlsmv_net_slots(string rowvector lnames)
*!     real rowvector  dwlsmv_net_match(real matrix Lnew, real matrix Lold, real rowvector old)
*!     real rowvector  dwlsmv_net_colors(real rowvector l, real rowvector slot, real scalar cut)
*!     real rowvector  dwlsmv_net_shares(real rowvector l, real rowvector slot, real rowvector f)
*!     string scalar   dwlsmv_net_letters(real rowvector f)
*!     void            dwlsmv_netpanels(string scalar pos, string scalar lnames, string scalar slots,
*!                                      string scalar titles, real scalar cut, real scalar plain)
*!
*! A factor's color is a number, its slot: 1 is letter A, 2 is B, and so on. dwlsmv_net_slots() gives the slots of
*! every loading matrix named, one row each, missing beyond its number of factors: F1 is 1, F2 is 2, ... in the
*! first; each later one is matched to the one before. dwlsmv_net_match() takes the largest absolute congruence
*! first, then the largest among the factors left; a tie goes to the lower factor of Lnew, then of Lold. Factors
*! left over get the lowest slots not used. dwlsmv_net_colors() gives the slots, ascending, of the factors on
*! which an item loads cut or more in absolute value; none is J(1, 0, .). dwlsmv_net_shares() gives the part of the
*! circle of each of those slots f: the absolute loading over the sum of the absolute loadings on them.
*!
*! dwlsmv_netpanels() is called by efacompare.ado right after dwlsmv_netdraw(), whose dataset, matrix pos and
*! locals rad, ylo and yhi it reads. It replaces the dataset by one with every panel: links (x1 y1 x2 y2 w bin),
*! filled parts of circles (fx fy fs, fs the slot, 0 for gray), their outlines (ox oy os), labels (lab at nx ny),
*! letters (let at nx ly) and titles (tit at tx ty). plain 1 puts a panel without colors first. The caller's
*! locals: ncol, panels in a row; wide and high, the size of the whole; one, the width of a panel; top, the
*! largest slot.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

real rowvector dwlsmv_net_match(real matrix Lnew, real matrix Lold, real rowvector old)
{
    real matrix C
    real rowvector slot
    real scalar h, i, j, bi, bj, most, next

    // 0/0, a factor without loadings, counts as no congruence
    C    = abs(quadcross(Lnew, Lold)) :/ sqrt(colsum(Lnew:^2)' * colsum(Lold:^2))
    C    = editmissing(C, 0)
    slot = J(1, cols(Lnew), .)
    for (h = 1; h <= min((rows(C), cols(C))); h++) {
        most = -1
        bi   = bj = 0
        for (i = 1; i <= rows(C); i++) {
            for (j = 1; j <= cols(C); j++) {
                if (C[i, j] > most) {
                    most = C[i, j]
                    bi   = i
                    bj   = j
                }
            }
        }
        slot[bi] = old[bj]
        C[bi, .] = J(1, cols(C), -1)
        C[., bj] = J(rows(C), 1, -1)
    }
    for (i = 1; i <= cols(slot); i++) {
        if (missing(slot[i])) {
            next = 1
            while (anyof(slot, next)) {
                next++
            }
            slot[i] = next
        }
    }
    return(slot)
}

real matrix dwlsmv_net_slots(string rowvector lnames)
{
    real matrix L, was, out
    real rowvector slot
    real scalar r, most

    most = 0
    for (r = 1; r <= cols(lnames); r++) {
        most = max((most, cols(st_matrix(lnames[r]))))
    }
    out = J(cols(lnames), most, .)
    for (r = 1; r <= cols(lnames); r++) {
        L = st_matrix(lnames[r])
        if (r == 1) {
            slot = (1..cols(L))
        }
        else {
            slot = dwlsmv_net_match(L, was, slot)
        }
        out[|r, 1 \ r, cols(L)|] = slot
        was = L
    }
    return(out)
}

real rowvector dwlsmv_net_colors(real rowvector l, real rowvector slot, real scalar cut)
{
    real rowvector f
    real scalar k

    f = J(1, 0, .)
    for (k = 1; k <= cols(l); k++) {
        if (abs(l[k]) >= cut & l[k] < .) {
            f = f, slot[k]
        }
    }
    if (cols(f) > 1) {
        f = sort(f', 1)'
    }
    return(f)
}

real rowvector dwlsmv_net_shares(real rowvector l, real rowvector slot, real rowvector f)
{
    real rowvector w
    real scalar h, k

    w = J(1, cols(f), .)
    for (h = 1; h <= cols(f); h++) {
        for (k = 1; k <= cols(l); k++) {
            if (slot[k] == f[h]) {
                w[h] = abs(l[k])
            }
        }
    }
    return(w / sum(w))
}

// "A", "AB", "ABC": no plus signs, since a plus could be read as the sign of a loading; the 27th letter is AA
string scalar dwlsmv_net_letters(real rowvector f)
{
    string scalar s
    real scalar k

    s = ""
    for (k = 1; k <= cols(f); k++) {
        if (f[k] > 26) {
            s = s + char(64 + floor((f[k] - 1) / 26))
        }
        s = s + char(65 + mod(f[k] - 1, 26))
    }
    return(s)
}

void dwlsmv_netpanels(string scalar pos, string scalar lnames, string scalar slots, string scalar titles,
    real scalar cut, real scalar plain)
{
    real matrix XY, E, ed, F, O, N, T, L, S, arc
    real colvector at, a
    real rowvector f, slot, off, sh
    string rowvector nm, tk
    string colvector lab, LB, LT, TT
    real scalar p, K, k, i, h, n, from, rad, ylo, yhi, one, tall, gap, ncol, nrow, x, y

    XY   = st_matrix(pos)
    at   = XY[., 1]
    XY   = XY[., (2, 3)]
    p    = rows(XY)
    E    = st_data(., ("x1", "y1", "x2", "y2", "w", "bin"))
    E    = select(E, E[., 5] :< .)
    lab  = st_sdata((1, p), "lab")
    rad  = strtoreal(st_local("rad"))
    ylo  = strtoreal(st_local("ylo"))
    yhi  = strtoreal(st_local("yhi"))
    nm   = tokens(lnames)
    tk   = tokens(titles)
    S    = st_matrix(slots)
    K    = cols(nm) + plain
    ncol = (K == 4 ? 2 : min((K, 3)))
    nrow = ceil(K / ncol)
    one  = 2 * (1 + 1.5 * rad)
    gap  = .1
    // .17 above the circles for the title
    tall = yhi - ylo + .17

    ed = J(0, 6, .)
    F  = O = J(0, 3, .)
    N  = J(0, 3, .)
    T  = J(0, 2, .)
    LB = LT = TT = J(0, 1, "")
    for (k = 1; k <= K; k++) {
        x   = mod(k - 1, ncol) * (one + gap)
        y   = -floor((k - 1) / ncol) * (tall + gap)
        off = (x, y)
        ed  = ed \ (E[., 1] :+ x, E[., 2] :+ y, E[., 3] :+ x, E[., 4] :+ y, E[., (5, 6)])
        T   = T \ (x, y + yhi + .06)
        TT  = TT \ tk[k]
        if (k > plain) {
            L    = st_matrix(nm[k - plain])
            slot = S[|k - plain, 1 \ k - plain, cols(L)|]
        }
        for (i = 1; i <= p; i++) {
            f = J(1, 0, .)
            if (k > plain) {
                f = dwlsmv_net_colors(L[at[i], .], slot, cut)
            }
            LB = LB \ lab[i]
            LT = LT \ dwlsmv_net_letters(f)
            if (cols(f) == 0) {
                N = N \ (XY[i, .] + off, .)
                f  = 0
                sh = 1
            }
            else {
                sh = dwlsmv_net_shares(L[at[i], .], slot, f)
                N = N \ (XY[i, 1] + x, XY[i, 2] + y + .2 * rad, XY[i, 2] + y - .5 * rad)
            }
            // from the top, counterclockwise, in the order of the letters
            from = 0
            for (h = 1; h <= cols(f); h++) {
                n   = ceil(72 * sh[h])
                a   = pi() / 2 :+ 2 * pi() * (from :+ sh[h] * (0::n) / n)
                from = from + sh[h]
                arc = (XY[i, 1] + x :+ rad * cos(a), XY[i, 2] + y :+ rad * sin(a), J(n + 1, 1, f[h]))
                O   = O \ arc \ (., ., f[h])
                if (cols(f) > 1) {
                    arc = (XY[i, .] + off, f[h]) \ arc
                }
                F = F \ arc \ (., ., f[h])
            }
        }
    }

    stata("quietly drop _all")
    st_addobs(max((rows(ed), rows(F), rows(O))))
    (void) st_addvar("double", ("x1", "y1", "x2", "y2", "w", "bin", "fx", "fy", "fs", "ox", "oy", "os"))
    (void) st_addvar("double", ("nx", "ny", "ly", "tx", "ty"))
    (void) st_addvar("str244", ("lab", "let", "tit"))
    st_store((1, rows(ed)), ("x1", "y1", "x2", "y2", "w", "bin"), ed)
    st_store((1, rows(F)), ("fx", "fy", "fs"), F)
    st_store((1, rows(O)), ("ox", "oy", "os"), O)
    st_store((1, rows(N)), ("nx", "ny", "ly"), N)
    st_store((1, K), ("tx", "ty"), T)
    st_sstore((1, rows(N)), "lab", LB)
    st_sstore((1, rows(N)), "let", LT)
    st_sstore((1, K), "tit", TT)

    st_local("ncol", strofreal(ncol))
    st_local("one", strofreal(one, "%18.0g"))
    st_local("wide", strofreal(ncol * one + (ncol - 1) * gap, "%18.0g"))
    st_local("high", strofreal(nrow * tall + (nrow - 1) * gap, "%18.0g"))
    st_local("top", strofreal(max(F[., 3])))
}

end
