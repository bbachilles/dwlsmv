*! dwlsmv -- the data behind a network graph (spec Module 12, The graph)
*!
*!     void dwlsmv_netdraw(string scalar links, string scalar pos, string scalar labstub)
*!
*! Called by itemscreen.ado with an empty dataset in memory (the user's data are preserved). links names the
*! Stata matrix of the links of ALL items; items without links are left out here, judged on the unrounded
*! links. The label of item i is the caller's local labstub + i. Fills the dataset with one row per link (x1 y1
*! x2 y2, w the link, bin its width step), the outline of the circles (px py) and the labels (lab at nx ny), and
*! the caller's locals: nd, items drawn; rad, the radius of a circle; size, the default size of the labels in
*! points; ylo and yhi; behind, up to three links that pass behind a circle, "i j k" each, in item numbers, and
*! nbehind, how many there are. pos names a matrix that receives the item numbers and coordinates.
*! With no item that has a link nothing is made and nd is 0.
*!
*! Width: 18 steps of .05 in |link|, the widest for .85 and above (owner, 2026-12-28), the same in every graph.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

void dwlsmv_netdraw(string scalar links, string scalar pos, string scalar labstub)
{
    real matrix A, XY, ed, P, bh
    real colvector at, a
    string colvector lab
    string scalar s
    real scalar p, i, j, rad, near, len, size

    A  = st_matrix(links)
    at = selectindex(rowsum(A :!= 0) :> 0)
    p  = length(at)
    st_local("nd", strofreal(p))
    if (p == 0) {
        return
    }
    at  = colshape(at, 1)
    A   = A[at, at]
    XY  = dwlsmv_netlayout(A)
    rad = min((.12, .092 * sqrt(14 / p)))
    // smaller, by up to half, when two circles would overlap: an item far out can leave the others crowded
    near = .
    for (i = 1; i < p; i++) {
        for (j = i + 1; j <= p; j++) {
            near = min((near, sqrt((XY[i, 1] - XY[j, 1])^2 + (XY[i, 2] - XY[j, 2])^2)))
        }
    }
    rad = max((.5 * rad, min((rad, .48 * near))))
    lab = J(p, 1, "")
    len = 1
    for (i = 1; i <= p; i++) {
        lab[i] = st_local(labstub + strofreal(at[i]))
        len    = max((len, udstrlen(lab[i])))
    }
    // points: 9 inches wide for 2(1 + 1.5 rad) units; a letter is about .55 of the text size wide
    size = 9 * 72 / (2 * (1 + 1.5 * rad)) * rad
    size = max((5, min((.57 * size, 1.7 * size / (.55 * len)))))

    ed = J(0, 6, .)
    for (i = 1; i < p; i++) {
        for (j = i + 1; j <= p; j++) {
            if (A[i, j] != 0) {
                ed = ed \ (XY[i, .], XY[j, .], A[i, j], dwlsmv_net_bin(A[i, j]))
            }
        }
    }
    a = 2 * pi() * (0::72) / 72
    P = J(0, 2, .)
    for (i = 1; i <= p; i++) {
        P = P \ (XY[i, 1] :+ rad * cos(a), XY[i, 2] :+ rad * sin(a)) \ (., .)
    }
    st_addobs(max((rows(ed), rows(P))))
    (void) st_addvar("double", ("x1", "y1", "x2", "y2", "w", "bin", "px", "py", "nx", "ny"))
    (void) st_addvar("str244", "lab")
    st_store((1, rows(ed)), ("x1", "y1", "x2", "y2", "w", "bin"), ed)
    st_store((1, rows(P)), ("px", "py"), P)
    st_store((1, p), ("nx", "ny"), XY)
    st_sstore((1, p), "lab", lab)

    st_local("rad", strofreal(rad, "%18.0g"))
    st_local("size", strofreal(size, "%6.2f"))
    st_local("ylo", strofreal(min(XY[., 2]) - 1.5 * rad, "%18.0g"))
    st_local("yhi", strofreal(max(XY[., 2]) + 1.5 * rad, "%18.0g"))
    bh = dwlsmv_net_behind(XY, A, rad)
    s  = ""
    for (i = 1; i <= min((3, rows(bh))); i++) {
        s = s + " " + invtokens(strofreal(at[bh[i, .]']'))
    }
    st_local("behind", strtrim(s))
    st_local("nbehind", strofreal(rows(bh)))
    st_matrix(pos, (at, XY))
}

// The width step of a link: 1 below .05, 2 below .10, ..., 18 for .85 and above.
real scalar dwlsmv_net_bin(real scalar a)
{
    return(min((18, floor(abs(a) * 20) + 1)))
}

end
