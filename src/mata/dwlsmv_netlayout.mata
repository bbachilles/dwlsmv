*! dwlsmv -- the layout of a network graph (spec Module 12, The graph)
*!
*!     real matrix dwlsmv_netlayout(real matrix A, | real scalar starts, real scalar iters)
*!
*! p x 2 coordinates of the items in the largest absolute coordinate 1, centered, the wider axis first. A holds
*! the links of the items drawn, items without links left out by the caller. Force-directed (every pair of
*! circles is pushed apart, linked ones are pulled together by the size of the link), from 60 random starts of
*! 300 steps; the start is kept whose links pass farthest from the circles they do not join. That is the trial's
*! layout (stata-trial, 2026-12-26) with the spec's changes: the links are rounded to 4 decimals, so that
*! differences in the last digits between machines do not reach it; when the items are not one connected group
*! by the rounded links, all are also pulled to the center with a force of 2 times their distance from it; and
*! each axis is reflected so that its item with the largest absolute coordinate, the first in a tie, is positive.
*! Uses runiform(): the caller sets the seed and restores the user's random-number state.
*!
*!     real scalar dwlsmv_net_connected(real matrix A)
*!     real matrix dwlsmv_net_behind(real matrix XY, real matrix A, real scalar rad)
*!
*! 1 if the links join all items into one group; and the links that pass behind the circle, of radius rad, of an
*! item they do not join, one per row: item, item, the item passed, sorted by how close the link comes.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

real matrix dwlsmv_netlayout(real matrix A, | real scalar starts, real scalar iters)
{
    real matrix L, XY, B, D, F, dx, dy, V, ed
    real colvector len, top
    real rowvector ev
    real scalar p, ns, ni, s, t, i, j, best, m, step, pull

    ns = (args() < 2 ? 60 : starts)
    ni = (args() < 3 ? 300 : iters)
    p  = rows(A)
    L  = round(abs(A), .0001)
    ed = J(0, 2, .)
    for (i = 1; i < p; i++) {
        for (j = i + 1; j <= p; j++) {
            if (L[i, j] != 0) {
                ed = ed \ (i, j)
            }
        }
    }
    pull = (dwlsmv_net_connected(L) ? 0 : 2)
    best = -1
    B    = J(p, 2, 0)
    for (s = 1; s <= ns; s++) {
        XY = (runiform(p, 2) :- .5) * sqrt(p)
        for (t = 1; t <= ni; t++) {
            step = sqrt(p) * (1 - (t - 1) / ni) / 5
            dx   = XY[., 1] * J(1, p, 1) - J(p, 1, 1) * XY[., 1]'
            dy   = XY[., 2] * J(1, p, 1) - J(p, 1, 1) * XY[., 2]'
            D    = sqrt(dx :^ 2 + dy :^ 2) + I(p)
            F    = 1 :/ D :^ 2 - 4 * L :* D
            F    = (rowsum(dx :* F), rowsum(dy :* F)) - pull * XY
            len  = sqrt(rowsum(F :^ 2)) :+ 1e-12
            XY   = XY + F :* (rowmin((len, J(p, 1, step))) :/ len)
        }
        // missing when no link has a third item to pass; then the first start is kept
        m = dwlsmv_net_clearance(XY, ed) / max(colmax(XY) - colmin(XY))
        if (m > best) {
            best = m
            B    = XY
        }
    }
    B = B :- mean(B)
    V = ev = .
    symeigensystem(quadcross(B, B), V, ev)
    B = B * V
    B = B / max(abs(B))
    for (j = 1; j <= 2; j++) {
        // 1e-9: items that tie but for rounding count as tied
        top = selectindex(abs(B[., j]) :>= max(abs(B[., j])) - 1e-9)
        if (B[top[1], j] < 0) {
            B[., j] = -B[., j]
        }
    }
    return(B)
}

// The smallest distance between a link and the center of an item it does not join; missing if there is none.
real scalar dwlsmv_net_clearance(real matrix XY, real matrix ed)
{
    real scalar e, m

    m = .
    for (e = 1; e <= rows(ed); e++) {
        m = min((m, min(dwlsmv_net_passing(XY, ed[e, 1], ed[e, 2]))))
    }
    return(m)
}

// The distance from every item to the link between items i and j; missing for i and j themselves.
real colvector dwlsmv_net_passing(real matrix XY, real scalar i, real scalar j)
{
    real matrix r
    real rowvector d
    real colvector t

    d = XY[j, .] - XY[i, .]
    r = XY :- XY[i, .]
    t = (r * d') / (d * d')
    t = t :* (t :> 0)
    t = t :* (t :< 1) + (t :>= 1)
    t = sqrt(rowsum((r - t * d) :^ 2))
    t[i] = .
    t[j] = .
    return(t)
}

real scalar dwlsmv_net_connected(real matrix A)
{
    real colvector on, was

    on    = J(rows(A), 1, 0)
    on[1] = 1
    do {
        was = on
        on  = ((on + (A :!= 0) * on) :> 0)
    } while (sum(on) > sum(was))
    return(sum(on) == rows(A))
}

real matrix dwlsmv_net_behind(real matrix XY, real matrix A, real scalar rad)
{
    real matrix out
    real colvector d
    real scalar p, i, j, k

    p   = rows(A)
    out = J(0, 4, .)
    for (i = 1; i < p; i++) {
        for (j = i + 1; j <= p; j++) {
            if (A[i, j] != 0) {
                d = dwlsmv_net_passing(XY, i, j)
                for (k = 1; k <= p; k++) {
                    if (d[k] < rad) {
                        out = out \ (i, j, k, d[k])
                    }
                }
            }
        }
    }
    if (rows(out) == 0) {
        return(J(0, 3, .))
    }
    if (rows(out) > 1) {
        out = sort(out, (4, 1, 2, 3))
    }
    return(out[., (1, 2, 3)])
}

end
