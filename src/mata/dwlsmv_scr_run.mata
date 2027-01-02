*! dwlsmv -- itemscreen's calculation, from the data to the stored results (spec Module 12, Item screening)
*!
*!     void dwlsmv_scr_run(string scalar items, string scalar touse, string rowvector out)
*!
*! Called by itemscreen.ado under capture noisily, on a checked sample. Recodes the categories (D9: the sorted
*! distinct values of an item become 0..K-1, as dwlsmv_m11_stage1() does), then steps 1 to 6. out names the
*! Stata matrices filled: R, Rstatus, R_smooth, links, overlap, pairs, info, keep. R_smooth is made only when
*! the matrix was smoothed, pairs only when a pair is listed. info is 1 x 10: penalty, its number, gamma, EBIC,
*! certificate, smallest eigenvalue of R, smoothed 0/1, smoothing steps, then the two items with the highest
*! score among the pairs not at the bound (0, 0 if there is none). keep is dwlsmv_scr_corr()'s E.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

void dwlsmv_scr_run(string scalar items, string scalar touse, string rowvector out)
{
    string rowvector nm
    string matrix st
    real matrix X, Y, R, S, E, T, K, A, O, P
    real colvector k, u, x, r
    real rowvector info, top
    real scalar p, i, j, h, low, steps, smooth, most

    nm = tokens(items)
    p  = cols(nm)
    X  = st_data(., nm, touse)
    Y  = J(rows(X), p, 0)
    k  = J(p, 1, 0)
    for (j = 1; j <= p; j++) {
        x = X[., j]
        u = uniqrows(x)
        r = J(rows(x), 1, 0)
        for (h = 2; h <= rows(u); h++) {
            r = r + (x :>= u[h])
        }
        Y[., j] = r
        k[j]    = rows(u)
    }

    R = S = E = J(0, 0, .)
    dwlsmv_scr_corr(Y, k, nm, R, S, E)

    low    = min(symeigenvalues(R))
    smooth = (low <= epsilon(1))
    steps  = 0
    T      = R
    if (smooth) {
        T = dwlsmv_nearcorr(R, steps)
    }
    info = J(1, 5, .)
    K    = dwlsmv_netpath(T, rows(Y), info)
    A = O = J(0, 0, .)
    dwlsmv_overlap(K, A, O)
    P = dwlsmv_scr_pairs(R, S, O)
    if (rows(P)) {
        P = P, dwlsmv_scr_tied(P, dwlsmv_scr_pearson(Y), O, S, rows(Y))[., 4]
    }

    top  = (0, 0)
    most = -1
    for (i = 1; i < p; i++) {
        for (j = i + 1; j <= p; j++) {
            if (S[i, j] != 2) {
                if (O[i, j] > most) {
                    most = O[i, j]
                    top  = (i, j)
                }
            }
        }
    }

    st = (J(p, 1, ""), nm')
    dwlsmv_scr_put(out[1], R, st)
    dwlsmv_scr_put(out[2], S, st)
    if (smooth) {
        dwlsmv_scr_put(out[3], T, st)
    }
    dwlsmv_scr_put(out[4], A, st)
    dwlsmv_scr_put(out[5], O, st)
    if (rows(P)) {
        st_matrix(out[6], P)
        st_matrixcolstripe(out[6], (J(7, 1, ""), ("item1" \ "item2" \ "overlap" \ "corr" \ "level" \ "bound" \ "tied")))
    }
    st_matrix(out[7], (info, low, smooth, steps, top))
    dwlsmv_scr_put(out[8], E, st)
}

void dwlsmv_scr_put(string scalar name, real matrix M, string matrix st)
{
    st_matrix(name, M)
    st_matrixrowstripe(name, st)
    st_matrixcolstripe(name, st)
}

end
