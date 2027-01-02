*! dwlsmv -- the order of loadings under option sort of efa() (spec Module 12, Sorted loadings)
*!
*! Executed under StataMP 18 on 2026-12-30: tests/unit/test_efa_sort.do.
*!
*!     real colvector  dwlsmv_loadorder(real matrix L)
*!     real colvector  dwlsmv_listorder(real colvector l)
*!     void            dwlsmv_loadsort(string scalar ln, string scalar sn)
*!     real colvector  dwlsmv_ct_sortrows(real matrix pnum)
*!
*! dwlsmv_loadorder() gives the row order of a loading matrix: items grouped by the factor on which their
*! absolute loading is largest (the first such factor when exactly equal), factors in column order, the largest
*! absolute loading first within a factor. dwlsmv_listorder() orders one factor's list by absolute size. In both,
*! equal loadings keep the order of the rows, since the row number is the last key. Unrounded values are compared.
*!
*! dwlsmv_loadsort() puts the rows of the Stata matrix ln, and of sn unless "", in dwlsmv_loadorder()'s order of
*! ln, names included. dwlsmv_ct_sortrows() gives the order of dwlsmv_ct_plan()'s rows in which each block of
*! loadings (section rank 1, column 11) is ordered by the absolute estimate (column 3); every other row, and the
*! order of the blocks (column 9), stays. Display only: none of them reads or writes e().
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

real colvector dwlsmv_loadorder(real matrix L)
{
    real matrix A, K
    real scalar i, j, p, m

    A = abs(L)
    p = rows(A)
    m = cols(A)
    K = J(p, 3, .)
    for (i = 1; i <= p; i++) {
        K[i, 1] = 1
        for (j = 2; j <= m; j++) {
            if (A[i, j] > A[i, K[i, 1]]) {
                K[i, 1] = j
            }
        }
        K[i, 2] = -A[i, K[i, 1]]
        K[i, 3] = i
    }
    return(order(K, (1, 2, 3)))
}

real colvector dwlsmv_listorder(real colvector l)
{
    return(order((-abs(l), (1::rows(l))), (1, 2)))
}

void dwlsmv_loadsort(string scalar ln, string scalar sn)
{
    real matrix L, S
    real colvector o
    string matrix rl, cl, rs, cs

    L  = st_matrix(ln)
    rl = st_matrixrowstripe(ln)
    cl = st_matrixcolstripe(ln)
    o  = dwlsmv_loadorder(L)
    st_matrix(ln, L[o, .])
    st_matrixrowstripe(ln, rl[o, .])
    st_matrixcolstripe(ln, cl)
    if (sn != "") {
        S  = st_matrix(sn)
        rs = st_matrixrowstripe(sn)
        cs = st_matrixcolstripe(sn)
        st_matrix(sn, S[o, .])
        st_matrixrowstripe(sn, rs[o, .])
        st_matrixcolstripe(sn, cs)
    }
}

real colvector dwlsmv_ct_sortrows(real matrix pnum)
{
    real matrix K
    real scalar r

    if (rows(pnum) == 0) {
        return(J(0, 1, .))
    }
    K = (pnum[., 9], J(rows(pnum), 1, 0), (1::rows(pnum)))
    for (r = 1; r <= rows(pnum); r++) {
        if (pnum[r, 11] == 1) {
            K[r, 2] = -abs(pnum[r, 3])
        }
    }
    return(order(K, (1, 2, 3)))
}

end
