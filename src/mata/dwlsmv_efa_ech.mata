*! dwlsmv -- the start of an efa() block, part 2: the echelon rotation and the sign rule (dwlsmv_efa_ech)
*!
*! Spec 4.8, "The start of an efa() block", steps 3 and 4; derivation @sec-efa-start (ST5(a), ST6).
*! Written and executed under StataMP 18 on 2026-12-24 (D14e): tests/unit/test_efa_start.do.
*!
*!     real matrix dwlsmv_efa_ech(real matrix A)
*!
*! A: k x m loadings of a block, items in the ind line's order, factors in the factor line's order.
*! Returns A Q, Q orthogonal, with the k-th column exactly 0 on the first k - 1 items (the echelon
*! zeros of dwlsmv_m11_efa_canon()) and, in each column, the first free loading (item k, the anchor
*! dwlsmv_signcanon() uses) non-negative; an exact 0 is left. The sign rule makes the start the same
*! whatever signs the eigenvectors come with: those are arbitrary, and with outside starts off 0 the two
*! signs are two different starts (ST6(b)). It does not settle a tie between the m-th and the next
*! eigenvalue, where the start is not unique. It changes loadings only. dwlsmv_signcanon() must NOT be
*! used on the combined start instead: it also reflects the paths and covariances, which is a
*! symmetry, so the start would still depend on the arbitrary sign (ST6(c)).
*! Missing values in A, or a QR step that fails, give a k x m matrix of missing values.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

real matrix dwlsmv_efa_ech(real matrix A)
{
    real matrix L, Q, T
    real scalar j, m

    m = cols(A)
    if (missing(A) | rows(A) < m) {
        return(J(rows(A), m, .))
    }
    // U = the first m rows; U' = Q T with T upper triangular, so U Q = T' is lower triangular
    Q = J(0, 0, .)
    T = J(0, 0, .)
    qrd(A[1..m, .]', Q, T)
    L = A * Q
    if (missing(L)) {
        return(J(rows(A), m, .))
    }
    for (j = 1; j <= m; j++) {
        if (j > 1) {
            L[1..(j - 1), j] = J(j - 1, 1, 0)
        }
        if (L[j, j] < 0) {
            L[., j] = -L[., j]
        }
    }
    return(L)
}

end
