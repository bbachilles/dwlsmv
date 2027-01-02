*! dwlsmv -- itemscreen step 5: links and overlap scores (spec Module 12; derivation, Setting and SC6)
*!
*!     void dwlsmv_overlap(real matrix K, real matrix A, real matrix O)
*!
*! From a network K: A, the links a_jk = -k_jk / sqrt(k_jj k_kk), and O, the overlap scores
*!     |sum_u a_ju a_uk + a_jk| / (min(s_j, s_k) + 1 - |a_jk|),   s_j = sum_u |a_ju|,
*! 0 <= O < 1. Both p x p, exactly symmetric, diagonal 0. quadcross() and not cross(): the same score at any
*! number of processors.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

void dwlsmv_overlap(real matrix K, real matrix A, real matrix O)
{
    real matrix M
    real colvector d, s
    real scalar p

    p = rows(K)
    d = sqrt(diagonal(K))
    // the :+ 0 turns -0 into 0
    A = (-K :/ (d * d')) :+ 0
    _diag(A, 0)
    s = rowsum(abs(A))
    M = s * J(1, p, 1)
    M = M :* (M :<= M') + M' :* (M :> M')
    O = abs(quadcross(A, A) + A) :/ (M :+ (1 :- abs(A)))
    _diag(O, 0)
}

end
