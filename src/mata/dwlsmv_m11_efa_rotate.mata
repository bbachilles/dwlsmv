*! dwlsmv -- Module 11: rotate the fitted EFA block and build its e() (0.3.0, Unit 6; release C, unit C5)
*!
*! Release C form (session 13, unit C5: the whole table) executed under StataMP 18 on 2026-12-07:
*! tests/unit/test_esem_rotate.do. The 0.3.0 form (pure block) was executed under StataMP 18 on
*! 2026-10-29: tests/unit/test_efa_surface.do.
*!
*!     void dwlsmv_m11_efa_rotate(string scalar bn, string scalar canon,
*!                                string scalar epsilon, string scalar rstarts,
*!                                string scalar newbn, string scalar lamn,
*!                                string scalar phin, string scalar efalist)
*!
*! bn is the Stata matrix dwlsmv_m11_fit() filled from the echelon fit
*! (dwlsmv_m11_efa_canon()'s text, canon): EVERY table row, fixed ones included (the echelon
*! anchors, fixed 0, and the within-block covariances, fixed 0, are columns of bn). Reads A
*! (Phi = I) from bn's block loadings, rotates it with dwlsmv_geomin(), and fills:
*!
*!     newbn  e(b), in three groups, each in bn's order: (1) every loading y:F, the block's
*!            rotated and every outside loading unchanged; (2) every other row but the block's
*!            variances: the rotated paths G:F from the block, the factor correlations
*!            /cov(F,G) of the block, the rotated covariances /cov(F,G) of a block factor
*!            with an exogenous outside factor, then every outside path, variance, covariance
*!            and residual covariance /cov(e.y1,e.y2) unchanged; (3) the thresholds /y:cutk
*!            unchanged. For a pure block that is release A's e(b) exactly: loadings, the
*!            factor correlations, thresholds. The block's variances (fixed at 1) are not
*!            posted (spec Module 12, Gate C: e(b) gains no new names). The covariance e(V) is
*!            NOT built here: dwlsmv_m11_efa_se(), called by dwlsmv.ado after this routine.
*!     lamn   e(Lambda_b1), (block items) x m: rows the block's items in the indicator line's
*!            order, shared items included, columns the factors of efa(); for a pure block
*!            every indicator
*!     phin   e(Phi_b1), m x m
*!
*! and the locals rot_starts, rot_converged, rot_minima, rot_atbest, rot_Q,
*! rot_gpnorm, rot_eps, rot_gap (dwlsmv_geomin()'s info, in order). Rotated
*! column k carries the k-th factor name of efa(): the rotation
*! defines columns only up to sign and order, which dwlsmv_geomin() fixes.
*!
*! The whole table (release C, derivation ES1(a); M = T', T the final dwlsmv_geomin() matrix with
*! the sign and the order applied, so Lambda = A (M)^-1, Phi = M M'): the block items' loadings
*! A (Phi = I) become A M^-1; the paths B_oe from the block to the outside factors become
*! B_oe M^-1; the covariances Psi_eo of the block with the exogenous outside factors become
*! M Psi_eo; nothing else moves (the outside loadings, a shared item's included, the outside
*! paths, variances and covariances, the thresholds, every residual covariance). A is p_e x m:
*! the items with a loading row on the block, shared items included, in the indicator line's
*! order, outside items not rows of A; key 1 of the column order counts positions among them.
*! The unrotated B_oe and Psi_oe = Psi_eo' go to dwlsmv_geomin() as key 5's data. The block is
*! the factors of efa() in the factor line's order (the order of the echelon anchors); the
*! rotated column named by the k-th name of efa() is the k-th rotated column (release A's rule).
*!
*! epsilon "" means Mplus's rule (.0001 / .001 / .01 at m = 2 / 3 / >= 4, m the block's); rstarts
*! "" means 30. dwlsmv.ado has already checked both.
*!
*! Release D, session D11a, executed under StataMP 18 on 2026-12-18: tests/unit/
*! test_esem_mb_rotate.do (159 of 159), and the K = 1 gate (every e() result of 12 single-block
*! fits bit-identical to 0.9.0's, a hex dump; a 1e-7 relative eps mutant changes it): the body above is now
*! dwlsmv_m11_efa_rot1(), one block inside the whole table, and dwlsmv_m11_efa_rotate() calls the
*! loop dwlsmv_m11_efa_rotloop() with K = 1, so every 0.9.0 result is produced by the same
*! operations. Several blocks:
*!
*!     void dwlsmv_m11_efa_rotate_mb(string scalar bn, string scalar canon, string scalar blocks,
*!                                   string scalar epslist, string scalar rstarts,
*!                                   string scalar newbn, string scalar lamstem,
*!                                   string scalar phistem, string scalar infon)
*!
*! blocks is the block list "F1 F2 | F3 F4" (G-canon; blocks b1..bK in its order); epslist ""
*! (Mplus's rule for every block, by each block's own m) or K tokens, "." for the rule; rstarts as
*! above, for every block. The blocks are rotated one after another (derivation Result ES-MBS:
*! under I1 the joint rotation is K independent rotations, so the multistart costs the sum of the
*! blocks' starts, never a product). Block k sees every other factor as outside: its paths from
*! block k and covariances with it are carried by M_k, so a cross-block covariance ends as
*! M_k Psi_kl M_l'. Key 5 of block k reads the outside factors and the EARLIER blocks only
*! (G-key, owner 2026-12-14). Fills newbn (as above), lamstem<k> and phistem<k> (block k's Lambda
*! and Phi, k = 1..K) and infon (K x 8: rows b1..bK, columns starts converged minima atbest Q
*! gpnorm eps gap, block k's dwlsmv_geomin() info: minima and near-ties are per block, never one
*! joint count, owner 2026-12-14). Locals rot_stage and rot_block (the block an abort came from)
*! and rot_inadm (D12a: a list, one 0/1 per block rotated so far, in block order; D11a's loop let
*! each block overwrite it, so only the last block counted; block k's entry is 1 when an item of
*! block k has a FULL communality (Lambda Phi Lambda')_jj above 1, dwlsmv_admissible()'s row 1,
*! owner 2026-12-19, decision 6(d); before, the block's own sum of squares). The best start of each block is dwlsmv_geomin()'s rule, unchanged
*! (owner, 2026-12-18).
*!
*! Release D, session D13b (2026-12-21): PREDICTED blocks (derivation ES-MB5, ES-MB6; spec Module 12,
*! *Release D*, Rotation and ES6). A block is predicted when a path leads into its factors. Its Psi_kk is
*! then the DISTURBANCE covariance (unit diagonal), and that is what the rotation normalizes and what
*! phistem<k> returns, never the derived total-factor matrix Phi_kk (dwlsmv_m11_efa_total() builds e(Phi_bk)
*! and e(Psi_bk) from it, D13c). The table: B_e_k,o becomes M_k B_e_k,o, a path between blocks ends as M_k B_kl M_l^-1 (each
*! block's turn applies its own side), a covariance of two disturbances as before. Key 5 of a predicted
*! block reads three groups, not two (ES6): its paths in, its paths out, its covariances, all with the rows
*! of dwlsmv_m11_efa_key5rows(). dwlsmv_geomin() takes only the last two, so a predicted block is rotated
*! without key 5 data and dwlsmv_m11_efa_key5ord() applies key 5 afterwards; every other block's call is
*! unchanged. A path within a block, and a covariance of one exogenous factor with one error term, are
*! internal errors.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

// position of x in v, 0 if absent
real scalar dwlsmv_m11_efa_pos(string rowvector v, string scalar x)
{
    real rowvector k

    k = selectindex(v :== x)
    if (length(k) == 0) {
        return(0)
    }
    return(k[1])
}

// the two ends of a psi name, "var(a)" or "cov(a,z)", with any "e." prefix removed:
// row 1 the ends, row 2 "1" where the end had the prefix (an endogenous factor's error term)
string matrix dwlsmv_m11_efa_psiends(string scalar nm)
{
    string scalar inner, a, z
    real scalar c, ea, ez

    inner = substr(nm, 5, strlen(nm) - 5)
    c     = strpos(inner, ",")
    if (c == 0) {
        a = inner
        z = inner
    }
    else {
        a = substr(inner, 1, c - 1)
        z = substr(inner, c + 1, .)
    }
    ea = (substr(a, 1, 2) == "e.")
    ez = (substr(z, 1, 2) == "e.")
    if (ea) {
        a = substr(a, 3, .)
    }
    if (ez) {
        z = substr(z, 3, .)
    }
    return((a, z \ strofreal(ea), strofreal(ez)))
}

// key 5's rows for one block (spec Module 12, ES6 under G-key): positions in outf (the factors
// outside the block, in the factor line's order) of the factors in no other block, in outf's
// order, then of the EARLIER blocks' factors in the order of earlier (declaration order: block by
// block, each block's factors in its efa() order, which after its rotation is its posted column
// order, the k-th rotated column carrying the k-th name); a factor of a later block is never
// read. 1 x 0 when nothing is kept (preallocated, no select()). With earlier and later empty: 1..no.
// outf is a MATRIX: dwlsmv_m11_efa_rot1() builds it with select(), which gives 0 x 0, not 1 x 0,
// when every factor is in the block, and 0 x 0 is refused as a rowvector (rc 3202; found by the
// K = 1 gate on a one-factor pure block, 2026-12-18). Only cols(outf) and, when an earlier block
// exists (so outf is a nonempty row), its entries are read.
real rowvector dwlsmv_m11_efa_key5rows(string matrix outf, string rowvector earlier,
                                       string rowvector later)
{
    real rowvector ke
    real scalar j, k, ne, no

    no = cols(outf)
    ke = J(1, no, 0)
    ne = 0
    for (j = 1; j <= no; j++) {
        if (!anyof(later, outf[j]) & !anyof(earlier, outf[j])) {
            ne++
            ke[ne] = j
        }
    }
    for (j = 1; j <= cols(earlier); j++) {
        k = dwlsmv_m11_efa_pos(outf, earlier[j])
        if (k == 0) {
            errprintf("dwlsmv: %s of an earlier block is not a factor of the table\n", earlier[j])
            _error(3498, "dwlsmv: internal error, an earlier block factor is not in the table")
        }
        ne++
        ke[ne] = k
    }
    if (ne == 0) {
        return(J(1, 0, .))
    }
    return(ke[1..ne])
}

// Key 5 for a PREDICTED block (spec Module 12, ES6 under G-key; release D, D13b). L, Phi: the block's solution
// already in the order of keys 1-4. Bin (n x m): the rotated paths INTO the block, transposed (row g: from
// factor g); Bout (n x m): the rotated paths out of it; Q (n x m): the rotated covariances; rows as
// dwlsmv_m11_efa_key5rows() orders them. Returns the order of the columns: among the arrangements tied in keys
// 1-4, which are exactly those that leave L and Phi's strict lower triangle (key 4's reading) unchanged, the one whose (Bin's columns, then Bout's, then
// Q's, each read down its rows) is lexicographically largest. Without identical neighbouring columns: 1..m.
real rowvector dwlsmv_m11_efa_key5ord(real matrix L, real matrix Phi, real matrix Bin, real matrix Bout,
                                      real matrix Q)
{
    real scalar m, j, tie
    real rowvector ord, best, v, bv
    real colvector pc
    transmorphic info

    m    = cols(L)
    best = 1..m
    if (m < 2 | rows(Bin) == 0) {
        return(best)
    }
    if (rows(Bout) != rows(Bin) | rows(Q) != rows(Bin) | cols(Bin) != m | cols(Bout) != m | cols(Q) != m) {
        _error(3498, "dwlsmv: internal error, the key 5 data do not conform")
    }
    if (missing(Bin) | missing(Bout) | missing(Q)) {
        _error(3498, "dwlsmv: internal error, a missing value in the key 5 data")
    }
    // identical columns are neighbours after keys 1-3
    tie = 0
    for (j = 1; j < m; j++) {
        if (all(L[., j] :== L[., j + 1])) {
            tie = 1
        }
    }
    if (!tie) {
        return(best)
    }
    bv   = (vec(Bin) \ vec(Bout) \ vec(Q))'
    info = cvpermutesetup((1::m))
    while ((pc = cvpermute(info)) != J(0, 1, .)) {
        ord = pc'
        if (any(L[., ord] :!= L) | any(dwlsmv_geomin_philow(Phi[ord, ord]) :!= dwlsmv_geomin_philow(Phi))) {
            continue
        }
        v = (vec(Bin[., ord]) \ vec(Bout[., ord]) \ vec(Q[., ord]))'
        if (dwlsmv_geomin_lexcmp(v, bv) < 0) {
            bv   = v
            best = ord
        }
    }
    return(best)
}

// each indicator's FULL communality (Lambda Phi Lambda')_jj, in ind's order, from a whole table
// (b, stp) that holds every row, fixed ones included: Lambda from the loadings y:F, B from the
// paths F:G (row F, column G), Psi from the factor variances and covariances (an "e." end is the
// factor's disturbance), Phi = (I - B)^-1 Psi (I - B)^-T: dwlsmv_admissible()'s row 1, whose
// Theta_jj is 1 minus this. Thresholds and residual covariances do not enter. A singular I - B
// gives missing values, which dwlsmv_admissible() also leaves unflagged (release D, D12a, owner
// 2026-12-19, decision 6(d)).
real colvector dwlsmv_m11_efa_comm(real rowvector b, string matrix stp, string rowvector fac,
                                   string rowvector ind)
{
    string matrix pe
    real matrix Lam, Bm, Psi, Ai, Phi
    real scalar i, r, c, nf

    nf  = cols(fac)
    Lam = J(cols(ind), nf, 0)
    Bm  = J(nf, nf, 0)
    Psi = J(nf, nf, 0)
    for (i = 1; i <= cols(b); i++) {
        if (stp[i, 1] == "/") {
            pe = dwlsmv_m11_efa_psiends(stp[i, 2])
            r  = dwlsmv_m11_efa_pos(fac, pe[1, 1])
            c  = dwlsmv_m11_efa_pos(fac, pe[1, 2])
            if (r > 0 & c > 0) {
                Psi[r, c] = b[i]
                Psi[c, r] = b[i]
            }
        }
        else {
            c = dwlsmv_m11_efa_pos(fac, stp[i, 2])
            if (c > 0) {
                r = dwlsmv_m11_efa_pos(ind, stp[i, 1])
                if (r > 0) {
                    Lam[r, c] = b[i]
                }
                else {
                    r = dwlsmv_m11_efa_pos(fac, stp[i, 1])
                    if (r > 0) {
                        Bm[r, c] = b[i]
                    }
                }
            }
        }
    }
    Ai = luinv(I(nf) - Bm)
    if (missing(Ai)) {
        return(J(cols(ind), 1, .))
    }
    Phi = Ai * Psi * Ai'
    return(rowsum((Lam * Phi) :* Lam))
}

// ONE block of the loop (release D, D11a): rotates the block lab (its efa() names) inside the
// whole table (b, stp) and REPLACES b and stp by the result, in newbn's three groups (the
// block's variances dropped). Every other factor, other blocks' included, is an outside factor:
// its paths from the block and covariances with the block are carried by M (B_oe M^-1, M Psi_eo), and so
// are its paths INTO the block (M B_eo; a predicted block, D13b),
// so a covariance between two blocks, rotated by each block in turn, ends as M_k Psi_kl M_l'.
// earlier, later: the factors of the EARLIER and LATER blocks, each in declaration order. Key 5's
// data (G-key, spec ES6): the outside factors in no block, in the factor line's order, then the
// earlier blocks' factors; a later block's rows are left out of key 5, never out of the
// transformation. epsin missing: Mplus's rule by this block's m. Returns L (rows bi), Phi, info
// (dwlsmv_geomin()'s). With earlier and later empty this is the release C routine's body. h: every
// indicator's full communality in ind's order, from the ECHELON table (the loop computes it once:
// a rotated block's variances are dropped from the table, so a later block cannot recompute it).
void dwlsmv_m11_efa_rot1(real rowvector b, string matrix stp, string rowvector fac,
                         string rowvector ind, string rowvector lab, string rowvector earlier,
                         string rowvector later, real colvector h,
                         real scalar epsin, real scalar ns, real matrix L, real matrix Phi,
                         string rowvector bi, real rowvector info)
{
    string rowvector blk, outf
    string colvector s1, s2
    string matrix nst, pe
    string scalar e1, e2
    real rowvector nb, isb, ke
    real colvector kind, ri
    real matrix A, Tb, B0, Q0, C0, Brot, Prot, Crot
    real rowvector ord
    real scalar i, j, k, g, p, m, no, eps, n, ablk, zblk, kg, c1, c2, ne, ia, hj, isp

    // which stage an abort came from, for dwlsmv.ado: only an abort inside
    // dwlsmv_geomin() (its arguments are already valid) is non-convergence
    st_local("rot_stage", "read")

    // the block: the factors of efa(), in the factor line's order; the outside factors: the rest
    isb = J(1, cols(fac), 0)
    for (k = 1; k <= cols(fac); k++) {
        isb[k] = anyof(lab, fac[k])
    }
    blk  = select(fac, isb)
    outf = select(fac, !isb)
    m    = cols(blk)
    no   = cols(outf)
    if (m < 1) {
        _error(3498, "dwlsmv: internal error, the EFA block has no factor")
    }

    // classify every column of bn
    //   1 block loading   2 outside loading   3 path block -> outside factor   4 other path
    //   5 threshold   6 block variance (dropped)   7 covariance of two block factors
    //   8 covariance of a block factor with an outside factor (both exogenous, or both error terms)
    //   9 other variance or covariance   10 residual covariance
    //   12 path outside factor -> block (a predicted block; numbered as in dwlsmv_m11_efa_se_kind())
    // ri: kind 1 the item's row in A (filled below), 3, 8 and 12 the outside factor's position;
    // s1, s2: the block factor name(s) of kinds 1, 3, 7, 8, 12
    kind = J(cols(b), 1, 0)
    ri   = J(cols(b), 1, 0)
    s1   = J(cols(b), 1, "")
    s2   = J(cols(b), 1, "")
    for (i = 1; i <= cols(b); i++) {
        e1 = stp[i, 1]
        e2 = stp[i, 2]
        if (e1 == "/") {
            pe = dwlsmv_m11_efa_psiends(e2)
            if (anyof(ind, pe[1, 1])) {
                kind[i] = 10
            }
            else {
                ablk = anyof(blk, pe[1, 1])
                zblk = anyof(blk, pe[1, 2])
                if (substr(e2, 1, 4) == "var(") {
                    kind[i] = (ablk ? 6 : 9)
                }
                else if (ablk & zblk) {
                    kind[i] = 7
                    s1[i]   = pe[1, 1]
                    s2[i]   = pe[1, 2]
                }
                else if (ablk | zblk) {
                    // a block factor with an outside one: both exogenous, or both disturbances. An
                    // exogenous factor cannot covary with an error term (sem refuses it, Gate C D4)
                    if (pe[2, 1] != pe[2, 2]) {
                        errprintf("dwlsmv: %s is a covariance of an exogenous factor with an error term\n", e2)
                        _error(3498, "dwlsmv: internal error, an exogenous factor covaries with an error term")
                    }
                    kind[i] = 8
                    s1[i]   = (ablk ? pe[1, 1] : pe[1, 2])
                    ri[i]   = dwlsmv_m11_efa_pos(outf, (ablk ? pe[1, 2] : pe[1, 1]))
                }
                else {
                    kind[i] = 9
                }
            }
        }
        else if (substr(e1, 1, 1) == "/") {
            if (substr(e2, 1, 3) != "cut") {
                errprintf("dwlsmv: e(b) column %s:%s is not classified\n", e1, e2)
                _error(3498, "dwlsmv: internal error, an e(b) column is not classified")
            }
            kind[i] = 5
        }
        else if (anyof(ind, e1)) {
            if (anyof(blk, e2)) {
                kind[i] = 1
                s1[i]   = e2
            }
            else if (anyof(outf, e2)) {
                kind[i] = 2
            }
            else {
                errprintf("dwlsmv: e(b) column %s:%s is not classified\n", e1, e2)
                _error(3498, "dwlsmv: internal error, an e(b) column is not classified")
            }
        }
        else if (anyof(fac, e1)) {
            if (anyof(blk, e1)) {
                if (anyof(blk, e2)) {
                    errprintf("dwlsmv: e(b) column %s:%s is a path within the block\n", e1, e2)
                    _error(3498, "dwlsmv: internal error, a path within the block")
                }
                kind[i] = 12
                s1[i]   = e1
                ri[i]   = dwlsmv_m11_efa_pos(outf, e2)
                if (ri[i] == 0) {
                    errprintf("dwlsmv: e(b) column %s:%s is not classified\n", e1, e2)
                    _error(3498, "dwlsmv: internal error, an e(b) column is not classified")
                }
            }
            else if (anyof(blk, e2)) {
                kind[i] = 3
                s1[i]   = e2
                ri[i]   = dwlsmv_m11_efa_pos(outf, e1)
            }
            else {
                kind[i] = 4
            }
        }
        else {
            errprintf("dwlsmv: e(b) column %s:%s is not classified\n", e1, e2)
            _error(3498, "dwlsmv: internal error, an e(b) column is not classified")
        }
    }

    // the block's items: those with a loading row on the first block factor (fixed 0 anchors are
    // rows), in the indicator line's order; A's rows are these only
    bi = J(1, 0, "")
    for (j = 1; j <= cols(ind); j++) {
        for (i = 1; i <= cols(b); i++) {
            if (kind[i] == 1) {
                if (stp[i, 1] == ind[j]) {
                    if (s1[i] == blk[1]) {
                        bi = bi, ind[j]
                    }
                }
            }
        }
    }
    p = cols(bi)

    A  = J(p, m, .)
    B0 = J(no, m, 0)
    Q0 = J(no, m, 0)
    C0 = J(no, m, 0)
    for (i = 1; i <= cols(b); i++) {
        if (kind[i] == 1) {
            j = dwlsmv_m11_efa_pos(bi, stp[i, 1])
            k = dwlsmv_m11_efa_pos(blk, s1[i])
            if (j == 0) {
                errprintf("dwlsmv: %s loads on %s but not on %s\n", stp[i, 1], s1[i], blk[1])
                _error(3498, "dwlsmv: internal error, an item loads on some block factors only")
            }
            ri[i]   = j
            A[j, k] = b[i]
        }
        else if (kind[i] == 3) {
            B0[ri[i], dwlsmv_m11_efa_pos(blk, s1[i])] = b[i]
        }
        else if (kind[i] == 8) {
            Q0[ri[i], dwlsmv_m11_efa_pos(blk, s1[i])] = b[i]
        }
        else if (kind[i] == 12) {
            C0[ri[i], dwlsmv_m11_efa_pos(blk, s1[i])] = b[i]
        }
    }
    if (missing(A)) {
        _error("dwlsmv: internal error, a loading of the EFA block is not in e(b)")
    }

    // set before rotating, so dwlsmv.ado can say it if the rotation fails: an item of THIS block
    // whose FULL communality (Lambda Phi Lambda')_jj, over the whole model, exceeds 1
    // (dwlsmv_m11_efa_comm(): dwlsmv_admissible()'s row 1, Theta_jj < 0). Owner, 2026-12-19
    // (D12a, decision 6(d)): not this block's sum of squares, which misses an item shared with
    // another block or an outside factor and ignores the cross covariances; a shared item flags
    // every block it belongs to. h is computed once, by the loop, from the echelon table: the
    // communality is invariant under the rotations, but a rotated block's fixed unit variances
    // leave the table, so a later block cannot read it from the current one (seen 2026-12-19).
    // rot_inadm is a list, one 0/1 per block rotated so far (release D, D12a: the loop clears it
    // first and each block appends its own, so no block overwrites another's; at K = 1 it is
    // "0" or "1" as before)
    ia = 0
    for (j = 1; j <= p; j++) {
        hj = h[dwlsmv_m11_efa_pos(ind, bi[j])]
        if (!missing(hj)) {
            if (hj > 1) {
                ia = 1
            }
        }
    }
    st_local("rot_inadm", strtrim(st_local("rot_inadm") + " " + strofreal(ia)))

    eps = (missing(epsin) ? (m == 2 ? 1e-4 : (m == 3 ? 1e-3 : 1e-2)) : epsin)
    // key 5's rows (spec Module 12, ES6 under G-key): the outside factors that are in no other
    // block, in the factor line's order, then the EARLIER blocks' factors in declaration order;
    // a later block's factors are not read (dwlsmv_m11_efa_key5rows())
    ke = dwlsmv_m11_efa_key5rows(outf, earlier, later)
    ne = cols(ke)
    isp = any(kind :== 12)
    st_local("rot_stage", "rotate")
    if (isp) {
        // a predicted block: keys 1-4 in dwlsmv_geomin(), then key 5 with its three groups (ES6)
        L = dwlsmv_geomin(A, eps, ns, Phi, info, ., Tb)
        if (ne > 0) {
            ord = dwlsmv_m11_efa_key5ord(L, Phi, C0[ke[1..ne], .] * Tb, B0[ke[1..ne], .] * luinv(Tb'),
                                         Q0[ke[1..ne], .] * Tb)
            L   = L[., ord]
            Phi = Phi[ord, ord]
            Tb  = Tb[., ord]
        }
    }
    else if (no > 0 & ne > 0) {
        // the final T and key 5's data (the unrotated B_oe and Psi_oe, rows ke); maxit missing =
        // default
        L = dwlsmv_geomin(A, eps, ns, Phi, info, ., Tb, B0[ke[1..ne], .], Q0[ke[1..ne], .])
    }
    else if (no > 0) {
        // every outside factor is in a later block: the final T, no key 5 data (n_o = 0 rows)
        L = dwlsmv_geomin(A, eps, ns, Phi, info, ., Tb, J(0, m, .), J(0, m, .))
    }
    else {
        L = dwlsmv_geomin(A, eps, ns, Phi, info)
    }
    st_local("rot_stage", "post")

    // the paths and the covariances of the block with the outside factors, M = T'
    if (no > 0) {
        Brot = B0 * luinv(Tb')
        Prot = Tb' * Q0'
        Crot = Tb' * C0'
    }

    // newbn: the three groups, each in bn's order; the block's variances are dropped
    n   = 0
    nb  = J(1, cols(b), .)
    nst = J(cols(b), 2, "")
    for (g = 1; g <= 3; g++) {
        for (i = 1; i <= cols(b); i++) {
            if (kind[i] == 6) {
                continue
            }
            kg = 2
            if (kind[i] <= 2) {
                kg = 1
            }
            else if (kind[i] == 5) {
                kg = 3
            }
            if (kg != g) {
                continue
            }
            n++
            nst[n, .] = stp[i, .]
            nb[n]     = b[i]
            if (kind[i] == 1) {
                nb[n] = L[ri[i], dwlsmv_m11_efa_pos(lab, s1[i])]
            }
            else if (kind[i] == 7) {
                c1    = dwlsmv_m11_efa_pos(lab, s1[i])
                c2    = dwlsmv_m11_efa_pos(lab, s2[i])
                nb[n] = Phi[c1, c2]
            }
            else if (kind[i] == 3) {
                nb[n] = Brot[ri[i], dwlsmv_m11_efa_pos(lab, s1[i])]
            }
            else if (kind[i] == 8) {
                nb[n] = Prot[dwlsmv_m11_efa_pos(lab, s1[i]), ri[i]]
            }
            else if (kind[i] == 12) {
                nb[n] = Crot[dwlsmv_m11_efa_pos(lab, s1[i]), ri[i]]
            }
        }
    }
    b   = nb[1, 1..n]
    stp = nst[1..n, .]
}

// post one block's Lambda (rows bi, columns lab) and Phi under the Stata names lamn, phin
void dwlsmv_m11_efa_rotpost(string scalar lamn, string scalar phin, real matrix L,
                            real matrix Phi, string rowvector bi, string rowvector lab)
{
    real scalar p, m

    p = cols(bi)
    m = cols(lab)
    st_matrix(lamn, L)
    st_matrixrowstripe(lamn, (J(p, 1, ""), bi'))
    st_matrixcolstripe(lamn, (J(m, 1, ""), lab'))
    st_matrix(phin, Phi)
    st_matrixrowstripe(phin, (J(m, 1, ""), lab'))
    st_matrixcolstripe(phin, (J(m, 1, ""), lab'))
}

// the loop over blocks (release D, D11a; derivation Result ES-MBS, separability): block k is
// rotated by its own multistart (dwlsmv_geomin(), unchanged) with its own eps, in the order of
// blocks; nothing is a product over blocks. b and stp are REPLACED by the final table (newbn's
// three groups). blocks: K strings of efa() names; epsv: K values, missing = Mplus's rule by the
// block's m; lamns, phins: K Stata names for each block's Lambda and Phi. Fills info (K x 8, row
// k block k's dwlsmv_geomin() info) and the local rot_block (the block being rotated, so an abort
// names it).
void dwlsmv_m11_efa_rotloop(real rowvector b, string matrix stp, string scalar canon,
                            string rowvector blocks, real rowvector epsv, real scalar ns,
                            string rowvector lamns, string rowvector phins, real matrix info)
{
    string rowvector lines, fac, ind, lab, earlier, later, bi
    real rowvector inf
    real colvector h
    real matrix L, Phi
    real scalar k, K

    K = cols(blocks)
    if (K < 1 | cols(epsv) != K | cols(lamns) != K | cols(phins) != K) {
        _error(3498, "dwlsmv: internal error, the block arguments do not conform")
    }
    lines = select(tokens(canon, ";"), tokens(canon, ";") :!= ";")
    fac   = tokens(substr(lines[1], 8, .))
    ind   = tokens(substr(lines[2], 5, .))
    info  = J(K, 8, .)
    st_local("rot_inadm", "")
    h     = dwlsmv_m11_efa_comm(b, stp, fac, ind)
    for (k = 1; k <= K; k++) {
        lab = tokens(blocks[k])
        if (k > 1) {
            earlier = tokens(invtokens(blocks[1..(k - 1)]))
        }
        else {
            earlier = J(1, 0, "")
        }
        if (k < K) {
            later = tokens(invtokens(blocks[(k + 1)..K]))
        }
        else {
            later = J(1, 0, "")
        }
        st_local("rot_block", strofreal(k))
        dwlsmv_m11_efa_rot1(b, stp, fac, ind, lab, earlier, later, h, epsv[k], ns, L, Phi, bi, inf)
        info[k, .] = inf
        dwlsmv_m11_efa_rotpost(lamns[k], phins[k], L, Phi, bi, lab)
    }
}

// one block, release C's interface and results (dwlsmv.ado; every single-block test)
void dwlsmv_m11_efa_rotate(string scalar bn, string scalar canon,
                           string scalar epsilon, string scalar rstarts,
                           string scalar newbn, string scalar lamn,
                           string scalar phin, string scalar efalist)
{
    string matrix stp
    real rowvector b, info
    real matrix inf
    real scalar ns

    b   = st_matrix(bn)
    stp = st_matrixcolstripe(bn)
    ns  = (rstarts == "" ? 30 : strtoreal(rstarts))
    dwlsmv_m11_efa_rotloop(b, stp, canon, efalist, (epsilon == "" ? . : strtoreal(epsilon)), ns,
                           lamn, phin, inf)
    info = inf[1, .]
    st_matrix(newbn, b)
    st_matrixcolstripe(newbn, stp)

    st_local("rot_starts",    strofreal(info[1], "%21.0g"))
    st_local("rot_converged", strofreal(info[2], "%21.0g"))
    st_local("rot_minima",    strofreal(info[3], "%21.0g"))
    st_local("rot_atbest",    strofreal(info[4], "%21.0g"))
    st_local("rot_Q",         strofreal(info[5], "%21.0g"))
    st_local("rot_gpnorm",    strofreal(info[6], "%21.0g"))
    st_local("rot_eps",       strofreal(info[7], "%21.0g"))
    st_local("rot_gap",       strofreal(info[8], "%21.0g"))
}

// the block list "F1 F2 | F3 F4" -> ("F1 F2", "F3 F4"): split on "|" first, then on spaces
// (tokens() with a parse character stops splitting on spaces); every piece between bars must hold
// at least one name. Shared by dwlsmv_m11_efa_rotate_mb() and dwlsmv_m11_efa_se_mb() (D12a).
string rowvector dwlsmv_m11_efa_blocklist(string scalar blocks)
{
    string rowvector pc, blk
    real scalar i, k, K

    pc = tokens(blocks, "|")
    K  = 1
    for (i = 1; i <= cols(pc); i++) {
        K = K + (pc[i] == "|")
    }
    blk = J(1, K, "")
    k   = 1
    for (i = 1; i <= cols(pc); i++) {
        if (pc[i] == "|") {
            k++
        }
        else {
            blk[k] = invtokens(tokens(pc[i]))
        }
    }
    for (k = 1; k <= K; k++) {
        if (blk[k] == "") {
            errprintf("dwlsmv: block %g of the block list is empty\n", k)
            _error(3498, "dwlsmv: internal error, an empty block in the block list")
        }
    }
    return(blk)
}

// several blocks (release D, D11a; dwlsmv.ado calls it for every K >= 1 since D12b)
void dwlsmv_m11_efa_rotate_mb(string scalar bn, string scalar canon, string scalar blocks,
                              string scalar epslist, string scalar rstarts,
                              string scalar newbn, string scalar lamstem,
                              string scalar phistem, string scalar infon)
{
    string rowvector blk, lamns, phins, et
    string matrix stp
    real rowvector b, epsv
    real matrix info
    real scalar k, K, ns

    blk = dwlsmv_m11_efa_blocklist(blocks)
    K   = cols(blk)

    // eps per block: "" = Mplus's rule for every block, else K tokens, "." = the rule
    epsv = J(1, K, .)
    if (strtrim(epslist) != "") {
        et = tokens(epslist)
        if (cols(et) != K) {
            errprintf("dwlsmv: %g eps values for %g blocks\n", cols(et), K)
            _error(3498, "dwlsmv: internal error, the eps list does not match the blocks")
        }
        for (k = 1; k <= K; k++) {
            if (et[k] != ".") {
                epsv[k] = strtoreal(et[k])
                if (missing(epsv[k]) | epsv[k] <= 0) {
                    errprintf("dwlsmv: eps %s of block %g is not a positive number\n", et[k], k)
                    _error(3498, "dwlsmv: internal error, an invalid eps in the eps list")
                }
            }
        }
    }
    ns = (rstarts == "" ? 30 : strtoreal(rstarts))

    lamns = J(1, K, "")
    phins = J(1, K, "")
    for (k = 1; k <= K; k++) {
        lamns[k] = lamstem + strofreal(k)
        phins[k] = phistem + strofreal(k)
    }
    b   = st_matrix(bn)
    stp = st_matrixcolstripe(bn)
    dwlsmv_m11_efa_rotloop(b, stp, canon, blk, epsv, ns, lamns, phins, info)
    st_matrix(newbn, b)
    st_matrixcolstripe(newbn, stp)
    st_matrix(infon, info)
    st_matrixrowstripe(infon, (J(K, 1, ""), ("b" :+ strofreal(1::K))))
    st_matrixcolstripe(infon, (J(8, 1, ""),
                       ("starts", "converged", "minima", "atbest", "Q", "gpnorm", "eps", "gap")'))
}

end
