*! Changed 2026-12-21 (D13b): the check that a predicted block (mbp) aborts at rc 3498 is removed with the refusal;
*! predicted blocks are tests/unit/test_esem_mb_pred.do.
*! Changed 2026-12-21 (D12c): the lavaan fixtures come from lavaan's Gauss-Newton optimizer (owner, 2026-12-21), and check A
*! asserts spec 7.2's SE row at tier 2 on mbf, mbz, mbi and mbr, tolerance unchanged. The four misses of D12a were lavaan's
*! optimizer stopping short of its own minimum (D15a, E-127). 400 of 400 on StataMP 18.
*! Extended 2026-12-20 (D15a, coverage of surviving mutants): D(1) joint condition number, D(3) efa(F2 F1) with an
*! outside factor, F17-F19, G5 hand values of the communality with paths. 388 of 388 on StataMP 18.
*! Executed under StataMP 18 on 2026-12-19 by the main session (release D, session D12a; drafted the same day by
*! a read-only agent). Changes before it passed: two declarations in check D (string name vectors typed real);
*! F4's code-1 construction uses the healthy fit's rotation (geomin does not converge on the doctored block 1,
*! 30 and 100 starts); B's Psi_kl structure check expected a nonzero a_k read for an m = 1 block, which
*! ES-MB3(b) contradicts (T = +-1, H_k empty: the read is exactly 0, now asserted so); A gained the SE-level
*! comparison at spec 7.2's SE rows, asserted at tier 3 (Mplus) and printed at tier 2 (asserted since D12c).
*! Owner follow-up, 2026-12-19: check G (code 2 on the full communality) added; mbz added to check B with a printed
*! polish diagnostic (SEs at production's rotation and at the polished one); the "deciding" wording corrected: spec
*! 7.2 (A3.9) requires the SE row for SEs and the element form for covariances, so four lavaan SE-row misses were an
*! open miss, printed, not asserted, until D12c (above). 363 of 363 after it.
*!
*! Release D, D12a: the covariance of the rotated ESEM solution with several exogenous efa() blocks,
*! dwlsmv_m11_efa_se_mb() (src/mata/dwlsmv_m11_efa_se.mata, derivation ES-MB3, spec Module 12 "Inference"),
*! at the Mata level (through dwlsmv.ado: test_esem_mb_post.do). The fit route is test_esem_mb_rotate.do's tm_fit
*! (hand echelon text -> dwls_sample_stats / dwls_identify / dwls_fit / dwls_inference, bn = every table row
*! with dwlsmv_m11_stripe()'s stripe) PLUS the whole echelon e(V) as production builds it (dwlsmv_ev, every
*! table row, fixed rows and columns exactly 0) and the Stage 1 external dwlsmv_m11_st left standing
*! (tools/esem_mb_oneblock_capture.do's oc_fit does the same).
*!
*! Checks (each against its reference, at its tier):
*!   A  the four exogenous D8 cases mbf mbz mbi mbr (blocks "F1 F2 | F3 F4", eps .0001): the WHOLE rotated V of
*!      dwlsmv_m11_efa_se_mb() against fixtures/expected/lavaan_esem_mb_vcov.csv (tier 2: covariances at the element form, asserted; SEs at the SE row, asserted) and
*!      mplus_esem_mb_vcov.csv (tier 3, counted), every element of the lower triangle, matched by NAME after
*!      each block's signed permutation (found from the estimates; V_ij s_i s_j), cross-block elements
*!      included. Status "0 0", anchors empty, rot_cond finite, stripes, exact symmetry. Non-vacuity floors on
*!      the compared cross-block elements. mbz: its four cross covariances are fixed 0 and have no fixture
*!      row: their rows and columns of V are asserted exactly 0, nothing is compared 0 against 0.
*!   B  J against finite differences of the ROTATION ITSELF (see DERIVATION OF STEP AND BOUND below), seven
*!      cases: (i) mbf K = 2; (i') mbi, an item shared by two blocks, eps .0003 .003 (different); (ii) K = 3,
*!      blocks of m = 2, 2, 3 on esem_mb_mbc.csv fitted as an EXOGENOUS hand model (every cross covariance
*!      free), once with Mplus's rule eps (1e-4, 1e-4, 1e-3) and once with three different explicit eps
*!      (.0005 .002 .01); (iii) K = 2 with an outside factor G: mbg data, G endogenous on paths from every block
*!      factor (B_oe rows of both blocks), and mbo data, G exogenous covarying with both blocks (Psi_eo rows of
*!      both blocks); (iv) the m = 1 block ("F1 | F3 F4"). Per case also the exact structure of J (ES-MB3(b)),
*!      the hook H block diagonal, V = J Vu J', a polish test started off the solution, and a negative
*!      control per row class.
*!   C  the previous one-block routine as oracle, RUN LIVE on the same fit (since 2026-12-21, owner's answer in
*!      D15a): frozen byte-identical copies of b8cc8077's dwlsmv_m11_efa_rotate.mata and dwlsmv_m11_efa_se.mata
*!      (and, since D14c, dwls_polychoric.mata and dwls_sample_stats.mata),
*!      checked by checksum and loaded under ocz_* names by tests/unit/esem_mb_oneblock_oracle.do, which also
*!      checks that the 58 other files they reach are unchanged since b8cc8077. Each block rotated ALONE, the
*!      others outside: Lambda and Phi of rotate_mb equal the oracle's EXACTLY, then the new V's entries among
*!      that block's rotated loadings and correlations equal the oracle's EXACTLY, by name. mbf mbz mbi mbr m1.
*!      Until 2026-12-21 the oracle was the file tests/unit/esem_mb_oneblock_ref.txt, captured at six
*!      processors, so the exact comparison failed at four (29 checks, gaps 1e-9 or less). The file stays as
*!      evidence: tools/esem_mb_oneblock_reproduce.do shows the live oracle writes it line for line.
*!   D  order: (1) block order "F3 F4 | F1 F2" against "F1 F2 | F3 F4" (same canon, same fit, per-block eps
*!      .0001 .002 matched to the blocks): V equal by name; (2) factor order inside efa(): "F2 F1 | F3 F4": the
*!      rotated Lambdas equal run 1's exactly, V equal under the renaming F1 <-> F2 of block 1.
*!   F  failure codes, each constructed in block 1 only, then in block 2 only, on mbf: 6, 1, 2, 3 and
*!      inadmissibility (rot_inadm as a list), and under every nonzero status e(V) is NOT written (dropped
*!      first, asserted absent); the healthy call is "0 0" with V present.
*!
*! Mutants (the main session runs them; each must be killed by an ASSERTION, not an error stop):
*!   M1 zero the cross-block part of V: A (lavaan element form, cross-block elements at 100 x tolerance and more),
*!      B (V = J Vu J'), D.
*!   M2 drop block l's rotation from a Psi_kl row (omit the Y_l term, or T_k twice in the direct term): B's
*!      structure (a Psi_kl row must be nonzero on a_l), B's finite differences, B's negative control, A.
*!   M3 block 1's eps for every block: B (i'), (ii) with three different eps, D(1) (per-block eps .0001 .002).
*!   M4 rot_inadm overwritten per block (only the last counts): F 14 ("1 0" would read "0") and F 15 ("0 1").
*!
*! DERIVATION OF STEP AND BOUND (check B; written before any run, chosen before any measurement).
*!  The re-rotation rho(theta_u + d e_j) solves block k's stationarity Gp_k(T_k; A_k(theta)) = 0, Gp the
*!  projected gradient of the GPA (the test's OWN form: product form of the geomin gradient, tq_dq; it is
*!  zero iff production's r = offdiag(M - diag(M) Phi) is zero: M' = -Phi diag(...) follows from G = T D).
*!  Newton in tangent coordinates (orthonormal basis of the complement of each unit column, y in R^{m(m-1)})
*!  from the polished base T, retraction by renormalising the columns, Jacobian by central differences of Gp
*!  (h = 1e-6), refreshed every step. It stops at rho <= 1e-15, or when a step no longer cuts the residual by
*!  half (the arithmetic floor of Gp). The achieved residual rho_k (Frobenius norm of Gp) is MEASURED and
*!  enters the bound; nothing below assumes it is 1e-14.
*!  (a) polish error. Gp(T + dT) = Gp(T) + Hq dy, so |dy| <= (rho_k + floor_k) / s_k, s_k the smallest singular
*!      value of Hq (the tangent Jacobian, computed in the polish). floor_k = 100 u max(1, |dQ|_F |L|_F) cond(T)
*!      is the arithmetic noise of Gp itself (u = epsilon(1)). The rotated table moves by at most Gamma_k |dy|,
*!      Gamma_k the gain of the test's own table map on block k's tangent coordinates (forward difference,
*!      step 1e-6). So eps_T,k = Gamma_k (rho_k + floor_k) / s_k. Columns that move no block (thresholds,
*!      outside loadings, covariances: the map alone) have eps_T = 0.
*!  (b) arithmetic of the map: eps_A = 100 u max(1, max|rho|) max(1, max_k cond Phi_k) (test_esem_mb_rotate.do
*!      check 5's bound: Lambda = A M^-1 and Phi = M M' each carry cond(M) u).
*!  (c) truncation. rho is analytic in the loadings with its nearest complex singularity at distance
*!      s = sqrt(eps_min) (geomin's (l^2 + eps)^(1/m)). Cauchy: |rho^(n)| / n! <= M / s^n. The central
*!      difference D(h) = (rho(+h) - rho(-h)) / 2h carries h^2 rho'''/6; Richardson D_R = (4 D(h) - D(2h)) / 3
*!      removes it and leaves - h^4 rho^(5) / 30, bounded by 4 M (h/s)^4.
*!  (d) noise amplification: D(h) carries (eps_T + eps_A) / h, D_R at most 1.5 (eps_T + eps_A) / h.
*!  (e) the analytic J's own error: 1e-10 M_j, ES-MB3's inherited tier for J (derivation, tolerances).
*!  Step: h = 0.01 s. At eps 1e-4, h = 1e-4 and (h/s)^4 = 1e-8: truncation 4e-8 M, noise 1.5 eps_T / h.
*!  Bound per free column j (M_j = max(1, max_i |J_ij|)):
*!      B_j = 10 (1.5 (eps_T,j + eps_A) / h + 4 (h/s)^4 M_j) + 1e-10 M_j,   error_j = max_i |D_R,ij - J_ij|.
*!  The factor 10 is HEADROOM for the first-order propagation (the neglected second order in dy) and is a
*!  chosen number, not a derived one. Non-vacuity of the bound, a floor chosen before running (not derived):
*!  max_j B_j <= 1e-4. The negative control perturbs one entry per row class by 1% of itself and must exceed
*!  B_j; its own floor, derived from that: 0.01 |J_rc| > 10 B_j.
*!  INDEPENDENCE LIMITS. The re-rotation shares with production: luinv, qrsolve (T from Lambda), svd, the
*!  geomin criterion's FORM (the same criterion, written again as a product, tq_dq, not production's
*!  dwlsmv_geomin_dq). It does NOT use dwlsmv_rotse_r, _R, _GT, _Gu, _J or dwlsmv_m11_efa_se_H: the analytic J
*!  is production's whole, the finite differences are the test's own. A wrong criterion (not geomin) that
*!  production's rotation and J share would not be seen here (that is test_esem_mb_rotate.do's, against lavaan
*!  and Mplus). Gamma_k uses the test's own table map; bounds only, never a comparison.
*!
*! TOLERANCES, fixed before any run:
*!  A   lavaan (covariances, asserted): |a - b| <= 1e-8 + 1e-5 sqrt(V_L,ii V_L,jj) per element (spec 7.2: the SE row's
*!      absolute and relative terms, A3.9's element form; test_esem_se.do's check B). Mplus (counted): |a - b|
*!      <= 1e-4 + 1e-3 |b| (spec 7.2 tier 3; its absolute term is the size of these covariances at N = 5000, so
*!      this tier cannot kill M1; it is PRINTED with the correlation-scale maximum, not decided on).
*!      SEs, asserted at both tiers: spec 7.2's SE row, |a - b| <= 1e-8 + 1e-5 SE (lavaan), 1e-4 + 1e-3 SE (Mplus).
*!      Alignment (from the estimates, as test_esem_mb_rotate.do): the best signed permutation's max |dL| must
*!      be within the tier's estimate row (1e-5 + 1e-4, resp. 1e-4 + 1e-3, at |L| <= 1) and the second best
*!      > 0.1 (derived: a wrong signed permutation moves a primary loading of at least .6 onto a cross loading
*!      of at most .3: a change of at least .3).
*!      Non-vacuity floors for the compared cross-block elements with |b| > 100 x tolerance (b the lavaan
*!      value): block-1 x block-2 elements >= 80, Psi_kl x block elements >= 80, Psi_kl x Psi_kl >= 8 (mbz:
*!      the last two are not applicable). CHOSEN AFTER MEASURING THE REFERENCE FIXTURE (not the production
*!      output): the fixture has 113 / 107 / 144 / 132 block x block, 95 / - / 102 / 99 Psi_kl x block and 10 /
*!      - / 10 / 10 Psi_kl x Psi_kl such elements (mbf / mbz / mbi / mbr), 2026-12-19.
*!  B   as derived above.
*!  C   exact (==).
*!  D   |V_2 - V_1| <= tol_D (|J| |Vu| |J|')_ij, tol_D = 100 (n_b + 8) u: the same numbers through different
*!      operation orders differ by rounding only: the cross-covariance transform (4 terms), a row of J (<= m
*!      terms) and the sum J Vu J' (n_b terms), relative to the absolute-value product; 100 = headroom. Rotated
*!      estimates: 100 u max(1, |b|). Lambda and Phi exact.
*!  F   exact strings and exact return values; V presence by confirm matrix.
*!  V = J Vu J': 1e-12 relative to max |V| (test_esem_se.do's check C: the cores come from release A's chain).
*!
*! The command is distributed, so this builds build/ldwlsmv.mlib from src/mata first. Both adopath entries are
*! removed at the end. Exit 8 if dwlsmv_m11_efa_se_mb() is not in the library.
*!
*! Helper code copied with attribution, renamed tq_*: tm_ok, tm_same, tm_samestr, tm_pos, tm_col, tm_ys,
*! tm_indl, tm_split, tm_blk, tm_pair, tm_hand, tm_fit (K = 4 categories), tm_sol, tm_ref, tm_align, the
*! tm_dq / tm_unit / tm_gradp / tm_tang / tm_gt trio of tests/unit/test_esem_mb_rotate.do; the lavaan-label to
*! stripe-name rule (ts_lab2name), the vcov comparison (ts_vcmp), the J structure checks (ts_ident), the V =
*! J Vu J' check of tests/unit/test_esem_se.do; oc_fit of tools/esem_mb_oneblock_capture.do.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16
clear all
set more off
set linesize 255

quietly do tools/build_mlib.do
local here `c(pwd)'
adopath ++ "`here'/build"
adopath ++ "`here'/src/ado"
mata: mata mlib index

capture mata: mata which dwlsmv_m11_efa_se_mb()
if _rc {
    display as text "test_esem_mb_se: dwlsmv_m11_efa_se_mb() is not in the library; skipped"
    adopath - "`here'/src/ado"
    adopath - "`here'/build"
    exit 8
}

mata: TQ_N = 0
mata: TQ_NF = 0
mata: TQ_canon = ""
mata: TQ_RC = J(0, 1, "")
mata: TQ_RW = J(0, 1, "")
mata: TQ_RY = J(0, 1, "")
mata: TQ_RK = J(0, 1, .)
mata: TQ_RV = J(0, 1, .)

* check C's oracle: the frozen b8cc8077 one-block routines, checked by checksum and loaded as ocz_*()
do tests/unit/esem_mb_oneblock_oracle.do

* ---- reference fixtures, read before any data replace them (stringcols, comma, strtoreal) --------------
import delimited using "fixtures/expected/lavaan_esem_mb.csv", ///
    clear varnames(1) delimiters(",") stringcols(_all)
mata: TQ_LC = st_sdata(., "case")
mata: TQ_LQ = st_sdata(., "quantity")
mata: TQ_LL = st_sdata(., "label")
mata: TQ_LV = strtoreal(st_sdata(., "value"))
import delimited using "fixtures/expected/mplus_esem_mb.csv", ///
    clear varnames(1) delimiters(",") stringcols(_all)
mata: TQ_XC = st_sdata(., "case")
mata: TQ_XQ = st_sdata(., "quantity")
mata: TQ_XL = st_sdata(., "label")
mata: TQ_XV = strtoreal(st_sdata(., "value"))
import delimited using "fixtures/expected/lavaan_esem_mb_vcov.csv", ///
    clear varnames(1) delimiters(",") stringcols(_all)
mata: TQ_ZC = st_sdata(., "case")
mata: TQ_ZR = st_sdata(., "row")
mata: TQ_ZK = st_sdata(., "col")
mata: TQ_ZV = strtoreal(st_sdata(., "value"))
import delimited using "fixtures/expected/mplus_esem_mb_vcov.csv", ///
    clear varnames(1) delimiters(",") stringcols(_all)
mata: TQ_MC = st_sdata(., "case")
mata: TQ_MR = st_sdata(., "row")
mata: TQ_MK = st_sdata(., "col")
mata: TQ_MV = strtoreal(st_sdata(., "value"))

mata:

// ---- the assertion counter (tm_ok) ----------------------------------------------------------------------
void tq_ok(string scalar lbl, real scalar cond)
{
    external real scalar TQ_N, TQ_NF

    TQ_N = TQ_N + 1
    // a missing cond is a failure (a missing is non-zero in Mata)
    if (!missing(cond) & cond != 0) {
        printf("{txt}  %s: ok\n", lbl)
    }
    else {
        printf("{err}  %s: FAILED\n", lbl)
        TQ_NF = TQ_NF + 1
    }
}

// ---- small helpers (tm_same, tm_samestr, tm_pos, tm_col) -------------------------------------------------
real scalar tq_same(real matrix x, real matrix y)
{
    if (rows(x) != rows(y) | cols(x) != cols(y)) {
        return(0)
    }
    if (rows(x) == 0 | cols(x) == 0) {
        return(1)
    }
    return(all((x :== y) :| ((x :>= .) :& (y :>= .))))
}

real scalar tq_samestr(string matrix x, string matrix y)
{
    if (rows(x) != rows(y) | cols(x) != cols(y)) {
        return(0)
    }
    return(all(x :== y))
}

real scalar tq_pos(string rowvector v, string scalar x)
{
    real rowvector k

    k = selectindex(v :== x)
    if (length(k) == 0) {
        return(0)
    }
    return(k[1])
}

// the first index of x in a string column, 0 if none
real scalar tq_idx(string colvector v, string scalar x)
{
    real colvector k

    k = selectindex(v :== x)
    if (rows(k) == 0) {
        return(0)
    }
    return(k[1])
}

real scalar tq_col(string matrix stp, string scalar eq, string scalar nm)
{
    real colvector k

    k = selectindex((stp[., 1] :== eq) :& (stp[., 2] :== nm))
    if (rows(k) != 1) {
        return(0)
    }
    return(k)
}

// "cov(u,v)" with the two factors in the factor line's order
string scalar tq_covname(string rowvector fac, string scalar a, string scalar z)
{
    if (tq_pos(fac, a) < tq_pos(fac, z)) {
        return("cov(" + a + "," + z + ")")
    }
    return("cov(" + z + "," + a + ")")
}

// the two ends of a psi name, "var(a)" or "cov(a,z)", any "e." prefix removed
string rowvector tq_ends(string scalar nm)
{
    string scalar inner, a, z
    real scalar c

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
    if (substr(a, 1, 2) == "e.") {
        a = substr(a, 3, .)
    }
    if (substr(z, 1, 2) == "e.") {
        z = substr(z, 3, .)
    }
    return((a, z))
}

// the block list "F1 F2 | F3 F4" -> ("F1 F2", "F3 F4"): split on "|" first (tokens() with a parse character
// stops splitting on spaces), then re-join each piece
string rowvector tq_blocklist(string scalar blocks)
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
    return(blk)
}

// ---- hand echelon texts (tm_ys, tm_indl, tm_split, tm_blk, tm_pair of test_esem_mb_rotate.do) ----------
string rowvector tq_ys(real scalar a, real scalar b)
{
    string rowvector r
    real scalar j

    r = J(1, 0, "")
    for (j = a; j <= b; j++) {
        r = r, ("y" + strofreal(j))
    }
    return(r)
}

string scalar tq_indl(real scalar n)
{
    return("ind " + invtokens(tq_ys(1, n)))
}

string rowvector tq_split(string scalar s)
{
    string rowvector out
    string scalar rest
    real scalar p

    out  = J(1, 0, "")
    rest = s
    while (strlen(rest) > 0) {
        p = strpos(rest, ";")
        if (p == 0) {
            out  = out, rest
            rest = ""
        }
        else {
            out  = out, substr(rest, 1, p - 1)
            rest = substr(rest, p + 1, .)
        }
    }
    return(out)
}

// one exploratory block in echelon form: factor k fixed 0 on the block's first k-1 items
string rowvector tq_blk(string rowvector fac, string rowvector items)
{
    string rowvector out
    real scalar k, j, i

    out = J(1, 0, "")
    for (k = 1; k <= cols(fac); k++) {
        for (j = 1; j <= cols(items); j++) {
            if (j < k) {
                out = out, ("lambda " + fac[k] + " " + items[j] + " fixed 0")
            }
            else {
                out = out, ("lambda " + fac[k] + " " + items[j] + " free")
            }
        }
        out = out, ("metric unitvariance " + fac[k])
        for (i = 1; i < k; i++) {
            out = out, ("psi " + fac[k] + " " + fac[i] + " fixed 0")
        }
    }
    return(out)
}

// psi lines between fa (earlier in the factor line) and fd (later): psi <later> <earlier>
string rowvector tq_pair(string rowvector fa, string rowvector fd, string scalar st)
{
    string rowvector out
    real scalar a, d

    out = J(1, 0, "")
    for (d = 1; d <= cols(fd); d++) {
        for (a = 1; a <= cols(fa); a++) {
            out = out, ("psi " + fd[d] + " " + fa[a] + " " + st)
        }
    }
    return(out)
}

// an outside factor: every loading free, unit variance (tz_out of test_esem_mb_seam.do)
string rowvector tq_out(string scalar f, string rowvector items)
{
    string rowvector out
    real scalar j

    out = J(1, 0, "")
    for (j = 1; j <= cols(items); j++) {
        out = out, ("lambda " + f + " " + items[j] + " free")
    }
    return((out, ("metric unitvariance " + f)))
}

// beta lines: every factor of `to` predicted by every factor of `from`, free (tz_beta)
string rowvector tq_beta(string rowvector to, string rowvector from)
{
    string rowvector out
    real scalar t, f

    out = J(1, 0, "")
    for (t = 1; t <= cols(to); t++) {
        for (f = 1; f <= cols(from); f++) {
            out = out, ("beta " + to[t] + " " + from[f] + " free")
        }
    }
    return(out)
}

// the echelon text, ";"-joined. mbf mbz mbi mbr (ord 1: block F1 F2 first; ord 2: F3 F4 first), m1 ("F1 | F3 F4"),
// mbc3 (blocks F1 F2 | F3 F4 | F5 F6 F7 on esem_mb_mbc.csv, every cross covariance free: an EXOGENOUS model,
// misspecified against the chain that generated the data only in that it ignores the paths, which a free
// Phi absorbs), mbg (esem_mb_mbg.csv: F1 F2 on y1-y6, G on y7-y9 endogenous on every block factor, F3 F4 on
// y10-y15, the cross covariances of the two blocks free, NO covariance of G's disturbance with a block),
// mbo (esem_mb_mbo.csv: F1 F2 on y1-y6, F3 F4 on y7-y12, G exogenous on y13-y15, every covariance free)
string scalar tq_hand(string scalar c, real scalar ord)
{
    string rowvector F12, F34, F567, i1, i2, fa, fb, ia, ib, L
    string scalar st

    F12  = ("F1", "F2")
    F34  = ("F3", "F4")
    F567 = ("F5", "F6", "F7")
    i1   = tq_ys(1, 6)
    i2   = tq_ys(7, 12)
    if (c == "m1") {
        L = (("factor F1 F3 F4", tq_indl(12)), tq_blk(("F1"), i1), tq_blk(F34, i2),
             tq_pair(("F1"), F34, "free"))
        return(invtokens(L, ";"))
    }
    if (c == "mbc3") {
        L = (("factor F1 F2 F3 F4 F5 F6 F7", tq_indl(21)), tq_blk(F12, tq_ys(1, 6)), tq_blk(F34, tq_ys(7, 12)),
             tq_blk(F567, tq_ys(13, 21)), tq_pair(F12, F34, "free"), tq_pair(F12, F567, "free"),
             tq_pair(F34, F567, "free"))
        return(invtokens(L, ";"))
    }
    if (c == "mbg") {
        L = (("factor F1 F2 F3 F4 G", tq_indl(15)), tq_blk(F12, tq_ys(1, 6)), tq_out("G", tq_ys(7, 9)),
             tq_blk(F34, tq_ys(10, 15)), tq_pair(F12, F34, "free"), tq_beta(("G"), (F12, F34)))
        return(invtokens(L, ";"))
    }
    if (c == "mbo") {
        L = (("factor F1 F2 F3 F4 G", tq_indl(15)), tq_blk(F12, tq_ys(1, 6)), tq_blk(F34, tq_ys(7, 12)),
             tq_out("G", tq_ys(13, 15)), tq_pair(F12, F34, "free"), tq_pair(F12, ("G"), "free"),
             tq_pair(F34, ("G"), "free"))
        return(invtokens(L, ";"))
    }
    if (c == "mbi") {
        i2 = ("y4", i2)
    }
    st = (c == "mbz" ? "fixed 0" : "free")
    if (ord == 1) {
        fa = F12
        ia = i1
        fb = F34
        ib = i2
    }
    else {
        fa = F34
        ia = i2
        fb = F12
        ib = i1
    }
    L = (("factor " + invtokens((fa, fb)), tq_indl(12)), tq_blk(fa, ia), tq_blk(fb, ib), tq_pair(fa, fb, st))
    if (c == "mbr") {
        L = (L, "rescov y2 y8 free")
    }
    return(invtokens(L, ";"))
}

// ---- the fit (tm_fit's route, K categories) with the whole echelon e(V) and the Stage 1 external (oc_fit) --
// Fills the Stata matrices bnname (EVERY table row, dwlsmv_m11_stripe()'s stripe) and vnname (e(V) scale,
// every table row, fixed rows and columns exactly 0, the same stripe on both margins) and creates the
// external dwlsmv_m11_st. Returns the ";"-joined text, "" after a failure (reported).
string scalar tq_fit(string scalar c, real scalar ord, real scalar K, string scalar bnname, string scalar vnname)
{
    struct dwlsmv_stage1 scalar st
    struct dwlsmv_parmap scalar par
    struct dwlsmv_fit    scalar fit
    pointer(struct dwlsmv_stage1 scalar) scalar pst
    string scalar txt
    string rowvector lines, ind, fac
    string matrix stp
    real matrix Y, V, Vf
    real colvector endo
    real rowvector bvec
    real scalar i, j, p

    txt   = tq_hand(c, ord)
    lines = tq_split(txt)
    fac   = tokens(substr(lines[1], 8, .))
    ind   = tokens(substr(lines[2], 5, .))
    p     = cols(ind)
    Y     = st_data(., ind)
    if (cols(Y) != p) {
        printf("{err}  case %s: the data hold %g of the %g indicators\n", c, cols(Y), p)
        return("")
    }
    st  = dwls_sample_stats(Y, J(p, 1, K))
    par = dwls_identify(subinstr(txt, ";", char(10)), st.map)
    fit = dwls_fit(st, par)
    if (fit.converged != 1) {
        printf("{err}  case %s order %g: dwls_fit() did not converge on the echelon text\n", c, ord)
        return("")
    }
    dwls_inference(fit)
    endo = J(cols(fac), 1, 0)
    for (i = 1; i <= par.nall; i++) {
        if (par.ptype[i] == 3) {
            endo[par.row[i]] = 1
        }
    }
    stp  = dwlsmv_m11_stripe(par, st.map, ind, fac, endo, "")
    bvec = J(1, par.nall, .)
    V    = J(par.nall, par.nall, 0)
    Vf   = dwlsmv_ev(fit.acov, st.N)
    for (i = 1; i <= par.nall; i++) {
        bvec[i] = (par.free[i] ? fit.theta[par.fidx[i]] : par.value[i])
        for (j = 1; j <= par.nall; j++) {
            if (par.free[i] & par.free[j]) {
                V[i, j] = Vf[par.fidx[i], par.fidx[j]]
            }
        }
    }
    st_matrix(bnname, bvec)
    st_matrixcolstripe(bnname, stp)
    st_matrix(vnname, V)
    st_matrixcolstripe(vnname, stp)
    st_matrixrowstripe(vnname, stp)
    rmexternal("dwlsmv_m11_st")
    pst  = crexternal("dwlsmv_m11_st")
    *pst = st
    return(txt)
}

// the test hooks of dwlsmv_m11_efa_se_core(): created (on = 1) or removed (on = 0)
void tq_hooks(real scalar on)
{
    pointer() scalar pJ, pH

    rmexternal("dwlsmv_m11_efa_J")
    rmexternal("dwlsmv_m11_efa_H")
    if (on) {
        pJ  = crexternal("dwlsmv_m11_efa_J")
        *pJ = J(0, 0, .)
        pH  = crexternal("dwlsmv_m11_efa_H")
        *pH = J(0, 0, .)
    }
}

// ---- the stripe classes, written afresh from the names (not production's dwlsmv_m11_efa_se_kind) ----------
//   1 block loading   2 outside loading   3 path block -> outside factor   4 other path   5 threshold
//   6 variance   7 covariance of two factors of one block   8 covariance of a block factor with an outside
//   factor   9 other variance or covariance   10 residual covariance   11 covariance of two blocks
// blkof: each factor's block (0 for none). bk: the block of 1, 3, 7, 8 and of 11's EARLIER block; bl: 11's later
real colvector tq_cls(string matrix stp, string rowvector ind, string rowvector fac, real rowvector blkof,
                      real colvector bk, real colvector bl)
{
    real colvector kd
    string rowvector pe
    string scalar e1, e2
    real scalar i, ab, zb, a, z

    kd = J(rows(stp), 1, 0)
    bk = J(rows(stp), 1, 0)
    bl = J(rows(stp), 1, 0)
    for (i = 1; i <= rows(stp); i++) {
        e1 = stp[i, 1]
        e2 = stp[i, 2]
        if (e1 == "/") {
            pe = tq_ends(e2)
            if (anyof(ind, pe[1])) {
                kd[i] = 10
            }
            else {
                a  = tq_pos(fac, pe[1])
                z  = tq_pos(fac, pe[2])
                ab = 0
                zb = 0
                if (a > 0) {
                    ab = blkof[a]
                }
                if (z > 0) {
                    zb = blkof[z]
                }
                if (substr(e2, 1, 4) == "var(") {
                    kd[i] = (ab > 0 ? 6 : 9)
                    bk[i] = ab
                }
                else if (ab > 0 & zb > 0 & ab == zb) {
                    kd[i] = 7
                    bk[i] = ab
                }
                else if (ab > 0 & zb > 0) {
                    kd[i] = 11
                    bk[i] = min((ab, zb))
                    bl[i] = max((ab, zb))
                }
                else if (ab > 0 | zb > 0) {
                    kd[i] = 8
                    bk[i] = max((ab, zb))
                }
                else {
                    kd[i] = 9
                }
            }
        }
        else if (substr(e1, 1, 1) == "/") {
            kd[i] = 5
        }
        else if (anyof(ind, e1)) {
            z  = tq_pos(fac, e2)
            zb = 0
            if (z > 0) {
                zb = blkof[z]
            }
            kd[i] = (zb > 0 ? 1 : 2)
            bk[i] = zb
        }
        else {
            z  = tq_pos(fac, e2)
            zb = 0
            if (z > 0) {
                zb = blkof[z]
            }
            kd[i] = (zb > 0 ? 3 : 4)
            bk[i] = zb
        }
    }
    return(kd)
}

// each factor's block number (0 = none) for the block list
real rowvector tq_blkof(string rowvector fac, string rowvector blkl)
{
    real rowvector bo
    string rowvector lab
    real scalar k, j, f

    bo = J(1, cols(fac), 0)
    for (k = 1; k <= cols(blkl); k++) {
        lab = tokens(blkl[k])
        for (j = 1; j <= cols(lab); j++) {
            f = tq_pos(fac, lab[j])
            if (f > 0) {
                bo[f] = k
            }
        }
    }
    return(bo)
}

// ---- reading an e(b)-like vector (exogenous factors, no paths): loadings, Psi, rescov (tm_sol) -----------
void tq_sol(real rowvector b, string matrix stp, string rowvector ind, string rowvector fac,
            real matrix Lam, real matrix Psi, real matrix R, real matrix mL, real matrix mC, real matrix mR)
{
    string scalar e1, e2
    string rowvector pe
    real rowvector hasv
    real scalar i, p, n, ia, iz, k

    p    = cols(ind)
    n    = cols(fac)
    Lam  = J(p, n, 0)
    Psi  = J(n, n, 0)
    R    = J(p, p, 0)
    mL   = J(p, n, 0)
    mC   = J(n, n, 0)
    mR   = J(p, p, 0)
    hasv = J(1, n, 0)
    for (i = 1; i <= cols(b); i++) {
        e1 = stp[i, 1]
        e2 = stp[i, 2]
        if (e1 == "/") {
            pe = tq_ends(e2)
            if (anyof(ind, pe[1])) {
                ia = tq_pos(ind, pe[1])
                iz = tq_pos(ind, pe[2])
                if (iz == 0) {
                    errprintf("tq_sol: %s:%s is not a covariance of two indicators\n", e1, e2)
                    _error(3498, "tq_sol: unexpected e(b) column")
                }
                R[ia, iz]  = b[i]
                R[iz, ia]  = b[i]
                mR[ia, iz] = 1
                mR[iz, ia] = 1
            }
            else {
                ia = tq_pos(fac, pe[1])
                iz = tq_pos(fac, pe[2])
                if (ia == 0 | iz == 0) {
                    errprintf("tq_sol: %s:%s names an unknown factor\n", e1, e2)
                    _error(3498, "tq_sol: unexpected e(b) column")
                }
                Psi[ia, iz] = b[i]
                Psi[iz, ia] = b[i]
                if (ia == iz) {
                    hasv[ia] = 1
                }
                else {
                    mC[ia, iz] = 1
                    mC[iz, ia] = 1
                }
            }
        }
        else if (substr(e1, 1, 1) == "/") {
            continue
        }
        else if (anyof(ind, e1)) {
            ia = tq_pos(ind, e1)
            iz = tq_pos(fac, e2)
            if (iz == 0) {
                errprintf("tq_sol: %s:%s names an unknown factor\n", e1, e2)
                _error(3498, "tq_sol: unexpected e(b) column")
            }
            Lam[ia, iz] = b[i]
            mL[ia, iz]  = 1
        }
        else {
            errprintf("tq_sol: %s:%s is a path or an unknown column\n", e1, e2)
            _error(3498, "tq_sol: unexpected e(b) column")
        }
    }
    for (k = 1; k <= n; k++) {
        if (!hasv[k]) {
            Psi[k, k] = 1
        }
    }
}

// ---- the fixture est rows of one case: loadings, factor covariances, rescov (tm_ref) ----------------------
real rowvector tq_ref(real scalar src, string scalar c, string rowvector ind, string rowvector fn,
                      real matrix Lref, real matrix mL, real matrix Cref, real matrix mC,
                      real matrix Rref, real matrix mR)
{
    external string colvector TQ_LC, TQ_LQ, TQ_LL, TQ_XC, TQ_XQ, TQ_XL
    external real colvector TQ_LV, TQ_XV
    string colvector C0, Q0, L0
    real colvector V0
    string scalar lab, a, z
    real scalar k, q, ia, iz, nl, nc, nr

    if (src == 1) {
        C0 = TQ_LC
        Q0 = TQ_LQ
        L0 = TQ_LL
        V0 = TQ_LV
    }
    else {
        C0 = TQ_XC
        Q0 = TQ_XQ
        L0 = TQ_XL
        V0 = TQ_XV
    }
    Lref = J(cols(ind), cols(fn), 0)
    mL   = J(cols(ind), cols(fn), 0)
    Cref = J(cols(fn), cols(fn), 0)
    mC   = J(cols(fn), cols(fn), 0)
    Rref = J(cols(ind), cols(ind), 0)
    mR   = J(cols(ind), cols(ind), 0)
    nl = 0
    nc = 0
    nr = 0
    for (k = 1; k <= rows(C0); k++) {
        if (C0[k] != c | Q0[k] != "est") {
            continue
        }
        lab = L0[k]
        q   = strpos(lab, "=~")
        if (q > 0) {
            ia = tq_pos(ind, substr(lab, q + 2, .))
            iz = tq_pos(fn, substr(lab, 1, q - 1))
            if (ia > 0 & iz > 0) {
                Lref[ia, iz] = V0[k]
                mL[ia, iz]   = 1
                nl++
            }
            continue
        }
        q = strpos(lab, "~~")
        if (q > 0) {
            a = substr(lab, 1, q - 1)
            z = substr(lab, q + 2, .)
            if (tq_pos(fn, a) > 0 & tq_pos(fn, z) > 0) {
                ia = tq_pos(fn, a)
                iz = tq_pos(fn, z)
                Cref[ia, iz] = V0[k]
                Cref[iz, ia] = V0[k]
                mC[ia, iz]   = 1
                mC[iz, ia]   = 1
                nc++
            }
            else if (tq_pos(ind, a) > 0 & tq_pos(ind, z) > 0) {
                ia = tq_pos(ind, a)
                iz = tq_pos(ind, z)
                Rref[ia, iz] = V0[k]
                Rref[iz, ia] = V0[k]
                mR[ia, iz]   = 1
                mR[iz, ia]   = 1
                nr++
            }
        }
    }
    return((nl, nc, nr))
}

// ---- alignment of one block up to column sign and permutation, from agreement (tm_align, unchanged) ------
void tq_align(real matrix Lam, real matrix Lref, real matrix mL, real rowvector bc,
              real rowvector bperm, real rowvector bsg, real scalar dbest, real scalar dsec)
{
    real scalar m, ib, k, i, d, x, nc
    real colvector pc
    real rowvector s
    transmorphic info

    m     = cols(bc)
    dbest = .
    dsec  = .
    bperm = 1..m
    bsg   = J(1, m, 1)
    info  = cvpermutesetup((1::m))
    while ((pc = cvpermute(info)) != J(0, 1, .)) {
        for (ib = 0; ib < 2^m; ib++) {
            s = J(1, m, 1)
            for (k = 1; k <= m; k++) {
                s[k] = 1 - 2 * mod(floor(ib / 2^(k - 1)), 2)
            }
            d  = 0
            nc = 0
            for (k = 1; k <= m; k++) {
                for (i = 1; i <= rows(Lam); i++) {
                    if (mL[i, bc[k]]) {
                        x = abs(s[k] * Lam[i, bc[pc[k]]] - Lref[i, bc[k]])
                        nc++
                        if (x > d) {
                            d = x
                        }
                    }
                }
            }
            if (nc == 0) {
                continue
            }
            if (missing(dbest)) {
                dbest = d
                bperm = pc'
                bsg   = s
            }
            else if (d < dbest) {
                dsec  = dbest
                dbest = d
                bperm = pc'
                bsg   = s
            }
            else if (missing(dsec)) {
                dsec = d
            }
            else if (d < dsec) {
                dsec = d
            }
        }
    }
}

// every block (rows of BC): pf[r], the dwlsmv factor index of reference factor r, and sg[r], the sign with
// reference = sg dwlsmv; dbv, dsv: each block's best and second best distance
void tq_alignall(string scalar tag, real matrix Lam, real matrix Lref, real matrix mL, real matrix BC,
                 real rowvector pf, real rowvector sg, real rowvector dbv, real rowvector dsv)
{
    real rowvector bp, bs
    real scalar k, j, db, ds

    pf  = 1..cols(Lam)
    sg  = J(1, cols(Lam), 1)
    dbv = J(1, rows(BC), .)
    dsv = J(1, rows(BC), .)
    for (k = 1; k <= rows(BC); k++) {
        tq_align(Lam, Lref, mL, BC[k, .], bp, bs, db, ds)
        dbv[k] = db
        dsv[k] = ds
        printf("{txt}  %s block %g: alignment best max|dL| %9.2e, second %9.2e, perm %s, signs %s\n",
               tag, k, db, ds, invtokens(strofreal(bp)), invtokens(strofreal(bs)))
        for (j = 1; j <= cols(BC); j++) {
            pf[BC[k, j]] = BC[k, bp[j]]
            sg[BC[k, j]] = bs[j]
        }
    }
}

// ---- a fixture label -> the column of nst, the sign, and the type (ts_lab2name's rule, with the alignment) --
// typ: 1, 2 the block of a loading or of a within-block covariance, 3 a covariance of two blocks (Psi_kl),
// 0 anything else (threshold, rescov)
void tq_lab(string scalar lab, string rowvector ind, string rowvector fn, real rowvector pf, real rowvector sg,
            real rowvector rbk, string matrix nst, real scalar col, real scalar sgn, real scalar typ)
{
    string scalar a, z, u, v
    real scalar c, ra, rz, da, dz

    col = 0
    sgn = 1
    typ = 0
    c   = strpos(lab, "=~")
    if (c > 0) {
        ra = tq_pos(fn, substr(lab, 1, c - 1))
        if (ra > 0) {
            col = tq_col(nst, substr(lab, c + 2, .), fn[pf[ra]])
            sgn = sg[ra]
            typ = rbk[ra]
        }
        return
    }
    c = strpos(lab, "~~")
    if (c > 0) {
        a  = substr(lab, 1, c - 1)
        z  = substr(lab, c + 2, .)
        ra = tq_pos(fn, a)
        rz = tq_pos(fn, z)
        if (ra > 0 & rz > 0) {
            da = pf[ra]
            dz = pf[rz]
            if (da < dz) {
                u = fn[da]
                v = fn[dz]
            }
            else {
                u = fn[dz]
                v = fn[da]
            }
            col = tq_col(nst, "/", "cov(" + u + "," + v + ")")
            sgn = sg[ra] * sg[rz]
            typ = (rbk[ra] == rbk[rz] ? rbk[ra] : 3)
            return
        }
        if (tq_pos(ind, a) > 0 & tq_pos(ind, z) > 0) {
            if (tq_pos(ind, a) < tq_pos(ind, z)) {
                u = a
                v = z
            }
            else {
                u = z
                v = a
            }
            col = tq_col(nst, "/", "cov(e." + u + ",e." + v + ")")
        }
        return
    }
    c = strpos(lab, "|t")
    if (c > 0) {
        col = tq_col(nst, "/" + substr(lab, 1, c - 1), "cut" + substr(lab, c + 2, .))
    }
}

// every element of the reference covariance fixture (src 1 lavaan, 2 Mplus) against V (stripe nst), by name,
// V_ij sg_i sg_j. Returns (n elements, n failures, worst ratio to the tolerance, n unmatched,
// n block1 x block2 elements with |b| > 100 tol, n Psi_kl x block elements likewise, n Psi_kl x Psi_kl
// likewise, worst |dV| / sqrt(V_ii V_jj), n elements compared)
real rowvector tq_vcmp(string scalar c, real scalar src, real matrix V, string matrix nst, string rowvector ind,
                       string rowvector fn, real rowvector pf, real rowvector sg, real rowvector rbk)
{
    external string colvector TQ_ZC, TQ_ZR, TQ_ZK, TQ_MC, TQ_MR, TQ_MK
    external real colvector TQ_ZV, TQ_MV
    string colvector ZC, ZR, ZK, labs
    real colvector ZV, ix, lc, ls, lt, dv
    real scalar e, i, j, n, nfail, nun, tol, r, worst, cw, a, bb, nb12, nbX, nbXX, lo, hi, ncmp, cc, sgn, typ
    real scalar nse, nsef, wse
    string scalar wl

    if (src == 1) {
        ZC = TQ_ZC
        ZR = TQ_ZR
        ZK = TQ_ZK
        ZV = TQ_ZV
    }
    else {
        ZC = TQ_MC
        ZR = TQ_MR
        ZK = TQ_MK
        ZV = TQ_MV
    }
    ix   = selectindex(ZC :== c)
    ZR   = ZR[ix]
    ZK   = ZK[ix]
    ZV   = ZV[ix]
    n    = rows(ix)
    labs = uniqrows(ZR \ ZK)
    lc   = J(rows(labs), 1, 0)
    ls   = J(rows(labs), 1, 1)
    lt   = J(rows(labs), 1, 0)
    for (i = 1; i <= rows(labs); i++) {
        tq_lab(labs[i], ind, fn, pf, sg, rbk, nst, cc, sgn, typ)
        lc[i] = cc
        ls[i] = sgn
        lt[i] = typ
    }
    dv = J(rows(labs), 1, .)
    for (e = 1; e <= n; e++) {
        if (ZR[e] == ZK[e]) {
            dv[tq_idx(labs, ZR[e])] = ZV[e]
        }
    }
    nfail = 0
    nun   = 0
    ncmp  = 0
    worst = 0
    cw    = 0
    nb12  = 0
    nbX   = 0
    nbXX  = 0
    wl    = ""
    for (e = 1; e <= n; e++) {
        i = tq_idx(labs, ZR[e])
        j = tq_idx(labs, ZK[e])
        if (lc[i] == 0 | lc[j] == 0) {
            nun++
            continue
        }
        a  = V[lc[i], lc[j]] * ls[i] * ls[j]
        bb = ZV[e]
        if (src == 1) {
            tol = 1e-8 + 1e-5 * sqrt(dv[i] * dv[j])
        }
        else {
            tol = 1e-4 + 1e-3 * abs(bb)
        }
        r = abs(a - bb) / tol
        if (missing(r)) {
            nfail++
            continue
        }
        ncmp++
        if (r > worst) {
            worst = r
            wl    = labs[i] + " , " + labs[j]
        }
        if (r > 1) {
            nfail++
        }
        if (abs(a - bb) / sqrt(dv[i] * dv[j]) > cw) {
            cw = abs(a - bb) / sqrt(dv[i] * dv[j])
        }
        if (abs(bb) > 100 * tol) {
            lo = min((lt[i], lt[j]))
            hi = max((lt[i], lt[j]))
            if (lo == 1 & hi == 2) {
                nb12++
            }
            else if (hi == 3 & lo >= 1 & lo <= 2) {
                nbX++
            }
            else if (lo == 3 & hi == 3) {
                nbXX++
            }
        }
    }
    printf("{txt}  case %s, %s: %g elements, %g compared, %g failures, worst ratio %9.2e (%s), correlation-scale max %9.2e, unmatched %g; elements above 100 x tol: block1 x block2 %g, Psi_kl x block %g, Psi_kl x Psi_kl %g\n",
           c, (src == 1 ? "lavaan" : "Mplus"), n, ncmp, nfail, worst, wl, cw, nun, nb12, nbX, nbXX)
    // the SEs themselves at spec 7.2's own row for the source (main session, 2026-12-19: the element form above
    // applies the tier-3 SE row to covariance elements of about its own absolute size, so at tier 3 it decides
    // little; the SE row is the spec's statement): lavaan 1e-8 + 1e-5 SE, Mplus 1e-4 + 1e-3 SE
    nse   = 0
    nsef  = 0
    wse   = 0
    for (i = 1; i <= rows(labs); i++) {
        if (lc[i] == 0 | missing(dv[i])) {
            continue
        }
        a  = sqrt(V[lc[i], lc[i]])
        bb = sqrt(dv[i])
        if (src == 1) {
            tol = 1e-8 + 1e-5 * bb
        }
        else {
            tol = 1e-4 + 1e-3 * bb
        }
        nse++
        if (missing(a) | abs(a - bb) > tol) {
            nsef++
        }
        if (abs(a - bb) / tol > wse) {
            wse = abs(a - bb) / tol
        }
        if (abs(a - bb) > tol) {
            printf("{txt}    SE row miss: %s ours %18.12f ref %18.12f rel %9.2e\n", labs[i], a, bb, abs(a - bb) / bb)
        }
    }
    printf("{txt}  case %s, %s: %g SEs compared at the SE row, %g failures, worst ratio %9.2e\n",
           c, (src == 1 ? "lavaan" : "Mplus"), nse, nsef, wse)
    return((n, nfail, worst, nun, nb12, nbX, nbXX, cw, ncmp, nse, nsef))
}

// ---- check A: one D8 case ------------------------------------------------------------------------------
void tq_checkA(string scalar c)
{
    external string colvector TQ_LC, TQ_LQ, TQ_LL, TQ_XC, TQ_XQ
    string scalar txt, tag, srcname, stt, c4
    string rowvector lines, ind, fac, fn
    string matrix nst
    real matrix BC, Lam, Psi, R, mL, mC, mR, Lr, Cr, Rr, mLr, mCr, mRr, V, Lb, Pb, Rb, mLb, mCb, mRb
    real rowvector cnt, pf, sg, rbk, rv, dbv, dsv, b0
    real colvector used
    real scalar src, ret, nest, tabs, trel, k, j, ok, nun, sv, h2, s1, s2, cc, sgn, typ

    fn  = ("F1", "F2", "F3", "F4")
    BC  = (1, 2 \ 3, 4)
    rbk = (1, 1, 2, 2)
    tag = "A case " + c
    txt = tq_fit(c, 1, 4, "TQ_bn", "TQ_V")
    if (txt == "") {
        tq_ok(tag + ": the hand echelon fit converged", 0)
        return
    }
    tq_ok(tag + ": the hand echelon fit converged", 1)
    lines = tq_split(txt)
    fac   = tokens(substr(lines[1], 8, .))
    ind   = tokens(substr(lines[2], 5, .))
    tq_hooks(0)
    dwlsmv_m11_efa_rotate_mb("TQ_bn", txt, "F1 F2 | F3 F4", ".0001 .0001", "", "TQ_nb", "TQ_l", "TQ_p", "TQ_i")
    (void) _stata("capture matrix drop TQ_Vr", 1)
    ret = dwlsmv_m11_efa_se_mb("TQ_bn", "TQ_V", txt, "TQ_nb", "TQ_l", "TQ_p", "TQ_Vr", "F1 F2 | F3 F4", "TQ_i")
    stt = st_local("rot_se_status")
    tq_ok(tag + ": se_mb returns 0 and rot_se_status is '0 0' (got '" + stt + "')", ret == 0 & stt == "0 0")
    tq_ok(tag + ": rot_anchors_b1 and rot_anchors_b2 are empty",
          st_local("rot_anchors_b1") == "" & st_local("rot_anchors_b2") == "")
    tq_ok(tag + ": rot_cond is finite and positive (joint, one value)",
          strtoreal(st_local("rot_cond")) < . & strtoreal(st_local("rot_cond")) > 0)
    nst = st_matrixcolstripe("TQ_nb")
    V   = st_matrix("TQ_Vr")
    tq_ok(tag + ": V is " + strofreal(rows(V)) + " x " + strofreal(cols(V)) + ", the rotated e(b)'s size, symmetric exactly, stripes e(b)'s",
          rows(V) == rows(nst) & cols(V) == rows(nst) & tq_same(V, V') &
          tq_samestr(st_matrixcolstripe("TQ_Vr"), nst) & tq_samestr(st_matrixrowstripe("TQ_Vr"), nst))
    tq_ok(tag + ": no missing value in V", !missing(V))

    // the rotated estimates, aligned to each reference
    tq_sol(st_matrix("TQ_nb"), nst, ind, fac, Lam, Psi, R, mL, mC, mR)
    for (src = 1; src <= 2; src++) {
        srcname = (src == 1 ? "lavaan" : "Mplus")
        if (src == 1) {
            tabs = 1e-5
            trel = 1e-4
        }
        else {
            tabs = 1e-4
            trel = 1e-3
        }
        cnt = tq_ref(src, c, ind, fn, Lr, mLr, Cr, mCr, Rr, mRr)
        tq_ok(tag + " " + srcname + ": the fixture has loading rows, " + (c == "mbz" ? "2" : "6") +
              " factor covariance rows and " + (c == "mbr" ? "1" : "0") + " rescov rows (" + strofreal(cnt[1]) + ", " +
              strofreal(cnt[2]) + ", " + strofreal(cnt[3]) + ")",
              cnt[1] > 0 & cnt[2] == (c == "mbz" ? 2 : 6) & cnt[3] == (c == "mbr" ? 1 : 0))
        tq_alignall(tag + " " + srcname, Lam, Lr, mLr, BC, pf, sg, dbv, dsv)
        tq_ok(tag + " " + srcname + ": each block's alignment is within the tier's estimate row and unambiguous (second best > 0.1)",
              all(dbv :<= tabs + trel) & all(dsv :> 0.1))
        rv = tq_vcmp(c, src, V, nst, ind, fn, pf, sg, rbk)
        if (src == 1) {
            nest = sum((TQ_LC :== c) :& (TQ_LQ :== "est"))
        }
        else {
            nest = sum((TQ_XC :== c) :& (TQ_XQ :== "est"))
        }
        tq_ok(tag + " " + srcname + (src == 1 ? " (covariances, element form)" : " (tier 3, counted)") +
              ": every covariance element of the fixture is matched and within the tier (worst ratio " +
              strofreal(rv[3], "%9.2e") + ", " + strofreal(rv[1]) + " elements, " + strofreal(rv[4]) + " unmatched)",
              rv[2] == 0 & rv[4] == 0 & rv[1] == nest * (nest + 1) / 2 & rv[9] == rv[1])
        // spec 7.2 (A3.9) requires the SE row for SEs and the element form for covariances; neither decides for the
        // other. Tier 2 is asserted since D12c (2026-12-21): the four misses D12a printed here (mbf F3=~y12; mbz F2=~y1,
        // F2=~y2, F4=~y7) were lavaan's optimizer stopping short of its own minimum, and the fixtures now come from
        // its Gauss-Newton optimizer (E-127). No tolerance changed
        tq_ok(tag + " " + srcname + ": every SE (" + strofreal(rv[10]) + " of " + strofreal(nest) +
              ") within spec 7.2's " + (src == 1 ? "tier-2 SE row 1e-8 + 1e-5 SE" : "tier-3 SE row 1e-4 + 1e-3 SE"),
              rv[11] == 0 & rv[10] == nest)
        if (src == 1) {
            // non-vacuity floors, chosen after measuring the reference fixture (header)
            tq_ok(tag + " lavaan: non-vacuity, block1 x block2 elements above 100 tol: " + strofreal(rv[5]) + " >= 80",
                  rv[5] >= 80)
            if (c == "mbz") {
                tq_ok(tag + " lavaan: no Psi_kl element exists in the fixture (fixed 0, nothing compared 0 against 0)",
                      rv[6] == 0 & rv[7] == 0)
            }
            else {
                tq_ok(tag + " lavaan: non-vacuity, Psi_kl x block elements above 100 tol: " + strofreal(rv[6]) + " >= 80",
                      rv[6] >= 80)
                tq_ok(tag + " lavaan: non-vacuity, Psi_kl x Psi_kl elements above 100 tol: " + strofreal(rv[7]) + " >= 8",
                      rv[7] >= 8)
            }
        }
    }

    // the columns without a fixture row: none, except mbz's four fixed-0 cross covariances, whose rows and
    // columns of V are exactly 0
    used = J(rows(nst), 1, 0)
    pf = 1..4
    sg = J(1, 4, 1)
    for (k = 1; k <= rows(TQ_LC); k++) {
        if (TQ_LC[k] == c & TQ_LQ[k] == "est") {
            tq_lab(TQ_LL[k], ind, fn, pf, sg, rbk, nst, cc, sgn, typ)
            if (cc > 0) {
                used[cc] = used[cc] + 1
            }
        }
    }
    nun = 0
    ok  = 1
    for (j = 1; j <= rows(nst); j++) {
        if (used[j] == 0) {
            nun++
            if (!(c == "mbz" & substr(nst[j, 2], 1, 4) == "cov(" & all(V[j, .] :== 0) & all(V[., j] :== 0))) {
                ok = 0
            }
        }
    }
    tq_ok(tag + ": the columns without a lavaan est row are " + (c == "mbz" ? "exactly the four fixed-0 cross covariances (zero rows and columns of V)" : "none") +
          " (" + strofreal(nun) + ")", ok & nun == (c == "mbz" ? 4 : 0))

    // a measurement for the owner's decision 6(d), PRINTED, not asserted: a shared item's admissibility
    if (c == "mbi") {
        b0 = st_matrix("TQ_bn")
        tq_sol(b0, st_matrixcolstripe("TQ_bn"), ind, fac, Lb, Pb, Rb, mLb, mCb, mRb)
        s1 = sum(Lb[4, 1..2] :^ 2)
        s2 = sum(Lb[4, 3..4] :^ 2)
        h2 = Lb[4, .] * Pb * Lb[4, .]'
        printf("{txt}  A case mbi, MEASUREMENT (decision 6(d), printed, not asserted): shared item y4 at the echelon point: sum of squares on block 1 %9.6f, on block 2 %9.6f, full communality (Lambda Psi Lambda')_44 %9.6f; rot_inadm of rotate_mb: '%s'\n",
               s1, s2, h2, st_local("rot_inadm"))
    }
}

// ---- the test's own geomin gradient and GPA stationarity (tm_dq, tm_unit, tm_gradp, tm_tang, tm_gt) -------
real matrix tq_dq(real matrix L, real scalar eps)
{
    real colvector r
    real scalar j

    r = J(rows(L), 1, 1)
    for (j = 1; j <= cols(L); j++) {
        r = r :* (L[., j] :^ 2 :+ eps)
    }
    r = r :^ (1 / cols(L))
    return((2 / cols(L)) :* L :/ (L :^ 2 :+ eps) :* r)
}

real matrix tq_unit(real matrix X)
{
    return(X :/ sqrt(colsum(X :^ 2)))
}

// the single block's projected gradient at T (Lambda = A (T')^-1)
real matrix tq_gradp(real matrix A, real matrix T, real scalar eps)
{
    real matrix L, G

    L = A * luinv(T')
    G = -(L' * tq_dq(L, eps) * luinv(T))'
    return(G - T * diag(colsum(T :* G)))
}

// an orthonormal basis (m x (m-1)) of the complement of the unit vector t
real matrix tq_tang(real colvector t)
{
    real matrix U
    real colvector v, w
    real scalar m, c, i, nb, best

    m = rows(t)
    U = J(m, 0, .)
    for (c = 1; c <= m - 1; c++) {
        best = -1
        w    = J(m, 1, 0)
        for (i = 1; i <= m; i++) {
            v    = J(m, 1, 0)
            v[i] = 1
            v    = v - t * (t' * v)
            if (cols(U) > 0) {
                v = v - U * (U' * v)
            }
            v = v - t * (t' * v)
            if (cols(U) > 0) {
                v = v - U * (U' * v)
            }
            nb = sqrt(sum(v :^ 2))
            if (nb > best) {
                best = nb
                w    = v / nb
            }
        }
        U = U, w
    }
    return(U)
}

real colvector tq_gt(real matrix A, real matrix T, real scalar eps, real matrix Ub, real rowvector cj)
{
    real matrix Gp
    real colvector g
    real scalar q

    Gp = tq_gradp(A, T, eps)
    g  = J(cols(Ub), 1, .)
    for (q = 1; q <= cols(Ub); q++) {
        g[q] = Ub[., q]' * Gp[., cj[q]]
    }
    return(g)
}

// the tangent Jacobian of the projected gradient, central differences of step h
real matrix tq_hess(real matrix A, real matrix T, real scalar eps, real matrix Ub, real rowvector cj,
                    real scalar h)
{
    real matrix H, Tp, Tm
    real scalar q, n

    n = cols(Ub)
    H = J(n, n, .)
    for (q = 1; q <= n; q++) {
        Tp = T
        Tm = T
        Tp[., cj[q]] = tq_unit(T[., cj[q]] + h * Ub[., q])
        Tm[., cj[q]] = tq_unit(T[., cj[q]] - h * Ub[., q])
        H[., q] = (tq_gt(A, Tp, eps, Ub, cj) - tq_gt(A, Tm, eps, Ub, cj)) / (2 * h)
    }
    return(H)
}

// Newton on block k's stationarity, from T, to the residual floor. T replaced by the best iterate; rho its
// Frobenius residual; smin the smallest singular value of the last tangent Jacobian (missing at m = 1); nit
// the number of accepted steps
void tq_polish(real matrix A, real scalar eps, real matrix T, real scalar rho, real scalar smin, real scalar nit)
{
    real matrix Ub, U, Hq, Tn
    real colvector g, dy
    real rowvector cj
    real scalar m, n, q, j, l, it, rn, r0

    m    = cols(T)
    rho  = sqrt(sum(tq_gradp(A, T, eps) :^ 2))
    smin = .
    nit  = 0
    if (m < 2) {
        return
    }
    n = m * (m - 1)
    for (it = 1; it <= 25; it++) {
        Ub = J(m, n, .)
        cj = J(1, n, .)
        q  = 0
        for (j = 1; j <= m; j++) {
            U = tq_tang(T[., j])
            for (l = 1; l <= m - 1; l++) {
                q++
                Ub[., q] = U[., l]
                cj[q]    = j
            }
        }
        g    = tq_gt(A, T, eps, Ub, cj)
        Hq   = tq_hess(A, T, eps, Ub, cj, 1e-6)
        smin = min(svdsv(Hq))
        dy   = lusolve(Hq, -g)
        Tn   = T
        for (q = 1; q <= n; q++) {
            Tn[., cj[q]] = Tn[., cj[q]] + Ub[., q] * dy[q]
        }
        Tn = tq_unit(Tn)
        rn = sqrt(sum(tq_gradp(A, Tn, eps) :^ 2))
        if (missing(rn)) {
            return
        }
        if (rn >= rho) {
            return
        }
        r0  = rho
        T   = Tn
        rho = rn
        nit = it
        if (rho <= 1e-15) {
            return
        }
        if (rho > 0.5 * r0) {
            return
        }
    }
}

// ---- the block's items and A (rows: items with a loading column on the block's first factor of the factor
// line, in the indicator line's order; columns: the block's factors in the factor line's order) ------------
real matrix tq_getA(real rowvector b, string matrix stp, string rowvector ind, string rowvector fac,
                    string scalar lablist, string rowvector items, string rowvector blk)
{
    string rowvector lab
    real matrix A
    real scalar j, f, c

    lab = tokens(lablist)
    blk = J(1, 0, "")
    for (f = 1; f <= cols(fac); f++) {
        if (anyof(lab, fac[f])) {
            blk = blk, fac[f]
        }
    }
    items = J(1, 0, "")
    for (j = 1; j <= cols(ind); j++) {
        if (tq_col(stp, ind[j], blk[1]) > 0) {
            items = items, ind[j]
        }
    }
    A = J(cols(items), cols(blk), .)
    for (j = 1; j <= cols(items); j++) {
        for (f = 1; f <= cols(blk); f++) {
            c = tq_col(stp, items[j], blk[f])
            if (c == 0) {
                _error(3498, "tq_getA: a block loading is not in the table")
            }
            A[j, f] = b[c]
        }
    }
    return(A)
}

// ---- the test's OWN table map (derivation ES-MB1(a) / ES-MB3: Lambda_k A_k (T_k')^-1, Phi_kk T_k'T_k,
// B_oe_k B_oe (T_k')^-1, Psi_e_k_o T_k' Psi, Psi_kl T_k' Psi_kl T_l, everything else unchanged), by name.
// b: the unrotated value of every column of stp; Ts: the blocks' T stacked by rows (block k in rows
// off[k] + 1 .. off[k] + mv[k], first mv[k] columns), T_k unit columns, rotated column j named by the j-th name
// of block k's list. Returns the rotated value of EVERY column of stp (the posted ones are read by name).
real rowvector tq_map(real rowvector b, string matrix stp, string rowvector fac, string rowvector ind,
                      string rowvector blocks, real matrix Ts, real rowvector off, real rowvector mv)
{
    real rowvector vals, blkof
    string rowvector lab, blk, items, outf, labl, blkl
    real matrix A, T, Tl, Minv, L, Phi, B0, Q0, Brot, Prot, Pkl, Pst
    real scalar K, k, l, j, f, g, o, c, m, no, r, s, p, ml

    vals  = b
    K     = cols(blocks)
    blkof = tq_blkof(fac, blocks)
    outf  = J(1, 0, "")
    for (f = 1; f <= cols(fac); f++) {
        if (blkof[f] == 0) {
            outf = outf, fac[f]
        }
    }
    no = cols(outf)
    for (k = 1; k <= K; k++) {
        lab  = tokens(blocks[k])
        m    = cols(lab)
        A    = tq_getA(b, stp, ind, fac, blocks[k], items, blk)
        p    = cols(items)
        T    = Ts[|off[k] + 1, 1 \ off[k] + m, m|]
        Minv = luinv(T')
        L    = A * Minv
        for (j = 1; j <= p; j++) {
            for (f = 1; f <= m; f++) {
                vals[tq_col(stp, items[j], lab[f])] = L[j, f]
            }
        }
        Phi = T' * T
        for (f = 1; f < m; f++) {
            for (g = f + 1; g <= m; g++) {
                vals[tq_col(stp, "/", tq_covname(fac, lab[f], lab[g]))] = Phi[f, g]
            }
        }
        if (no > 0) {
            B0 = J(no, m, 0)
            Q0 = J(no, m, 0)
            for (o = 1; o <= no; o++) {
                for (f = 1; f <= m; f++) {
                    c = tq_col(stp, outf[o], blk[f])
                    if (c > 0) {
                        B0[o, f] = b[c]
                    }
                    c = tq_col(stp, "/", tq_covname(fac, outf[o], blk[f]))
                    if (c > 0) {
                        Q0[o, f] = b[c]
                    }
                }
            }
            Brot = B0 * Minv
            Prot = T' * Q0'
            for (o = 1; o <= no; o++) {
                for (f = 1; f <= m; f++) {
                    c = tq_col(stp, outf[o], lab[f])
                    if (c > 0) {
                        vals[c] = Brot[o, f]
                    }
                    c = tq_col(stp, "/", tq_covname(fac, outf[o], lab[f]))
                    if (c > 0) {
                        vals[c] = Prot[f, o]
                    }
                }
            }
        }
    }
    for (k = 1; k < K; k++) {
        for (l = k + 1; l <= K; l++) {
            lab  = tokens(blocks[k])
            labl = tokens(blocks[l])
            m    = cols(lab)
            ml   = cols(labl)
            A    = tq_getA(b, stp, ind, fac, blocks[k], items, blk)
            A    = tq_getA(b, stp, ind, fac, blocks[l], items, blkl)
            Pkl  = J(m, ml, 0)
            for (r = 1; r <= m; r++) {
                for (s = 1; s <= ml; s++) {
                    c = tq_col(stp, "/", tq_covname(fac, blk[r], blkl[s]))
                    if (c > 0) {
                        Pkl[r, s] = b[c]
                    }
                }
            }
            T   = Ts[|off[k] + 1, 1 \ off[k] + m, m|]
            Tl  = Ts[|off[l] + 1, 1 \ off[l] + ml, ml|]
            Pst = T' * Pkl * Tl
            for (r = 1; r <= m; r++) {
                for (s = 1; s <= ml; s++) {
                    c = tq_col(stp, "/", tq_covname(fac, lab[r], labl[s]))
                    if (c > 0) {
                        vals[c] = Pst[r, s]
                    }
                }
            }
        }
    }
    return(vals)
}

// the rotated e(b) of a perturbed echelon vector, re-solving block kb's stationarity (kb = 0: none) from the
// base T; rcols the bn column of each rotated column
real rowvector tq_rerot(real rowvector bp, string matrix stp, string rowvector fac, string rowvector ind,
                        string rowvector blocks, real matrix Ts, real rowvector off, real rowvector mv,
                        real rowvector epsv, real scalar kb, real colvector rcols)
{
    string rowvector items, blk
    real matrix A, T, Ts2
    real scalar rho, smin, nit, m
    real rowvector vals

    Ts2 = Ts
    if (kb > 0) {
        m = mv[kb]
        A = tq_getA(bp, stp, ind, fac, blocks[kb], items, blk)
        T = Ts[|off[kb] + 1, 1 \ off[kb] + m, m|]
        tq_polish(A, epsv[kb], T, rho, smin, nit)
        Ts2[|off[kb] + 1, 1 \ off[kb] + m, m|] = T
    }
    vals = tq_map(bp, stp, fac, ind, blocks, Ts2, off, mv)
    return(vals[rcols'])
}

// ---- check B helpers: the exact structure of J (ES-MB3(b)), the hook H -----------------------------------
// every rotated row by its class (own classification), against the zero pattern; returns the number of rows
// tested per class 1 3 7 8 11 and the booleans; prints and asserts
void tq_jstruct(string scalar tag, real matrix Jm, real matrix Hm, string matrix stp, string matrix rst,
                real colvector rcols, string rowvector ind, string rowvector fac, real rowvector blkof,
                real matrix Vu, real rowvector mv, real scalar expect11)
{
    real colvector cl, bk, bl, fr, allow, bad, ak, al, na
    string colvector oe
    string rowvector pe
    real scalar c, mc, kd, k, l, ok1, ok2, ok3, ok4, ok5, ok6, n1, n3, n7, n8, n11, K, i, rowsH, colsH, r0, c0, okH, kk

    cl = tq_cls(stp, ind, fac, blkof, bk, bl)
    fr = (diagonal(Vu) :> 0)
    K  = cols(mv)
    // the outside end of every block-outside covariance column
    oe = J(rows(stp), 1, "")
    for (i = 1; i <= rows(stp); i++) {
        if (cl[i] == 8) {
            pe = tq_ends(stp[i, 2])
            oe[i] = (blkof[tq_pos(fac, pe[1])] > 0 ? pe[2] : pe[1])
        }
    }
    ok1 = 1
    ok2 = 1
    ok3 = 1
    ok4 = 1
    ok5 = 1
    ok6 = 1
    n1  = 0
    n3  = 0
    n7  = 0
    n8  = 0
    n11 = 0
    for (c = 1; c <= rows(rcols); c++) {
        mc = rcols[c]
        kd = cl[mc]
        if (kd == 2 | kd == 4 | kd == 5 | kd == 9 | kd == 10) {
            // identity rows: exactly the unit row of the column itself
            if (Jm[c, mc] != 1 | sum(abs(Jm[c, .])) != 1) {
                ok1 = 0
            }
        }
        else if (kd == 1 | kd == 7) {
            k     = bk[mc]
            ak    = selectindex(fr :& (cl :== 1) :& (bk :== k))
            allow = (cl :== 5) :| (fr :& (cl :== 1) :& (bk :== k))
            bad   = selectindex(!allow)
            if (rows(bad) > 0) {
                if (any(Jm[c, bad'] :!= 0)) {
                    ok2 = 0
                }
            }
            if (max(abs(Jm[c, ak'])) <= 1e-8) {
                ok3 = 0
            }
            if (kd == 1) {
                n1++
            }
            else {
                n7++
            }
        }
        else if (kd == 3) {
            k     = bk[mc]
            ak    = selectindex(fr :& (cl :== 1) :& (bk :== k))
            allow = ((cl :== 3) :& (bk :== k) :& (stp[., 1] :== stp[mc, 1])) :| (fr :& (cl :== 1) :& (bk :== k))
            bad   = selectindex(!allow)
            if (any(Jm[c, bad'] :!= 0)) {
                ok4 = 0
            }
            if (max(abs(Jm[c, ak'])) <= 1e-8) {
                ok4 = 0
            }
            n3++
        }
        else if (kd == 8) {
            k     = bk[mc]
            ak    = selectindex(fr :& (cl :== 1) :& (bk :== k))
            allow = ((cl :== 8) :& (bk :== k) :& (oe :== oe[mc])) :| (fr :& (cl :== 1) :& (bk :== k))
            bad   = selectindex(!allow)
            if (any(Jm[c, bad'] :!= 0)) {
                ok5 = 0
            }
            if (max(abs(Jm[c, ak'])) <= 1e-8) {
                ok5 = 0
            }
            n8++
        }
        else if (kd == 11) {
            if (!fr[mc]) {
                continue
            }
            k     = bk[mc]
            l     = bl[mc]
            ak    = selectindex(fr :& (cl :== 1) :& (bk :== k))
            al    = selectindex(fr :& (cl :== 1) :& (bk :== l))
            allow = ((cl :== 11) :& (bk :== k) :& (bl :== l)) :| (fr :& (cl :== 1) :& (bk :== k)) :| (fr :& (cl :== 1) :& (bk :== l))
            bad   = selectindex(!allow)
            if (any(Jm[c, bad'] :!= 0)) {
                ok6 = 0
            }
            // a Psi_kl row reads BOTH blocks' a (the only rows that do): nonzero on each block with
            // m >= 2. A block with m = 1 has no rotation freedom (T = +-1, H_k has no rows), so the row
            // reads its a EXACTLY zero (main session, 2026-12-19: the drafted check required nonzero on
            // both, which ES-MB3(b) contradicts at m_k = 1; found by the first run on case m1)
            if (mv[k] >= 2) {
                if (max(abs(Jm[c, ak'])) <= 1e-8) {
                    ok6 = 0
                }
            }
            else if (any(Jm[c, ak'] :!= 0)) {
                ok6 = 0
            }
            if (mv[l] >= 2) {
                if (max(abs(Jm[c, al'])) <= 1e-8) {
                    ok6 = 0
                }
            }
            else if (any(Jm[c, al'] :!= 0)) {
                ok6 = 0
            }
            n11++
        }
    }
    tq_ok(tag + ": the identity rows (outside loadings, paths among outside factors, thresholds, outside (co)variances, rescov) are exactly unit rows",
          ok1)
    tq_ok(tag + ": " + strofreal(n1 + n7) + " blk rows (" + strofreal(n1) + " loadings, " + strofreal(n7) + " correlations) are zero outside the thresholds and a_k",
          ok2 & n1 > 0)
    tq_ok(tag + ": every blk row is nonzero (> 1e-8) somewhere on its own block's a",
          ok3)
    if (n3 > 0) {
        tq_ok(tag + ": " + strofreal(n3) + " B_oe rows are zero outside the same outside factor's B columns of the block and a_k, and nonzero on a_k",
              ok4)
    }
    if (n8 > 0) {
        tq_ok(tag + ": " + strofreal(n8) + " Psi_eo rows are zero outside the same outside factor's covariance columns of the block and a_k, and nonzero on a_k",
              ok5)
    }
    if (expect11) {
        tq_ok(tag + ": " + strofreal(n11) + " free Psi_kl rows (non-vacuity: at least 1) are zero outside X_kl, a_k and a_l, nonzero on the a of each block with m >= 2, exactly zero on the a of a block with m = 1",
              ok6 & n11 >= 1)
    }
    // H = blockdiag(H_1, ..., H_K): rows the y of every block (m_k (m_k - 1)), columns the a of every block
    na = J(K, 1, 0)
    for (k = 1; k <= K; k++) {
        na[k] = sum(fr :& (cl :== 1) :& (bk :== k))
    }
    rowsH = sum(mv :* (mv :- 1))
    colsH = sum(na)
    okH   = (rows(Hm) == rowsH & cols(Hm) == colsH)
    if (okH & rowsH > 0) {
        r0 = 0
        c0 = 0
        for (k = 1; k <= K; k++) {
            for (kk = 1; kk <= K; kk++) {
                if (k != kk & mv[k] > 1) {
                    if (any(Hm[|r0 + 1, 1 + sum(na[1..kk]) - na[kk] \ r0 + mv[k] * (mv[k] - 1), sum(na[1..kk])|] :!= 0)) {
                        okH = 0
                    }
                }
            }
            r0 = r0 + mv[k] * (mv[k] - 1)
        }
    }
    tq_ok(tag + ": the hook H is " + strofreal(rows(Hm)) + " x " + strofreal(cols(Hm)) + " (sum m(m-1) by sum of the free a) and exactly zero off its diagonal blocks",
          okH)
}

// ---- check B: one case ------------------------------------------------------------------------------------
void tq_fdcase(string scalar tag, string scalar c, string scalar blocks, string scalar epsl)
{
    external real scalar TQ_N, TQ_NF
    string scalar txt, wl
    string rowvector lines, ind, fac, blkl, items, blk
    string matrix stp, rst, nst
    real rowvector b, mv, off, epsv, rhov, sminv, epsTk, bp, fp, fm, fp2, fm2, gam, ccls, bound, errc, base, rpol
    real colvector rcols, fr, cl, bk, bl, jj, rr, sv
    real matrix Vu, Ts, A, T, L, Phi, Jm, Hm, DR, TI, Ts2, Ub, U, Jn, Vg, Vr
    real scalar K, k, m, nth, i, j, q, l, h, s, hg, epsA, cmax, kb, ret, jm, ncol, nfail, worst, ratio, bmax, vd, c0
    real scalar rho, smin, nit, flo, ok, r, cc, rowsel, dq2, e1, e2, et
    real rowvector blkof
    pointer() scalar pJ, pH

    txt = tq_fit(c, 1, 4, "TQ_bn", "TQ_V")
    if (txt == "") {
        tq_ok(tag + ": the hand echelon fit converged", 0)
        return
    }
    tq_ok(tag + ": the hand echelon fit converged", 1)
    lines = tq_split(txt)
    fac   = tokens(substr(lines[1], 8, .))
    ind   = tokens(substr(lines[2], 5, .))
    blkl  = tq_blocklist(blocks)
    K     = cols(blkl)
    blkof = tq_blkof(fac, blkl)
    b     = st_matrix("TQ_bn")
    stp   = st_matrixcolstripe("TQ_bn")
    Vu    = st_matrix("TQ_V")
    dwlsmv_m11_efa_rotate_mb("TQ_bn", txt, blocks, epsl, "", "TQ_nb", "TQ_l", "TQ_p", "TQ_i")
    TI    = st_matrix("TQ_i")
    epsv  = TI[., 7]'
    rst   = st_matrixcolstripe("TQ_nb")
    rcols = J(rows(rst), 1, 0)
    for (i = 1; i <= rows(rst); i++) {
        rcols[i] = tq_col(stp, rst[i, 1], rst[i, 2])
    }
    tq_ok(tag + ": every rotated column is a column of the echelon table, by name", all(rcols :> 0))

    // the base T of each block from the posted Lambda (T' = qrsolve(Lambda, A)), then polished
    mv   = J(1, K, 0)
    off  = J(1, K, 0)
    for (k = 1; k <= K; k++) {
        mv[k] = cols(tokens(blkl[k]))
        if (k > 1) {
            off[k] = off[k - 1] + mv[k - 1]
        }
    }
    Ts    = J(sum(mv), max(mv), 0)
    rhov  = J(1, K, 0)
    sminv = J(1, K, .)
    epsTk = J(1, K, 0)
    gam   = J(1, K, 0)
    ok    = 1
    for (k = 1; k <= K; k++) {
        m = mv[k]
        A = tq_getA(b, stp, ind, fac, blkl[k], items, blk)
        L = st_matrix("TQ_l" + strofreal(k))
        T = qrsolve(L, A)'
        T = tq_unit(T)
        tq_polish(A, epsv[k], T, rho, smin, nit)
        Ts[|off[k] + 1, 1 \ off[k] + m, m|] = T
        rhov[k]  = rho
        sminv[k] = smin
        printf("{txt}  %s block %g (m = %g, eps %g): polished residual %9.2e after %g steps, smallest tangent singular value %9.2e\n",
               tag, k, m, epsv[k], rho, nit, smin)
        if (m >= 2) {
            // the polish test STARTED OFF THE SOLUTION (a step started at a solution cannot test the step): the
            // first column turned by 1e-3 along a tangent, the second by -1e-3; must come back to the same T
            Ub = tq_tang(T[., 1])
            Phi = T
            Phi[., 1] = tq_unit(T[., 1] + 1e-3 * Ub[., 1])
            Ub = tq_tang(T[., 2])
            Phi[., 2] = tq_unit(T[., 2] - 1e-3 * Ub[., 1])
            rho = sqrt(sum(tq_gradp(A, Phi, epsv[k]) :^ 2))
            tq_ok(tag + " block " + strofreal(k) + ": the polish test starts off the solution (residual " + strofreal(rho, "%9.2e") + " > 1e-8)",
                  rho > 1e-8)
            tq_polish(A, epsv[k], Phi, rho, smin, nit)
            tq_ok(tag + " block " + strofreal(k) + ": Newton from the off-solution start reaches residual <= 1e-12 (" + strofreal(rho, "%9.2e") + ") and the same T (max |dT| " +
                  strofreal(max(abs(Phi - T)), "%9.2e") + " <= 4 (rho + floor) / smin)",
                  rho <= 1e-12 & max(abs(Phi - T)) <= 4 * (rho + rhov[k] + 2 * 100 * epsilon(1) * max((1, max(abs(L))))) / sminv[k] + 1e-13)
        }
    }

    // the table map at the polished T, posted as the rotated e(b), Lambda_k and Phi_k; production's J there
    base = tq_map(b, stp, fac, ind, blkl, Ts, off, mv)
    rpol = base[rcols']
    st_matrix("TQ_rb", rpol)
    st_matrixcolstripe("TQ_rb", rst)
    cmax = 1
    for (k = 1; k <= K; k++) {
        m = mv[k]
        A = tq_getA(b, stp, ind, fac, blkl[k], items, blk)
        T = Ts[|off[k] + 1, 1 \ off[k] + m, m|]
        L = A * luinv(T')
        st_matrix("TQ_pl" + strofreal(k), L)
        st_matrix("TQ_pp" + strofreal(k), T' * T)
        cmax = max((cmax, cond(T' * T)))
        // the floor of the stationarity's own arithmetic
        flo = 100 * epsilon(1) * max((1, sqrt(sum(tq_dq(L, epsv[k]) :^ 2)) * sqrt(sum(L :^ 2)))) * max((1, cond(T)))
        // Gamma_k: the gain of the test's table map on block k's tangent coordinates (forward difference)
        hg = 1e-6
        if (m >= 2) {
            gam[k] = 0
            for (j = 1; j <= m; j++) {
                Ub = tq_tang(T[., j])
                for (l = 1; l <= m - 1; l++) {
                    Ts2 = Ts
                    U = T
                    U[., j] = tq_unit(T[., j] + hg * Ub[., l])
                    Ts2[|off[k] + 1, 1 \ off[k] + m, m|] = U
                    gam[k] = max((gam[k], max(abs(tq_map(b, stp, fac, ind, blkl, Ts2, off, mv) - base)) / hg))
                }
            }
            epsTk[k] = gam[k] * (rhov[k] + flo) / sminv[k]
        }
        printf("{txt}  %s block %g: gain Gamma %9.2e, floor %9.2e, eps_T %9.2e\n", tag, k, gam[k], flo, epsTk[k])
    }
    epsA = 100 * epsilon(1) * max((1, max(abs(rpol)))) * max((1, cmax))
    tq_ok(tag + ": the polished table differs from production's rotated e(b) by " + strofreal(max(abs(rpol - st_matrix("TQ_nb"))), "%9.2e") +
          " (printed bound: the stall residual over the curvature; asserted below 1e-3)",
          max(abs(rpol - st_matrix("TQ_nb"))) < 1e-3)

    // DIAGNOSTIC, printed, not asserted (owner, 2026-12-19, point 4): the SE of every loading at
    // production's rotation (TQ_nb) and at the polished one (TQ_rb), so a miss against lavaan's SE row
    // can be told apart from the stall of production's rotation. Production's V first: the polished
    // call below sets the hooks that the J check reads.
    tq_hooks(0)
    (void) _stata("capture matrix drop TQ_Vq", 1)
    ret = dwlsmv_m11_efa_se_mb("TQ_bn", "TQ_V", txt, "TQ_nb", "TQ_l", "TQ_p", "TQ_Vq", blocks, "TQ_i")
    if (ret == 0) {
        (void) _stata("capture matrix drop TQ_Vr", 1)
        ret = dwlsmv_m11_efa_se_mb("TQ_bn", "TQ_V", txt, "TQ_rb", "TQ_pl", "TQ_pp", "TQ_Vr", blocks, "TQ_i")
    }
    if (ret == 0) {
        Vg = st_matrix("TQ_Vq")
        Vr = st_matrix("TQ_Vr")
        nst = st_matrixcolstripe("TQ_Vq")
        worst = 0
        for (i = 1; i <= rows(nst); i++) {
            if (anyof(ind, nst[i, 1]) & Vg[i, i] > 0) {
                ratio = abs(sqrt(Vr[i, i]) - sqrt(Vg[i, i])) / sqrt(Vg[i, i])
                worst = max((worst, ratio))
                if (anyof(("y12:F3", "y1:F2", "y2:F2", "y7:F4"), nst[i, 1] + ":" + nst[i, 2])) {
                    printf("{txt}  %s POLISH DIAGNOSTIC: %s=~%s SE production %16.12f polished %16.12f rel %9.2e\n",
                           tag, nst[i, 2], nst[i, 1], sqrt(Vg[i, i]), sqrt(Vr[i, i]), ratio)
                }
            }
        }
        printf("{txt}  %s POLISH DIAGNOSTIC: largest relative change of a loading SE from production's rotation to the polished one %9.2e\n",
               tag, worst)
    }

    tq_hooks(1)
    (void) _stata("capture matrix drop TQ_Vr", 1)
    ret = dwlsmv_m11_efa_se_mb("TQ_bn", "TQ_V", txt, "TQ_rb", "TQ_pl", "TQ_pp", "TQ_Vr", blocks, "TQ_i")
    tq_ok(tag + ": se_mb at the polished point returns 0 (status '" + st_local("rot_se_status") + "')", ret == 0)
    if (ret != 0) {
        tq_hooks(0)
        return
    }
    pJ = findexternal("dwlsmv_m11_efa_J")
    pH = findexternal("dwlsmv_m11_efa_H")
    Jm = *pJ
    Hm = *pH
    Vr = st_matrix("TQ_Vr")
    tq_hooks(0)
    tq_ok(tag + ": J is " + strofreal(rows(Jm)) + " x " + strofreal(cols(Jm)) + ", rotated e(b) by bn",
          rows(Jm) == cols(rpol) & cols(Jm) == cols(b))

    // the structure of J and H
    // mbz fixes its four cross-block covariances at 0 by design: it has no free Psi_kl row, so the Psi_kl
    // structure check does not apply there (not counted, never a vacuous pass; mbz added to B 2026-12-19)
    if (c == "mbz") {
        printf("{txt}  %s: no free Psi_kl row by design (cross covariances fixed 0); the Psi_kl structure check does not apply\n", tag)
    }
    tq_jstruct(tag, Jm, Hm, stp, rst, rcols, ind, fac, blkof, Vu, mv, c != "mbz")

    // V = J Vu J' (the cores come from release A's chain: rounding only)
    Vg = Jm * Vu * Jm'
    Vg = (Vg + Vg') / 2
    vd = max(abs(Vg - Vr)) / max(abs(Vr))
    tq_ok(tag + ": V = J Vu J' (relative max difference " + strofreal(vd, "%9.2e") + " <= 1e-12)", !missing(vd) & vd <= 1e-12)

    // finite differences of the re-rotation, every free column
    cl = tq_cls(stp, ind, fac, blkof, bk, bl)
    fr = (diagonal(Vu) :> 0)
    s  = sqrt(min(epsv))
    h  = 0.01 * s
    DR = J(rows(Jm), cols(Jm), 0)
    bound = J(1, cols(b), 0)
    errc  = J(1, cols(b), 0)
    nfail = 0
    worst = 0
    bmax  = 0
    wl    = ""
    for (j = 1; j <= cols(b); j++) {
        if (!fr[j]) {
            continue
        }
        kb = 0
        if (cl[j] == 1) {
            kb = bk[j]
        }
        bp = b
        bp[j] = b[j] + h
        fp = tq_rerot(bp, stp, fac, ind, blkl, Ts, off, mv, epsv, kb, rcols)
        bp[j] = b[j] - h
        fm = tq_rerot(bp, stp, fac, ind, blkl, Ts, off, mv, epsv, kb, rcols)
        bp[j] = b[j] + 2 * h
        fp2 = tq_rerot(bp, stp, fac, ind, blkl, Ts, off, mv, epsv, kb, rcols)
        bp[j] = b[j] - 2 * h
        fm2 = tq_rerot(bp, stp, fac, ind, blkl, Ts, off, mv, epsv, kb, rcols)
        DR[., j] = ((4 * (fp - fm) / (2 * h) - (fp2 - fm2) / (4 * h)) / 3)'
        errc[j] = max(abs(DR[., j] - Jm[., j]))
        jm = max((1, max(abs(Jm[., j]))))
        et = 0
        if (kb > 0) {
            et = epsTk[kb]
        }
        bound[j] = 10 * (1.5 * (et + epsA) / h + 4 * (h / s)^4 * jm) + 1e-10 * jm
        if (errc[j] > bound[j] | missing(errc[j])) {
            nfail++
        }
        if (errc[j] / bound[j] > worst) {
            worst = errc[j] / bound[j]
            wl    = stp[j, 1] + ":" + stp[j, 2]
        }
        if (bound[j] / jm > bmax) {
            bmax = bound[j] / jm
        }
    }
    ncol = sum(fr)
    printf("{txt}  %s: %g free columns, step h = %g, eps_A %9.2e, worst error/bound %9.2e at %s, largest bound/max(1,|J|) %9.2e\n",
           tag, ncol, h, epsA, worst, wl, bmax)
    tq_ok(tag + " DECIDING: J equals the central-difference Richardson derivative of the polished re-rotation, every free column, within the derived bound (" +
          strofreal(nfail) + " columns beyond)", nfail == 0 & ncol > 0)
    tq_ok(tag + ": non-vacuity, the bound is at most 1e-4 per unit of max(1,|J|) (" + strofreal(bmax, "%9.2e") + ")", bmax <= 1e-4)

    // negative controls, one per row class present: a 1% change of the largest entry on a-columns must exceed
    // the bound of its column (the bound's own floor: 1% of the entry > 10 bound)
    ccls = (1, 3, 8, 11)
    for (q = 1; q <= cols(ccls); q++) {
        rowsel = 0
        cc     = 0
        e1     = 0
        for (i = 1; i <= rows(rcols); i++) {
            if (cl[rcols[i]] != ccls[q] | !fr[rcols[i]]) {
                continue
            }
            for (j = 1; j <= cols(b); j++) {
                if (!(cl[j] == 1 & fr[j])) {
                    continue
                }
                // class 11: the entries on the LATER block's a (what M2 drops); the others: the row's own block
                if (ccls[q] == 11) {
                    if (bk[j] != bl[rcols[i]]) {
                        continue
                    }
                }
                else {
                    if (bk[j] != bk[rcols[i]]) {
                        continue
                    }
                }
                if (abs(Jm[i, j]) > e1) {
                    e1     = abs(Jm[i, j])
                    rowsel = i
                    cc     = j
                }
            }
        }
        if (rowsel == 0) {
            printf("{txt}  %s: no row of class %g in this case, no negative control for it\n", tag, ccls[q])
            continue
        }
        Jn = Jm
        Jn[rowsel, cc] = 1.01 * Jm[rowsel, cc]
        e2 = max(abs(DR[., cc] - Jn[., cc]))
        tq_ok(tag + ": negative control, row class " + strofreal(ccls[q]) + " (" + rst[rowsel, 1] + ":" + rst[rowsel, 2] + " by " + stp[cc, 1] + ":" + stp[cc, 2] +
              ", entry " + strofreal(Jm[rowsel, cc], "%9.2e") + " x 1.01) exceeds the bound (" + strofreal(e2, "%9.2e") + " > " + strofreal(bound[cc], "%9.2e") +
              ") and 1% of the entry is above 10 bounds",
              e2 > bound[cc] & 0.01 * abs(Jm[rowsel, cc]) > 10 * bound[cc])
    }
}

// ---- check C: the one-block oracle -------------------------------------------------------------------------
// The oracle runs live: the frozen b8cc8077 one-block routines (tests/unit/esem_mb_oneblock_oracle.do, loaded
// above as ocz_rotate() and ocz_se()) on this same fit, at this run's processor count. Their results fill
// OCZ_R* in the reference file's layout; the comparisons below are unchanged and still EXACT.
void tq_checkC(string scalar c)
{
    external string colvector TQ_RC, TQ_RW, TQ_RY, OCZ_RC, OCZ_RW, OCZ_RY
    external real colvector TQ_RK, TQ_RV, OCZ_RK, OCZ_RV
    string scalar txt, blocks, epsl, tag, key, k1, k2, e1, n1, e2, n2
    string rowvector blkl, lab, items
    string matrix nst, rl
    real matrix L, Phi, V, TI
    real colvector ix
    real scalar k, r, ret, ok, cnt, i, j, q, nonzero, fh

    tag    = "C case " + c
    blocks = (c == "m1" ? "F1 | F3 F4" : "F1 F2 | F3 F4")
    epsl   = (c == "m1" ? "" : ".0001 .0001")
    txt    = tq_fit(c, 1, 4, "TQ_bn", "TQ_V")
    if (txt == "") {
        tq_ok(tag + ": the hand echelon fit converged", 0)
        return
    }
    tq_hooks(0)
    if (st_global("OCZ_loaded") != "1") {
        tq_ok(tag + ": the frozen one-block routines are loaded", 0)
        return
    }
    ret = ocz_case(c, "TQ_bn", "TQ_V", txt)
    tq_ok(tag + ": the frozen one-block routine returns 0 on every block (" + strofreal(ret) + ")", ret == 0)
    if (ret != 0) {
        return
    }
    TQ_RC = OCZ_RC
    TQ_RK = OCZ_RK
    TQ_RW = OCZ_RW
    TQ_RY = OCZ_RY
    TQ_RV = OCZ_RV
    dwlsmv_m11_efa_rotate_mb("TQ_bn", txt, blocks, epsl, "", "TQ_nb", "TQ_l", "TQ_p", "TQ_i")
    (void) _stata("capture matrix drop TQ_Vr", 1)
    ret = dwlsmv_m11_efa_se_mb("TQ_bn", "TQ_V", txt, "TQ_nb", "TQ_l", "TQ_p", "TQ_Vr", blocks, "TQ_i")
    tq_ok(tag + ": the multi-block routine returns 0 (status '" + st_local("rot_se_status") + "')", ret == 0)
    if (ret != 0) {
        return
    }
    blkl = tq_blocklist(blocks)
    TI   = st_matrix("TQ_i")
    V    = st_matrix("TQ_Vr")
    nst  = st_matrixcolstripe("TQ_Vr")
    for (k = 1; k <= cols(blkl); k++) {
        lab = tokens(blkl[k])
        L   = st_matrix("TQ_l" + strofreal(k))
        rl  = st_matrixrowstripe("TQ_l" + strofreal(k))
        items = rl[., 2]'
        Phi = st_matrix("TQ_p" + strofreal(k))
        // eps
        ix = selectindex((TQ_RC :== c) :& (TQ_RK :== k) :& (TQ_RW :== "eps"))
        tq_ok(tag + " block " + strofreal(k) + ": the eps the rotation used equals the capture's (" + strofreal(TI[k, 7], "%21.0g") + ")",
              rows(ix) == 1 & !missing(TQ_RV[ix]) & TI[k, 7] == TQ_RV[ix])
        // Lambda, exactly
        ix = selectindex((TQ_RC :== c) :& (TQ_RK :== k) :& (TQ_RW :== "Lambda"))
        ok = (rows(ix) == rows(L) * cols(L))
        for (r = 1; r <= rows(ix); r++) {
            key = TQ_RY[ix[r]]
            q   = strpos(key, "|")
            i   = tq_pos(items, substr(key, 1, q - 1))
            j   = tq_pos(lab, substr(key, q + 1, .))
            if (i == 0 | j == 0) {
                ok = 0
            }
            else {
                if (!(L[i, j] == TQ_RV[ix[r]])) {
                    ok = 0
                }
            }
        }
        tq_ok(tag + " block " + strofreal(k) + ": rotated Lambda (" + strofreal(rows(ix)) + " cells) equals the one-block routine's EXACTLY, by item and factor name", ok)
        // Phi, exactly
        ix = selectindex((TQ_RC :== c) :& (TQ_RK :== k) :& (TQ_RW :== "Phi"))
        ok = (rows(ix) == rows(Phi) * cols(Phi))
        for (r = 1; r <= rows(ix); r++) {
            key = TQ_RY[ix[r]]
            q   = strpos(key, "|")
            i   = tq_pos(lab, substr(key, 1, q - 1))
            j   = tq_pos(lab, substr(key, q + 1, .))
            if (i == 0 | j == 0) {
                ok = 0
            }
            else {
                if (!(Phi[i, j] == TQ_RV[ix[r]])) {
                    ok = 0
                }
            }
        }
        tq_ok(tag + " block " + strofreal(k) + ": rotated Phi (" + strofreal(rows(ix)) + " cells) equals the one-block routine's EXACTLY", ok)
        // V among the block's rotated loadings and correlations, exactly, by name
        ix = selectindex((TQ_RC :== c) :& (TQ_RK :== k) :& (TQ_RW :== "V"))
        ok = (rows(ix) > 0)
        cnt = 0
        nonzero = 0
        for (r = 1; r <= rows(ix); r++) {
            key = TQ_RY[ix[r]]
            q   = strpos(key, "|")
            k1  = substr(key, 1, q - 1)
            k2  = substr(key, q + 1, .)
            e1  = substr(k1, 1, strpos(k1, ":") - 1)
            n1  = substr(k1, strpos(k1, ":") + 1, .)
            e2  = substr(k2, 1, strpos(k2, ":") - 1)
            n2  = substr(k2, strpos(k2, ":") + 1, .)
            i   = tq_col(nst, e1, n1)
            j   = tq_col(nst, e2, n2)
            if (i == 0 | j == 0) {
                ok = 0
            }
            else {
                cnt++
                if (!(V[i, j] == TQ_RV[ix[r]])) {
                    ok = 0
                }
                if (V[i, j] != 0) {
                    nonzero++
                }
            }
        }
        tq_ok(tag + " block " + strofreal(k) + ": V among the block's rotated loadings and correlations (" + strofreal(cnt) + " of " + strofreal(rows(ix)) +
              " entries found by name, " + strofreal(nonzero) + " nonzero) equals the one-block routine's EXACTLY",
              ok & cnt == rows(ix) & nonzero > 0)
    }
}

// ---- check D: block order, factor order inside efa() -----------------------------------------------------------
// the new name of a column (eq, nm) after renaming the factors from -> to (a block's names), the factor
// covariance reordered by the factor line
string rowvector tq_ren(string scalar eq, string scalar nm, string rowvector fac, string rowvector ind,
                        string rowvector from, string rowvector to)
{
    string rowvector pe
    string scalar a, z
    real scalar k

    if (eq == "/") {
        pe = tq_ends(nm)
        if (anyof(ind, pe[1])) {
            return((eq, nm))
        }
        a = pe[1]
        z = pe[2]
        k = tq_pos(from, a)
        if (k > 0) {
            a = to[k]
        }
        k = tq_pos(from, z)
        if (k > 0) {
            z = to[k]
        }
        if (substr(nm, 1, 4) == "var(") {
            // a variance that is not renamed keeps its own name, "var(e.G)" included (tq_ends() drops the "e.")
            if (a == pe[1]) {
                return((eq, nm))
            }
            return((eq, "var(" + a + ")"))
        }
        return((eq, tq_covname(fac, a, z)))
    }
    if (substr(eq, 1, 1) == "/") {
        return((eq, nm))
    }
    if (anyof(ind, eq)) {
        k = tq_pos(from, nm)
        if (k > 0) {
            return((eq, to[k]))
        }
        return((eq, nm))
    }
    a = eq
    z = nm
    k = tq_pos(from, a)
    if (k > 0) {
        a = to[k]
    }
    k = tq_pos(from, z)
    if (k > 0) {
        z = to[k]
    }
    return((a, z))
}

// V2 (stripe n2) against V1 (stripe n1) with n2's names renamed from -> to; bnd the elementwise bound in n1's
// indexing. Returns (elements compared, failures, worst ratio, unmatched columns)
real rowvector tq_cmpmap(real matrix V1, string matrix n1, real matrix V2, string matrix n2, real matrix bnd,
                         string rowvector fac, string rowvector ind, string rowvector from, string rowvector to)
{
    real colvector mp
    string rowvector nm
    real scalar i, j, nun, nfail, cnt, worst, d, bb, r

    mp  = J(rows(n2), 1, 0)
    nun = 0
    for (i = 1; i <= rows(n2); i++) {
        nm    = tq_ren(n2[i, 1], n2[i, 2], fac, ind, from, to)
        mp[i] = tq_col(n1, nm[1], nm[2])
        if (mp[i] == 0) {
            nun++
        }
    }
    nfail = 0
    cnt   = 0
    worst = 0
    for (i = 1; i <= rows(n2); i++) {
        for (j = 1; j <= rows(n2); j++) {
            if (mp[i] == 0 | mp[j] == 0) {
                continue
            }
            cnt++
            d  = abs(V2[i, j] - V1[mp[i], mp[j]])
            bb = bnd[mp[i], mp[j]]
            if (missing(d) | missing(bb)) {
                nfail++
                continue
            }
            if (bb > 0) {
                r = d / bb
            }
            else {
                r = (d == 0 ? 0 : 2)
            }
            if (r > worst) {
                worst = r
            }
            if (r > 1) {
                nfail++
            }
        }
    }
    return((cnt, nfail, worst, nun))
}

void tq_checkD()
{
    string scalar txt, tag
    string rowvector lines, ind, fac, none
    string matrix nstA, nstB, nstC
    real matrix VA, VB, VC, JA, VuA, bnd, aJ
    real rowvector rv, bA, bB, bC
    string rowvector from, to, rn
    real scalar ret, tolD, ok, nb, cA, cB

    tag = "D"
    txt = tq_fit("mbf", 1, 4, "TQ_bn", "TQ_V")
    if (txt == "") {
        tq_ok(tag + ": the hand echelon fit converged", 0)
        return
    }
    lines = tq_split(txt)
    fac   = tokens(substr(lines[1], 8, .))
    ind   = tokens(substr(lines[2], 5, .))
    none  = J(1, 0, "")

    // run A: blocks F1 F2 | F3 F4, eps .0001 .002 (different per block); the hooks give J for the bound
    dwlsmv_m11_efa_rotate_mb("TQ_bn", txt, "F1 F2 | F3 F4", ".0001 .002", "", "TQ_aN", "TQ_aL", "TQ_aP", "TQ_aI")
    tq_hooks(1)
    ret = dwlsmv_m11_efa_se_mb("TQ_bn", "TQ_V", txt, "TQ_aN", "TQ_aL", "TQ_aP", "TQ_aV", "F1 F2 | F3 F4", "TQ_aI")
    tq_ok(tag + " run A (F1 F2 | F3 F4): status 0 (" + st_local("rot_se_status") + ")", ret == 0)
    cA = strtoreal(st_local("rot_cond"))
    JA = *findexternal("dwlsmv_m11_efa_J")
    tq_hooks(0)
    // run B: the blocks declared in the other order, each with ITS eps
    dwlsmv_m11_efa_rotate_mb("TQ_bn", txt, "F3 F4 | F1 F2", ".002 .0001", "", "TQ_bN", "TQ_bL", "TQ_bP", "TQ_bI")
    ret = dwlsmv_m11_efa_se_mb("TQ_bn", "TQ_V", txt, "TQ_bN", "TQ_bL", "TQ_bP", "TQ_bV", "F3 F4 | F1 F2", "TQ_bI")
    tq_ok(tag + " run B (F3 F4 | F1 F2): status 0 (" + st_local("rot_se_status") + ")", ret == 0)
    cB = strtoreal(st_local("rot_cond"))
    // D15a review, 2026-12-20: the bordered matrices of the two orders are permutations of one another, so cond is
    // equal. A singular value carries an absolute error of order n u sigma_max, so cond a relative one of order
    // n u cond; the factor 100 is headroom, chosen before the run
    tq_ok(tag + "(1): the joint condition number does not depend on the block order (" + strofreal(cA, "%12.0g") + ", " +
          strofreal(cB, "%12.0g") + "; relative bound " + strofreal(100 * rows(st_matrix("TQ_V")) * epsilon(1) * cA, "%9.2e") + ")",
          cA < . & cB < . & abs(cA - cB) <= 100 * rows(st_matrix("TQ_V")) * epsilon(1) * cA * cA)
    // run C: factor order inside the first block's efa(): F2 F1 | F3 F4
    dwlsmv_m11_efa_rotate_mb("TQ_bn", txt, "F2 F1 | F3 F4", ".0001 .002", "", "TQ_cN", "TQ_cL", "TQ_cP", "TQ_cI")
    ret = dwlsmv_m11_efa_se_mb("TQ_bn", "TQ_V", txt, "TQ_cN", "TQ_cL", "TQ_cP", "TQ_cV", "F2 F1 | F3 F4", "TQ_cI")
    tq_ok(tag + " run C (F2 F1 | F3 F4): status 0 (" + st_local("rot_se_status") + ")", ret == 0)

    nstA = st_matrixcolstripe("TQ_aN")
    nstB = st_matrixcolstripe("TQ_bN")
    nstC = st_matrixcolstripe("TQ_cN")
    VA   = st_matrix("TQ_aV")
    VB   = st_matrix("TQ_bV")
    VC   = st_matrix("TQ_cV")
    bA   = st_matrix("TQ_aN")
    bB   = st_matrix("TQ_bN")
    bC   = st_matrix("TQ_cN")
    VuA  = st_matrix("TQ_V")
    nb   = rows(VuA)
    aJ   = abs(JA)
    tolD = 100 * (nb + 8) * epsilon(1)
    bnd  = tolD * (aJ * abs(VuA) * aJ')

    // (1) block order: the rotation of each block is the same bit for bit; the estimates and V by name
    tq_ok(tag + "(1): block 1 of run A and block 2 of run B (F1 F2) have the same Lambda and Phi EXACTLY; so do the other pair",
          tq_same(st_matrix("TQ_aL1"), st_matrix("TQ_bL2")) & tq_same(st_matrix("TQ_aP1"), st_matrix("TQ_bP2")) &
          tq_same(st_matrix("TQ_aL2"), st_matrix("TQ_bL1")) & tq_same(st_matrix("TQ_aP2"), st_matrix("TQ_bP1")))
    tq_ok(tag + "(1): the rotated e(b)'s stripes are the same set (block order does not move a column)", tq_samestr(nstA, nstB))
    ok = 1
    for (nb = 1; nb <= rows(nstB); nb++) {
        if (tq_col(nstA, nstB[nb, 1], nstB[nb, 2]) == 0) {
            ok = 0
        }
        else {
            if (abs(bB[nb] - bA[tq_col(nstA, nstB[nb, 1], nstB[nb, 2])]) > 100 * epsilon(1) * max((1, abs(bA[tq_col(nstA, nstB[nb, 1], nstB[nb, 2])])))) {
                ok = 0
            }
        }
    }
    tq_ok(tag + "(1): the rotated estimates agree by name within 100 u max(1, |b|)", ok)
    rv = tq_cmpmap(VA, nstA, VB, nstB, bnd, fac, ind, none, none)
    tq_ok(tag + "(1): V equal by name within " + strofreal(tolD, "%9.2e") + " (|J||Vu||J|') (" + strofreal(rv[1]) + " elements, " + strofreal(rv[2]) +
          " failures, worst ratio " + strofreal(rv[3], "%9.2e") + ", " + strofreal(rv[4]) + " unmatched)", rv[2] == 0 & rv[4] == 0 & rv[1] == rows(nstB)^2)
    tq_ok(tag + "(1): non-vacuity, the two orders were run with different eps per block, and V differs from a one-eps run: eps " +
          strofreal(st_matrix("TQ_aI")[1, 7], "%9.2e") + ", " + strofreal(st_matrix("TQ_aI")[2, 7], "%9.2e"),
          st_matrix("TQ_aI")[1, 7] != st_matrix("TQ_aI")[2, 7])

    // (2) factor order inside efa(): the rotated column j is named by the j-th name: run C's column named F2 is
    // run A's column named F1
    from = ("F1", "F2")
    to   = ("F2", "F1")
    tq_ok(tag + "(2): the rotated Lambda and Phi of run C's block 1 are run A's EXACTLY (the same T; the names swap)",
          tq_same(st_matrix("TQ_cL1"), st_matrix("TQ_aL1")) & tq_same(st_matrix("TQ_cP1"), st_matrix("TQ_aP1")) &
          tq_same(st_matrix("TQ_cL2"), st_matrix("TQ_aL2")))
    tq_ok(tag + "(2): non-vacuity, the swap moves a column of e(b): run C's y1:F1 is run A's y1:F2 and differs from run A's y1:F1",
          bC[tq_col(nstC, "y1", "F1")] == bA[tq_col(nstA, "y1", "F2")] & bC[tq_col(nstC, "y1", "F1")] != bA[tq_col(nstA, "y1", "F1")])
    ok = 1
    for (nb = 1; nb <= rows(nstC); nb++) {
        rn = tq_ren(nstC[nb, 1], nstC[nb, 2], fac, ind, from, to)
        if (tq_col(nstA, rn[1], rn[2]) == 0) {
            ok = 0
        }
        else {
            if (abs(bC[nb] - bA[tq_col(nstA, rn[1], rn[2])]) > 100 * epsilon(1) * max((1, abs(bA[tq_col(nstA, rn[1], rn[2])])))) {
                ok = 0
            }
        }
    }
    tq_ok(tag + "(2): the rotated estimates agree under the renaming F1 <-> F2 within 100 u max(1, |b|)", ok)
    rv = tq_cmpmap(VA, nstA, VC, nstC, bnd, fac, ind, from, to)
    tq_ok(tag + "(2): V equal under the renaming within " + strofreal(tolD, "%9.2e") + " (|J||Vu||J|') (" + strofreal(rv[1]) + " elements, " + strofreal(rv[2]) +
          " failures, worst ratio " + strofreal(rv[3], "%9.2e") + ", " + strofreal(rv[4]) + " unmatched)", rv[2] == 0 & rv[4] == 0 & rv[1] == rows(nstC)^2)
    tq_ok(tag + "(2): non-vacuity, V is not equal to run A's WITHOUT the renaming (some element differs by more than its bound)",
          tq_cmpmap(VA, nstA, VC, nstC, bnd, fac, ind, none, none)[2] > 0)
}

// D(3), D15a review, 2026-12-20: factor order inside efa() with an outside factor. mbg (G predicted by every block
// factor: the paths G:F) and mbo (G exogenous: the covariances cov(F,G)): under efa(F2 F1) the k-th rotated column
// still carries the k-th name, in the outside rows as in the loadings, estimates and V
void tq_checkD3(string scalar c)
{
    string scalar txt, tag, u1, u2
    string rowvector lines, fac, ind, none, from, to, rn
    string matrix nstA, nstC
    real matrix VA, VC, VuA, JA, bnd
    real rowvector bA, bC, rv
    real scalar ret, i, j, ok, nb

    tag = "D(3) " + c
    txt = tq_fit(c, 1, 4, "TQ_bn", "TQ_V")
    if (txt == "") {
        tq_ok(tag + ": the hand echelon fit converged", 0)
        return
    }
    lines = tq_split(txt)
    fac   = tokens(substr(lines[1], 8, .))
    ind   = tokens(substr(lines[2], 5, .))
    none  = J(1, 0, "")
    from  = ("F1", "F2")
    to    = ("F2", "F1")
    dwlsmv_m11_efa_rotate_mb("TQ_bn", txt, "F1 F2 | F3 F4", "", "", "TQ_aN", "TQ_aL", "TQ_aP", "TQ_aI")
    tq_hooks(1)
    ret = dwlsmv_m11_efa_se_mb("TQ_bn", "TQ_V", txt, "TQ_aN", "TQ_aL", "TQ_aP", "TQ_aV", "F1 F2 | F3 F4", "TQ_aI")
    tq_ok(tag + " efa(F1 F2): status 0 (" + st_local("rot_se_status") + ")", ret == 0)
    JA = *findexternal("dwlsmv_m11_efa_J")
    tq_hooks(0)
    dwlsmv_m11_efa_rotate_mb("TQ_bn", txt, "F2 F1 | F3 F4", "", "", "TQ_cN", "TQ_cL", "TQ_cP", "TQ_cI")
    ret = dwlsmv_m11_efa_se_mb("TQ_bn", "TQ_V", txt, "TQ_cN", "TQ_cL", "TQ_cP", "TQ_cV", "F2 F1 | F3 F4", "TQ_cI")
    tq_ok(tag + " efa(F2 F1): status 0 (" + st_local("rot_se_status") + ")", ret == 0)
    nstA = st_matrixcolstripe("TQ_aN")
    nstC = st_matrixcolstripe("TQ_cN")
    VA   = st_matrix("TQ_aV")
    VC   = st_matrix("TQ_cV")
    bA   = st_matrix("TQ_aN")
    bC   = st_matrix("TQ_cN")
    VuA  = st_matrix("TQ_V")
    nb   = rows(VuA)
    u1   = (c == "mbg" ? "G" : "/")
    i    = tq_col(nstA, u1, (c == "mbg" ? "F1" : "cov(F1,G)"))
    j    = tq_col(nstA, u1, (c == "mbg" ? "F2" : "cov(F2,G)"))
    u2   = (c == "mbg" ? "the paths G:F1, G:F2" : "cov(F1,G), cov(F2,G)")
    if (i == 0 | j == 0) {
        tq_ok(tag + ": " + u2 + " are in the rotated e(b)", 0)
        return
    }
    tq_ok(tag + ": non-vacuity, " + u2 + " differ by more than .01 (" + strofreal(bA[i], "%6.3f") + ", " +
          strofreal(bA[j], "%6.3f") + ")", abs(bA[i] - bA[j]) > .01)
    ok = (rows(nstC) == rows(nstA))
    for (i = 1; i <= rows(nstC); i++) {
        rn = tq_ren(nstC[i, 1], nstC[i, 2], fac, ind, from, to)
        j  = tq_col(nstA, rn[1], rn[2])
        if (j == 0) {
            ok = 0
        }
        else {
            if (abs(bC[i] - bA[j]) > 100 * epsilon(1) * max((1, abs(bA[j])))) {
                ok = 0
            }
        }
    }
    tq_ok(tag + ": every rotated estimate agrees under the renaming F1 <-> F2 within 100 u max(1, |b|)", ok)
    bnd = 100 * (nb + 8) * epsilon(1) * (abs(JA) * abs(VuA) * abs(JA)')
    rv  = tq_cmpmap(VA, nstA, VC, nstC, bnd, fac, ind, from, to)
    tq_ok(tag + ": V equal under the renaming within check D's bound (" + strofreal(rv[1]) + " elements, " + strofreal(rv[2]) +
          " failures, " + strofreal(rv[4]) + " unmatched)", rv[2] == 0 & rv[4] == 0 & rv[1] == rows(nstC)^2)
}

// ---- check F: failure codes ------------------------------------------------------------------------------
// a copy of the matrix src as dst with the named columns set (the stripe kept)
void tq_dbn(string scalar src, string scalar dst, string rowvector eqs, string rowvector nms, real rowvector vals)
{
    real rowvector b
    string matrix stp
    real scalar i, c

    b   = st_matrix(src)
    stp = st_matrixcolstripe(src)
    for (i = 1; i <= cols(eqs); i++) {
        c = tq_col(stp, eqs[i], nms[i])
        if (c == 0) {
            errprintf("tq_dbn: no column %s:%s\n", eqs[i], nms[i])
            _error(3498, "tq_dbn: a column is not in the table")
        }
        b[c] = vals[i]
    }
    st_matrix(dst, b)
    st_matrixcolstripe(dst, stp)
}

// one call of the multi-block routine and the assertions of its outcome: status string, anchors, rot_cond
// ("." = not reached; "num" = finite and positive), e(V) written iff every block is 0 (dropped first)
void tq_runse(string scalar tag, string scalar bn, string scalar vn, string scalar rb, string scalar lam,
              string scalar phi, string scalar inf, string scalar wantst, string scalar wa1, string scalar wa2,
              string scalar wcond)
{
    external string scalar TQ_canon
    real scalar ret, present
    string scalar stt

    (void) _stata("capture matrix drop TQ_Vf", 1)
    ret     = dwlsmv_m11_efa_se_mb(bn, vn, TQ_canon, rb, lam, phi, "TQ_Vf", "F1 F2 | F3 F4", inf)
    stt     = st_local("rot_se_status")
    present = (_stata("confirm matrix TQ_Vf", 1) == 0)
    tq_ok(tag + ": rot_se_status is '" + wantst + "' (got '" + stt + "')", stt == wantst)
    tq_ok(tag + ": the return value is " + (wantst == "0 0" ? "0" : "1"), ret == (wantst == "0 0" ? 0 : 1))
    tq_ok(tag + ": rot_anchors_b1 is '" + wa1 + "' and rot_anchors_b2 is '" + wa2 + "' (got '" + st_local("rot_anchors_b1") + "', '" + st_local("rot_anchors_b2") + "')",
          st_local("rot_anchors_b1") == wa1 & st_local("rot_anchors_b2") == wa2)
    if (wcond == "num") {
        tq_ok(tag + ": rot_cond is finite and positive", strtoreal(st_local("rot_cond")) < . & strtoreal(st_local("rot_cond")) > 0)
    }
    else {
        tq_ok(tag + ": rot_cond is '.' (the bordered matrix was not reached; got '" + st_local("rot_cond") + "')", st_local("rot_cond") == ".")
    }
    tq_ok(tag + ": the covariance matrix is " + (wantst == "0 0" ? "written" : "NOT written (any nonzero block withholds the whole e(V))"),
          present == (wantst == "0 0"))
}

// the base fit of check F: mbf, rotated
void tq_fbase()
{
    external string scalar TQ_canon

    TQ_canon = tq_fit("mbf", 1, 4, "TQ_bn", "TQ_V")
    if (TQ_canon == "") {
        tq_ok("F base: the hand echelon fit converged", 0)
        return
    }
    tq_ok("F base: the hand echelon fit converged", 1)
    tq_hooks(0)
    dwlsmv_m11_efa_rotate_mb("TQ_bn", TQ_canon, "F1 F2 | F3 F4", ".0001 .0001", "", "TQ_nb", "TQ_l", "TQ_p", "TQ_i")
}

void tq_f(real scalar which)
{
    external string scalar TQ_canon
    real matrix Vb, Lm
    string matrix stp
    real scalar c

    if (TQ_canon == "") {
        tq_ok("F " + strofreal(which) + ": the base fit exists", 0)
        return
    }
    if (which == 1) {
        tq_runse("F1 healthy", "TQ_bn", "TQ_V", "TQ_nb", "TQ_l", "TQ_p", "TQ_i", "0 0", "", "", "num")
    }
    else if (which == 2) {
        // code 6 in block 1 only: y1 loads 0 on F1 (A_1 of block 1 singular) and the chart's (i) holds
        tq_dbn("TQ_bn", "TQ_d2", ("y1"), ("F1"), (0))
        dwlsmv_m11_efa_rotate_mb("TQ_d2", TQ_canon, "F1 F2 | F3 F4", ".0001 .0001", "", "TQ_n2", "TQ_l2x", "TQ_p2x", "TQ_i2")
        tq_runse("F2 code 6 in block 1 (y1:F1 = 0)", "TQ_d2", "TQ_V", "TQ_n2", "TQ_l2x", "TQ_p2x", "TQ_i2", "6 0", "y1 y2", "", ".")
    }
    else if (which == 3) {
        tq_dbn("TQ_bn", "TQ_d3", ("y7"), ("F3"), (0))
        dwlsmv_m11_efa_rotate_mb("TQ_d3", TQ_canon, "F1 F2 | F3 F4", ".0001 .0001", "", "TQ_n3", "TQ_l3x", "TQ_p3x", "TQ_i3")
        tq_runse("F3 code 6 in block 2 (y7:F3 = 0)", "TQ_d3", "TQ_V", "TQ_n3", "TQ_l3x", "TQ_p3x", "TQ_i3", "0 6", "", "y7 y8", ".")
    }
    else if (which == 4) {
        // code 1: (i) without (ii): only the anchor y2 loads on F2 (F2 then has the free scale of a_22 against psi_23, psi_24)
        // Main session, 2026-12-19: geomin does not converge on the doctored block 1 (one loading on F2; 30 and
        // 100 starts tried), so the ROTATION is the healthy fit's and only the echelon passed to the SE routine is
        // doctored. Valid for this check because the chart is decided at the echelon point, before any rotated
        // quantity is read (dwlsmv_m11_efa_se_core()); F5 is the same construction in block 2 with its own rotation
        tq_dbn("TQ_bn", "TQ_d4", ("y3", "y4", "y5", "y6"), ("F2", "F2", "F2", "F2"), (0, 0, 0, 0))
        dwlsmv_m11_efa_rotate_mb("TQ_bn", TQ_canon, "F1 F2 | F3 F4", ".0001 .0001", "", "TQ_n4", "TQ_l4x", "TQ_p4x", "TQ_i4")
        tq_runse("F4 code 1 from block 1 (y3-y6:F2 = 0)", "TQ_d4", "TQ_V", "TQ_n4", "TQ_l4x", "TQ_p4x", "TQ_i4", "1 1", "", "", ".")
    }
    else if (which == 5) {
        tq_dbn("TQ_bn", "TQ_d5", ("y9", "y10", "y11", "y12"), ("F4", "F4", "F4", "F4"), (0, 0, 0, 0))
        dwlsmv_m11_efa_rotate_mb("TQ_d5", TQ_canon, "F1 F2 | F3 F4", ".0001 .0001", "", "TQ_n5", "TQ_l5x", "TQ_p5x", "TQ_i5")
        tq_runse("F5 code 1 from block 2 (y9-y12:F4 = 0)", "TQ_d5", "TQ_V", "TQ_n5", "TQ_l5x", "TQ_p5x", "TQ_i5", "1 1", "", "", ".")
    }
    else if (which == 6 | which == 7) {
        // code 2: a missing value in block k's own rotated Lambda (its R_k is missing): block k only
        Lm = st_matrix("TQ_l" + strofreal(which - 5))
        Lm[1, 1] = .
        st_matrix("TQ_x" + strofreal(which - 5), Lm)
        st_matrix("TQ_x" + strofreal(8 - which), st_matrix("TQ_l" + strofreal(8 - which)))
        st_matrix("TQ_y1", st_matrix("TQ_p1"))
        st_matrix("TQ_y2", st_matrix("TQ_p2"))
        tq_runse("F" + strofreal(which) + " code 2 in block " + strofreal(which - 5) + " only (a missing value in its Lambda)", "TQ_bn", "TQ_V", "TQ_nb", "TQ_x", "TQ_y", "TQ_i",
                 (which == 6 ? "2 0" : "0 2"), "", "", ".")
    }
    else if (which == 8 | which == 9) {
        // code 2 through a missing value in block k's Phi
        Lm = st_matrix("TQ_p" + strofreal(which - 7))
        Lm[1, 2] = .
        Lm[2, 1] = .
        st_matrix("TQ_y" + strofreal(which - 7), Lm)
        st_matrix("TQ_y" + strofreal(10 - which), st_matrix("TQ_p" + strofreal(10 - which)))
        st_matrix("TQ_x1", st_matrix("TQ_l1"))
        st_matrix("TQ_x2", st_matrix("TQ_l2"))
        tq_runse("F" + strofreal(which) + " code 2 in block " + strofreal(which - 7) + " only (a missing value in its Phi)", "TQ_bn", "TQ_V", "TQ_nb", "TQ_x", "TQ_y", "TQ_i",
                 (which == 8 ? "2 0" : "0 2"), "", "", ".")
    }
    else if (which >= 10 & which <= 13) {
        // code 3: a missing value anywhere in the unrotated e(V): every block
        stp = st_matrixcolstripe("TQ_V")
        Vb  = st_matrix("TQ_V")
        if (which == 10) {
            c = tq_col(stp, "y2", "F1")
        }
        else if (which == 11) {
            c = tq_col(stp, "y8", "F3")
        }
        else if (which == 12) {
            c = tq_col(stp, "/", "cov(F1,F3)")
        }
        else {
            c = tq_col(stp, "/y1", "cut1")
        }
        if (c == 0) {
            tq_ok("F" + strofreal(which) + ": the column to blank is in the table", 0)
            return
        }
        Vb[c, c] = .
        st_matrix("TQ_Vbad", Vb)
        st_matrixcolstripe("TQ_Vbad", stp)
        st_matrixrowstripe("TQ_Vbad", stp)
        tq_runse("F" + strofreal(which) + " code 3, missing in e(V) at " + stp[c, 1] + ":" + stp[c, 2], "TQ_bn", "TQ_Vbad", "TQ_nb", "TQ_l", "TQ_p", "TQ_i", "3 3", "", "", ".")
    }
    else if (which >= 14 & which <= 16) {
        // inadmissibility: a doctored unrotated row with a sum of squares above 1; rot_inadm is a LIST, one 0/1 per block
        if (which == 14) {
            tq_dbn("TQ_bn", "TQ_dd", ("y1"), ("F1"), (1.2))
        }
        else if (which == 15) {
            tq_dbn("TQ_bn", "TQ_dd", ("y7"), ("F3"), (1.2))
        }
        else {
            tq_dbn("TQ_bn", "TQ_dd", ("y1", "y7"), ("F1", "F3"), (1.2, 1.2))
        }
        dwlsmv_m11_efa_rotate_mb("TQ_dd", TQ_canon, "F1 F2 | F3 F4", ".0001 .0001", "", "TQ_nd", "TQ_ld", "TQ_pd", "TQ_id")
        tq_ok("F" + strofreal(which) + " rot_inadm is '" + (which == 14 ? "1 0" : (which == 15 ? "0 1" : "1 1")) + "' (got '" + st_local("rot_inadm") + "')",
              st_local("rot_inadm") == (which == 14 ? "1 0" : (which == 15 ? "0 1" : "1 1")))
    }
    else if (which == 17) {
        // D15a review: code 3 from an OFF-DIAGONAL missing value, every variance present
        stp = st_matrixcolstripe("TQ_V")
        Vb  = st_matrix("TQ_V")
        c   = tq_col(stp, "y2", "F1")
        Vb[c, tq_col(stp, "y8", "F3")] = .
        Vb[tq_col(stp, "y8", "F3"), c] = .
        st_matrix("TQ_Vbad", Vb)
        st_matrixcolstripe("TQ_Vbad", stp)
        st_matrixrowstripe("TQ_Vbad", stp)
        tq_ok("F17: non-vacuity, the diagonal of the blanked e(V) has no missing value", missing(diagonal(Vb)) == 0 & missing(Vb) == 2)
        tq_runse("F17 code 3, missing covariance of y2:F1 and y8:F3", "TQ_bn", "TQ_Vbad", "TQ_nb", "TQ_l", "TQ_p", "TQ_i", "3 3", "", "", ".")
    }
    else if (which == 18) {
        // D15a review: a missing value in Delta*, which no block owns: cov(F1,F3) of the rotated e(b) missing, every
        // block's own Lambda and Phi present, so no R_k is missing. Status 2 in every row (spec Inference, D12a)
        tq_dbn("TQ_nb", "TQ_nx", ("/"), ("cov(F1,F3)"), (.))
        tq_runse("F18 code 2 from a missing cross covariance (Delta*)", "TQ_bn", "TQ_V", "TQ_nx", "TQ_l", "TQ_p", "TQ_i", "2 2", "", "", ".")
    }
}

// F19 (D15a review): code 6 where the blocks have different sizes, F1 | F3 F4: the note names block 2's own m = 2
// anchors, not as many as block 1 has factors
void tq_f19()
{
    string scalar txt, st
    real scalar ret

    txt = tq_fit("m1", 1, 4, "TQ_bm", "TQ_Vm")
    if (txt == "") {
        tq_ok("F19: the m1 echelon fit converged", 0)
        return
    }
    tq_hooks(0)
    tq_dbn("TQ_bm", "TQ_dm", ("y7"), ("F3"), (0))
    dwlsmv_m11_efa_rotate_mb("TQ_dm", txt, "F1 | F3 F4", ".0001 .0001", "", "TQ_nm", "TQ_lm", "TQ_pm", "TQ_im")
    ret = dwlsmv_m11_efa_se_mb("TQ_dm", "TQ_Vm", txt, "TQ_nm", "TQ_lm", "TQ_pm", "TQ_Vmr", "F1 | F3 F4", "TQ_im")
    st  = st_local("rot_se_status")
    tq_ok("F19 F1 | F3 F4, y7:F3 = 0: the status is '0 6' (got '" + st + "')", ret == 1 & st == "0 6")
    tq_ok("F19: the anchors are '' and 'y7 y8' (got '" + st_local("rot_anchors_b1") + "', '" + st_local("rot_anchors_b2") + "')",
          st_local("rot_anchors_b1") == "" & st_local("rot_anchors_b2") == "y7 y8")
}

// F20 (D15b, settles D15a's F1): a degenerate rotation is the code of the block that has it, not of the model. The
// loadings L and correlation f were solved for in R (E-127): geomin (eps 1e-4) is
// stationary there and R_k G_T,k is singular. They replace a block of the healthy mbf solution, in e(b) and in the
// rotated matrices; du moves one loading off the point. At du = 1e-9 the joint cut still fails although the block's
// own ratio is above 1e-8 (measured before this check was written: 2.8e-8); at du = 1e-7 it passes.
real scalar tq_degblock(string scalar bsrc, string scalar rsrc, string scalar bdst, string scalar rdst, string scalar lam,
                        string scalar phi, real scalar first, string rowvector fn, real scalar du)
{
    real matrix L, P, A, t, GT, R, V
    real colvector sv
    real scalar u, f, n, i, j
    string rowvector eq, nm
    real rowvector va, vl

    u = -0.033123603758784606 + du
    f = -0.024963293912130403
    L = (.7, u \ u, .7 \ .6, .3 \ .3, .6 \ .1, .1 \ 0, 0)
    P = (1, f \ f, 1)
    A = L * cholesky(P)
    t = A[1, .]
    n = sqrt(t * t')
    A = A * ((t[1], -t[2]) \ (t[2], t[1])) / n
    A[1, 2] = 0
    eq = nm = J(1, 0, "")
    va = vl = J(1, 0, .)
    for (i = 1; i <= 6; i++) {
        for (j = 1; j <= 2; j++) {
            eq = eq, ("y" + strofreal(first + i - 1))
            nm = nm, fn[j]
            va = va, A[i, j]
            vl = vl, L[i, j]
        }
    }
    tq_dbn(bsrc, bdst, eq, nm, va)
    tq_dbn(rsrc, rdst, (eq, "/"), (nm, "cov(" + fn[1] + "," + fn[2] + ")"), (vl, f))
    st_matrix(lam, L)
    st_matrix(phi, P)
    GT = dwlsmv_rotse_GT(L, P)
    R  = dwlsmv_rotse_R(L, P, 1e-4)
    (void) dwlsmv_numrank(R * GT, sv, V)
    return(sv[length(sv)] / sv[1])
}

void tq_f20()
{
    external string scalar TQ_canon
    real scalar q, q1, k, ret
    real matrix L, P1
    pointer(real matrix) rowvector pL, pP

    st_matrix("TQ_g1", st_matrix("TQ_l1"))
    st_matrix("TQ_h1", st_matrix("TQ_p1"))
    q = tq_degblock("TQ_bn", "TQ_nb", "TQ_bg", "TQ_rg", "TQ_g2", "TQ_h2", 7, ("F3", "F4"), 0)
    tq_ok("F20: block 2's own ratio is below 1e-8 at the point (" + strofreal(q, "%9.2e") + ")", q < 1e-8)
    tq_runse("F20 block 2 degenerate", "TQ_bg", "TQ_V", "TQ_rg", "TQ_g", "TQ_h", "TQ_i", "0 2", "", "", "num")

    q = tq_degblock("TQ_bn", "TQ_nb", "TQ_bg", "TQ_rg", "TQ_g2", "TQ_h2", 7, ("F3", "F4"), 1e-9)
    tq_ok("F20: near the point block 2's own ratio is above 1e-8 (" + strofreal(q, "%9.2e") + ")", q > 1e-8)
    tq_runse("F20 block 2 nearly degenerate, joint cut only", "TQ_bg", "TQ_V", "TQ_rg", "TQ_g", "TQ_h", "TQ_i", "0 2", "", "", "num")

    (void) tq_degblock("TQ_bn", "TQ_nb", "TQ_bg", "TQ_rg", "TQ_g2", "TQ_h2", 7, ("F3", "F4"), 1e-7)
    tq_runse("F20 control, off the point", "TQ_bg", "TQ_V", "TQ_rg", "TQ_g", "TQ_h", "TQ_i", "0 0", "", "", "num")

    // both blocks, then block 1 alone (block 2 healthy again)
    (void) tq_degblock("TQ_bn", "TQ_nb", "TQ_bg", "TQ_rg", "TQ_g2", "TQ_h2", 7, ("F3", "F4"), 0)
    (void) tq_degblock("TQ_bg", "TQ_rg", "TQ_bh", "TQ_rh", "TQ_g1", "TQ_h1", 1, ("F1", "F2"), 0)
    tq_runse("F20 both blocks degenerate", "TQ_bh", "TQ_V", "TQ_rh", "TQ_g", "TQ_h", "TQ_i", "2 2", "", "", "num")
    // both below 1e-8 with unequal ratios, so that the row of the block that is not the worst rests on its own cut
    for (k = 1; k <= 2; k++) {
        q  = tq_degblock("TQ_bn", "TQ_nb", "TQ_bg", "TQ_rg", "TQ_g2", "TQ_h2", 7, ("F3", "F4"), (k == 1 ? 1e-10 : 0))
        q1 = tq_degblock("TQ_bg", "TQ_rg", "TQ_bh", "TQ_rh", "TQ_g1", "TQ_h1", 1, ("F1", "F2"), (k == 1 ? 0 : 1e-10))
        tq_ok("F20: both ratios below 1e-8, block " + strofreal(k) + "'s the smaller (" + strofreal(q1, "%9.2e") + ", " + strofreal(q, "%9.2e") + ")",
              max((q, q1)) < 1e-8 & (k == 1 ? q1 < q : q < q1))
        tq_runse("F20 both degenerate, block " + strofreal(k) + " the worse", "TQ_bh", "TQ_V", "TQ_rh", "TQ_g", "TQ_h", "TQ_i", "2 2", "", "", "num")
    }
    (void) tq_degblock("TQ_bn", "TQ_nb", "TQ_bg", "TQ_rg", "TQ_g1", "TQ_h1", 1, ("F1", "F2"), 0)
    st_matrix("TQ_g2", st_matrix("TQ_l2"))
    st_matrix("TQ_h2", st_matrix("TQ_p2"))
    tq_runse("F20 block 1 degenerate", "TQ_bg", "TQ_V", "TQ_rg", "TQ_g", "TQ_h", "TQ_i", "2 0", "", "", "num")
    (void) tq_degblock("TQ_bn", "TQ_nb", "TQ_bg", "TQ_rg", "TQ_g1", "TQ_h1", 1, ("F1", "F2"), 1e-9)
    tq_runse("F20 block 1 nearly degenerate, joint cut only", "TQ_bg", "TQ_V", "TQ_rg", "TQ_g", "TQ_h", "TQ_i", "2 0", "", "", "num")

    // K = 1: the block F3 F4, with F1 and F2 outside
    dwlsmv_m11_efa_rotate_mb("TQ_bn", TQ_canon, "F3 F4", ".0001", "", "TQ_n1", "TQ_k", "TQ_q", "TQ_i1")
    (void) tq_degblock("TQ_bn", "TQ_n1", "TQ_bg", "TQ_rg", "TQ_k1", "TQ_q1", 7, ("F3", "F4"), 0)
    ret = dwlsmv_m11_efa_se_mb("TQ_bg", "TQ_V", TQ_canon, "TQ_rg", "TQ_k", "TQ_q", "TQ_V1", "F3 F4", "TQ_i1")
    tq_ok("F20 K = 1: the status is '2' (got '" + st_local("rot_se_status") + "')", ret == 1 & st_local("rot_se_status") == "2")

    // no block of two or more factors: no rotation to blame, the model's code in every row
    L  = (.7 \ .6 \ .5)
    P1 = J(1, 1, 1)
    pL = (&L, &L)
    pP = (&P1, &P1)
    tq_ok("F20: with one-factor blocks only, a failed joint cut is code 1 in every row",
          dwlsmv_m11_efa_se_degen(pL, pP, (1e-4, 1e-4)) == (1, 1))
}

// G5 (D15a review): the full communality with PATHS, by hand. y1 loads .5 on F1 and .5 on G, y2 .6 on F2, y3 .7 on G;
// G <- .4 F1 + .3 F2, Psi: var(F1) = var(F2) = 1, cov(F1,F2) = .2, var(e.G) = .5. Phi_GG = .16 + .09 + 2(.4)(.3)(.2) +
// .5 = .798, Phi_F1G = .4 + .3(.2) = .46: y1 .25 + .25(.798) + 2(.25)(.46) = .6795, y2 .36, y3 .49(.798) = .39102
void tq_g5()
{
    real colvector h
    string matrix stp
    real scalar worst

    stp = ("y1", "F1" \ "y1", "G" \ "y2", "F2" \ "y3", "G" \ "G", "F1" \ "G", "F2" \ "/", "var(F1)" \ "/", "var(F2)" \
           "/", "cov(F1,F2)" \ "/", "var(e.G)")
    h     = dwlsmv_m11_efa_comm((.5, .5, .6, .7, .4, .3, 1, 1, .2, .5), stp, ("F1", "F2", "G"), ("y1", "y2", "y3"))
    worst = max(abs(h - (.6795 \ .36 \ .39102)))
    tq_ok("G5 dwlsmv_m11_efa_comm() with an endogenous outside factor equals the hand values (worst " + strofreal(worst, "%9.2e") +
          ", bound 1e-14)", missing(h) == 0 & worst <= 1e-14)
}

// check G (owner, 2026-12-19, decision 6(d)): code 2 reads each item's FULL communality
// (Lambda Phi Lambda')_jj over the whole model (dwlsmv_admissible()'s row 1), not one block's sum of
// squares. Base: the mbi echelon fit, whose y4 loads on both blocks. Each case doctors y4's four
// loadings and the four cross-block covariances, then (non-vacuity, test side, tq_sol) asserts that
// the old rule and the new one disagree on the case, and that y4 decides it (every other block
// item's full communality <= 1). The expected rot_inadm is both hard-coded and recomputed here.
//   G1 (a): y4 = .6 on F1 and F3, cov(F1,F3) = .5: block sums .36, .36; full 1.08     -> "1 1"
//   G2 (b): y4 = 1.05 on F1, .5 on F3, cov(F1,F3) = -.5: block 1 sum 1.1025; full .8275 -> "0 0"
//   G3 (c): K = 1, block F1 F2, F3 F4 outside; y4 as in G1: block sum .36, full 1.08  -> "1"
//   G4: dwlsmv_m11_efa_comm() against tq_sol's Lambda Psi Lambda' on the UNdoctored mbi table, every
//       item, at 1e-12 (the two build Phi from the same e(b) entries independently)
void tq_adm(real scalar which)
{
    external string scalar TQ_canon
    string rowvector lines, fac, ind, eqs, nms
    real rowvector b, vals
    string matrix stp
    real matrix Lb, Pb, Rb, mLb, mCb, mRb
    real colvector hfull, hp
    real scalar j, s1, s2, oth, a1, a2, worst
    string scalar want, tag

    lines = tq_split(TQ_canon)
    fac   = tokens(substr(lines[1], 8, .))
    ind   = tokens(substr(lines[2], 5, .))
    if (which == 4) {
        b   = st_matrix("TQ_bn")
        stp = st_matrixcolstripe("TQ_bn")
        tq_sol(b, stp, ind, fac, Lb, Pb, Rb, mLb, mCb, mRb)
        hp    = rowsum((Lb * Pb) :* Lb)
        hfull = dwlsmv_m11_efa_comm(b, stp, fac, ind)
        worst = max(abs(hfull - hp))
        tq_ok("G4 dwlsmv_m11_efa_comm() equals Lambda Psi Lambda' of the test's own reading, every item (worst " +
              strofreal(worst, "%9.2e") + ", bound 1e-12)", rows(hfull) == cols(ind) & !missing(hfull) & worst <= 1e-12)
        return
    }
    eqs = ("y4", "y4", "y4", "y4", "/", "/", "/", "/")
    nms = ("F1", "F2", "F3", "F4", "cov(F1,F3)", "cov(F1,F4)", "cov(F2,F3)", "cov(F2,F4)")
    if (which == 2) {
        vals = (1.05, 0, .5, 0, -.5, 0, 0, 0)
        want = "0 0"
        tag  = "G2 (b) negative cross-block covariance, block 1 sum > 1, full < 1"
    }
    else {
        vals = (.6, 0, .6, 0, .5, 0, 0, 0)
        want = (which == 1 ? "1 1" : "1")
        tag  = (which == 1 ? "G1 (a) shared item, each block sum < 1, full > 1" :
                             "G3 (c) K = 1, item shared with an outside factor, block sum < 1, full > 1")
    }
    tq_dbn("TQ_bn", "TQ_dg", eqs, nms, vals)
    b   = st_matrix("TQ_dg")
    stp = st_matrixcolstripe("TQ_dg")
    tq_sol(b, stp, ind, fac, Lb, Pb, Rb, mLb, mCb, mRb)
    j  = tq_pos(ind, "y4")
    s1 = sum(Lb[j, 1..2] :^ 2)
    s2 = sum(Lb[j, 3..4] :^ 2)
    hp = rowsum((Lb * Pb) :* Lb)
    // every other item of either block at or below 1, so y4 alone decides each entry
    oth = 0
    for (a1 = 1; a1 <= rows(hp); a1++) {
        if (a1 != j & hp[a1] > 1) {
            oth = 1
        }
    }
    if (which == 2) {
        tq_ok(tag + ": non-vacuous (block 1 sum " + strofreal(s1, "%6.4f") + " > 1, full " + strofreal(hp[j], "%6.4f") + " < 1)",
              s1 > 1 & hp[j] < 1 & !oth)
    }
    else {
        tq_ok(tag + ": non-vacuous (block sums " + strofreal(s1, "%6.4f") + ", " + strofreal(s2, "%6.4f") + ", their total " +
              strofreal(s1 + s2, "%6.4f") + " <= 1, full " + strofreal(hp[j], "%6.4f") + " > 1)",
              s1 < 1 & s2 < 1 & s1 + s2 <= 1 & hp[j] > 1 & !oth)
    }
    // the expected list recomputed from the test's own Lambda Psi Lambda' (y4 is in both blocks)
    a1 = (hp[j] > 1)
    a2 = (hp[j] > 1)
    tq_ok(tag + ": the hard-coded '" + want + "' agrees with the test's own reading",
          want == (which == 3 ? strofreal(a1) : strofreal(a1) + " " + strofreal(a2)))
    tq_hooks(0)
    if (which == 3) {
        dwlsmv_m11_efa_rotate("TQ_dg", TQ_canon, ".0001", "", "TQ_ng", "TQ_lg", "TQ_pg", "F1 F2")
    }
    else {
        dwlsmv_m11_efa_rotate_mb("TQ_dg", TQ_canon, "F1 F2 | F3 F4", ".0001 .0001", "", "TQ_ng", "TQ_lg", "TQ_pg", "TQ_ig")
    }
    tq_ok(tag + ": rot_inadm is '" + want + "' (got '" + st_local("rot_inadm") + "')", st_local("rot_inadm") == want)
}

// the base fit of check G: mbi
void tq_gbase()
{
    external string scalar TQ_canon

    TQ_canon = tq_fit("mbi", 1, 4, "TQ_bn", "TQ_V")
    tq_ok("G base: the mbi hand echelon fit converged", TQ_canon != "")
}

void tq_dispatch(string scalar what, string scalar a1, string scalar a2, string scalar a3)
{
    if (what == "G0") {
        tq_gbase()
        return
    }
    if (what == "G") {
        tq_adm(strtoreal(a1))
        return
    }
    if (what == "A") {
        tq_checkA(a1)
    }
    else if (what == "B") {
        tq_fdcase("B " + a1 + " [" + a2 + "; eps " + (a3 == "" ? "Mplus rule" : a3) + "]", a1, a2, a3)
    }
    else if (what == "C") {
        tq_checkC(a1)
    }
    else if (what == "D") {
        tq_checkD()
    }
    else if (what == "D3") {
        tq_checkD3(a1)
    }
    else if (what == "F19") {
        tq_f19()
    }
    else if (what == "F20") {
        tq_f20()
    }
    else if (what == "G5") {
        tq_g5()
    }
    else if (what == "F0") {
        tq_fbase()
    }
    else if (what == "F") {
        tq_f(strtoreal(a1))
    }
    else {
        _error(3498, "tq_dispatch: unknown check")
    }
}

end

* ---- the driver: one data set, one Mata call, a failure counted if it aborts ---------------------------------
capture program drop tq_do
program tq_do
    args file what a1 a2 a3
    if "`file'" != "-" {
        import delimited using "fixtures/data/esem_mb_`file'.csv", clear varnames(1) delimiters(",")
    }
    capture noisily mata: tq_dispatch("`what'", "`a1'", "`a2'", "`a3'")
    if _rc {
        display as error "  `what' `a1': the Mata call aborted, rc " _rc "; the check FAILS"
        mata: TQ_N = TQ_N + 1
        mata: TQ_NF = TQ_NF + 1
    }
end

timer clear
timer on 1
display as text "A. the four exogenous D8 cases: the whole V against lavaan (element form; SE row) and Mplus, by name, cross-block elements included"
tq_do mbf A mbf
tq_do mbz A mbz
tq_do mbi A mbi
tq_do mbr A mbr
timer off 1
timer on 2
display as text "C. the one-block oracle, run live (the frozen b8cc8077 routines): Lambda, Phi, V of each block exactly"
mata: tq_ok("C: the four frozen b8cc8077 copies match their recorded checksums and were loaded", st_global("OCZ_frozen_ok") == "1" & st_global("OCZ_loaded") == "1")
mata: tq_ok("C: the 58 other files they reach (types included) are unchanged since b8cc8077 (moved: '" + st_global("OCZ_unchanged_bad") + "')", st_global("OCZ_unchanged_bad") == "")
mata: tq_ok("C: each of the 27 renames applied (" + st_global("OCZ_hits") + ")", cols(tokens(st_global("OCZ_hits"))) == 27 & all(strtoreal(tokens(st_global("OCZ_hits"))) :> 0))
tq_do mbf C mbf
tq_do mbz C mbz
tq_do mbi C mbi
tq_do mbr C mbr
tq_do mbf C m1
timer off 2
timer on 3
display as text "D. block order, factor order inside efa()"
tq_do mbf D
tq_do mbg D3 mbg
tq_do mbo D3 mbo
timer off 3
timer on 4
display as text "F. failure codes, each in block 1 only, then in block 2 only; e(V) withheld; rot_inadm as a list"
tq_do mbf F0
forvalues w = 1/18 {
    tq_do - F `w'
}
tq_do - F20
tq_do mbf F19
display as text "G. code 2 reads the full communality (owner, 2026-12-19): shared item, negative cross covariance, K = 1 outside factor"
tq_do mbi G0
forvalues w = 1/4 {
    tq_do - G `w'
}
tq_do - G5
timer off 4
timer on 5
display as text "B. J against finite differences of the polished re-rotation; structure of J; negative controls"
tq_do mbf B mbf "F1 F2 | F3 F4" ".0001 .0001"
tq_do mbz B mbz "F1 F2 | F3 F4" ".0001 .0001"
tq_do mbi B mbi "F1 F2 | F3 F4" ".0003 .003"
tq_do mbc B mbc3 "F1 F2 | F3 F4 | F5 F6 F7" ""
tq_do mbc B mbc3 "F1 F2 | F3 F4 | F5 F6 F7" ".0005 .002 .01"
tq_do mbg B mbg "F1 F2 | F3 F4" ""
tq_do mbo B mbo "F1 F2 | F3 F4" ""
tq_do mbf B m1 "F1 | F3 F4" ""
timer off 5

timer list
mata: rmexternal("dwlsmv_m11_st")
mata: rmexternal("dwlsmv_m11_efa_J")
mata: rmexternal("dwlsmv_m11_efa_H")
adopath - "`here'/src/ado"
adopath - "`here'/build"

mata: st_local("nchk", strofreal(TQ_N))
mata: st_local("nfail", strofreal(TQ_NF))
local npass = `nchk' - `nfail'
display as text _n "test_esem_mb_se: `nchk' checks, `npass' passed, `nfail' failed"
if `nfail' {
    display as error "test_esem_mb_se: `nfail' failure(s)"
    exit 9
}
display as result "test_esem_mb_se: the covariance of the rotated solution with several exogenous blocks passes"
exit 0
