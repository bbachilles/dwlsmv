*! Changed 2026-12-21 (D13c): the refusal of predicted blocks is lifted, so its checks are removed. 1474 checks, 0 failures.
*! Changed 2026-12-21 (D12c): the lavaan fixtures come from lavaan's Gauss-Newton optimizer, so check A asserts the tier-2
*! SE row and the exemption of D12a's four recorded misses (E-127) is removed. 1479 checks, 0 failures.
*! Extended 2026-12-20 (D15a, coverage of surviving mutants): printed tables of each block against e() and e(V),
*! unequal converged starts, e(Cns) at K = 2, section order, two messages. 1479 checks, 0 failures on StataMP 18.
*! Executed under StataMP 18 on 2026-12-19 and it passes (release D, session D12b; drafted by a read-only agent,
*! revised for the display review, installed and run by the main session).
*!
*! Release D, D12b: posting, display, replay and standardization of a fit with SEVERAL exogenous efa() blocks, through
*! the command itself (src/ado/dwlsmv.ado). Predicted blocks: test_esem_mb_pred_post.do (D13c; until then check F asserted their refusal).
*!
*! Checks (each section runs the command; a fit that does not run counts ONE failure and its dependent checks are skipped):
*!   A  mbf mbz mbi mbr (blocks efa(F1 F2) efa(F3 F4)): posted e(b) by NAME against lavaan_esem_mb.csv and mplus_esem_mb.csv
*!      quantity est (per element |a - b| <= tabs + trel |b|, tier 2 1e-5 + 1e-4, tier 3 1e-4 + 1e-3), posted e(V) by NAME,
*!      every lower-triangle element, against lavaan_esem_mb_vcov.csv (|a - b| <= 1e-8 + 1e-5 sqrt(V_ii V_jj)) and against
*!      mplus_esem_mb_vcov.csv (the tier-3 element form AND the tier-3 SE row 1e-4 + 1e-3 SE, asserted, as
*!      test_esem_mb_se.do check A); the lavaan SE row 1e-8 + 1e-5 SE is asserted too (since D12c). Counts of compared
*!      elements are asserted. Names: e(n_efa), e(efa_bk), e(efa_items_bk), e(efa_role_bk), e(criterion_bk), e(rotation_bk),
*!      e(crit_input_bk), e(rot_common_bk); e(rot) 2 x 9 with exact row and column names and a blank row equation;
*!      e(crit) 2 x 1; e(Lambda_bk) equals e(b)'s loadings by name EXACTLY; e(Phi_bk)'s off-diagonal equals /cov(,) EXACTLY;
*!      cond identical in every row of e(rot); e(metric) is unitvariance.
*!   B  K = 3 on esem_mb_mbc.csv, blocks of m = 2, 1, 3 with epsilon .0005, (rule: .01), .002, and a second fit with a
*!      top-level epsilon(.003) and one block override. e(crit) per block; each block's Q and stationarity RECOMPUTED from
*!      e(Lambda_bk), e(Phi_bk) with the test's own geomin formulas, at the epsilon the block must have used, with a
*!      negative control at block 1's epsilon; the one-factor heading; each block's rotation line, with its own epsilon,
*!      under its own heading; the joint-cond line.
*!   D  replay: for the mbf fit and the K = 3 fit, options "", "se ci", "thresholds", "standardized", "standardized
*!      level(90)": the display at estimation CONTAINS the replay's lines in order from the header on (estimation adds the
*!      legend before the header and the category notes after the table), and the replay after estimates save, ereturn
*!      clear, estimates use is line for line the replay before.
*!   E  standardized: dwlsmv_m11_std's matrices against the test's OWN map written from the spec (not the routine's code),
*!      1e-12 (1 + |g|), by name; block loadings and block-block covariances EXACTLY equal to e(b) for every block;
*!      J V J' against central differences of the test's own map with Richardson extrapolation (bound derived below);
*!      the displayed table has the section "Loadings on F" for every block factor. Models mbf, mbi, mbr and mbg (an
*!      outside factor G predicted by BOTH blocks, so some J_g rows are not unit rows).
*!   F  difftest on a stored two-block fit (rc 3498, names efa(F1 F2) efa(F3 F4)).
*!   C  failure statuses through stubs (run LAST: the stubs shadow library functions): every pair of block codes, the fit's
*!      codes, K = 1 and a one-factor block; inadmissibility through a stub of dwlsmv_m11_efa_comm (1 0, 0 1, 1 1, K = 1). At
*!      estimation, replay and replay with standardized: e(rot)'s codes, no e(V), and the display rules of spec Module 12,
*!      Release D, Display: the top line, the heading flags, the exact reason per block in block order and last, and the
*!      colour of each (from a smcl log). The undefined status 4; rotation failure in block 1 only and in block 2 only.
*!   H  the shared rotation line; the minima note of each affected block, standardized included; the tie note of block 2.
*!   G  "Parameters outside the blocks" lists each between-block covariance exactly once and no within-block one, with and
*!      without e(V).
*!
*! MUTANTS (the main session runs them; each must be killed by an ASSERTION, not by an error stop):
*!   M1 a reader left on block 1:
*!        dwlsmv_m11_std       E: the call is made under capture and its rc 0 is a counted check; the std stripe, the
*!                             values against the test's map, and the exact block rows are counted checks
*!        dwlsmv_ct_plan       E: the replayed standardized table must hold "Loadings on F3" and "Loadings on F4" (a block-1
*!                             reader prints them under "Covariates"), and no "Covariates" section
*!        _dwlsmv_efaout       G: cov(F3,F4) must not be listed, each between-block covariance exactly once
*!        _dwlsmv_noseword     C: s02, s06, i01: the top line, the reason and the rc 198 of standardized
*!        _dwlsmv_rotline      B: the line under block b3's heading has block b3's epsilon
*!   M2 block 1's nose used for the whole fit: C "0 2", "0 4"-type statuses and "0 6": e(V) must be absent (confirm rc 111),
*!      e(properties) "b eigen", e(rot) nose by row name
*!   M3 block 1's epsilon posted for every block in e(crit): B, B2 (e(crit) per block against the typed or inherited value)
*!   M4 block 1's epsilon used for every block's rotation: B, B2 (Q and stationarity recomputed at the block's own epsilon;
*!      the negative controls show those checks are not blind to a wrong epsilon)
*!
*! TOLERANCES, stated before any run (2026-12-19):
*!   A   as in the list above; est rows per element (spec 7.2's theta-hat tier); vcov as test_esem_mb_se.do; counts exact.
*!       Thresholds are compared with the sign the fixture gives (sign 1): a fixture whose threshold sign differed from
*!       dwlsmv's would fail here, loudly.
*!   B   e(crit) vs the typed epsilon: 1e-14 relative (the value is written to %21.0g text and read back: exact).
*!       Q recomputed: |Q_test - Q_e(rot)| <= tolQ Q_e(rot), tolQ = 100 u (m + 2 + max|ln(l^2 + eps)|) max(1, cond Phi),
*!       u = epsilon(1). Reason: both sides are sums of p positive terms, each term a product of m factors raised to 1/m
*!       (production forms it as exp(rowsum ln)/m, the test as prod^(1/m)); each operation carries a relative error <= u,
*!       the log and exp carry u max|ln|, and the loadings enter through A (T')^-1 recomputed after the sign and order step
*!       (cond(T)^2 = cond(Phi) times u). The factor 100 is HEADROOM, a chosen number.
*!       Negative control on Q: for a block whose epsilon e_k differs from block 1's e_1, d g_j / d e = g_j (1/m) sum_k
*!       1/(l_jk^2 + e) >= g_j / (max l^2 + e) and g_j increases in e, so Q(e_hi) / Q(e_lo) - 1 >= (e_hi - e_lo) /
*!       (max l^2 + e_hi) =: flo. Asserted: the relative difference >= 0.99 flo and 0.99 flo > 100 tolQ.
*!       Stationarity: with M = Lambda' G_Q, Lambda = A T'^-1, G_T = -T'^-1 M' the gradient in T, Gp = G_T - T diag(T' G_T),
*!       M - diag(M) Phi = -Gp' T (verified numerically in R, 7e-15; derived: T' G_T = -M', so Gp = -T'^-1 (M - diag(M) Phi)',
*!       Phi = T'T). So the Frobenius norm of offdiag(M - diag(M) Phi) <= ||Gp||_F ||T||_2 <= sqrt(m) 1e-5 (GPA stops at
*!       ||Gp||_F < 1e-5, dwlsmv_geomin.mata gtol; ||T||_2 <= ||T||_F = sqrt(m) for unit columns) <= 1.8e-5 for m <= 3.
*!       Asserted below 1e-4 (the brief's number, 5 times the derived 1.8e-5). Control at block 1's epsilon: asserted above
*!       max(10 x the own residual, 1e-4), so a wrong epsilon would fail the same assertion. For m = 1 there is no
*!       off-diagonal: no stationarity check is made (both sides are identically zero); the row is asserted as the code
*!       builds it (starts, converged, minima, atbest 1, gpnorm 0, gap missing).
*!   D   exact string equality of lines.
*!   E   estimates: |g_test - g_dwlsmv| <= 1e-12 (1 + |g|): both maps are ~20-flop chains with cond(I - B) <= a few, so
*!       the difference is of order 1e-15; 1e-12 leaves 1e3 of headroom and a wrong formula moves entries by >= 1e-3.
*!       Block rows: exact (==), ESS3(c).
*!       J V J': the central difference D(h) = (g(b + h e_c) - g(b - h e_c)) / 2h, Richardson D_R = (4 D(h) - D(2h)) / 3,
*!       h = 1e-3. Error terms: truncation - h^4 g^(5) / 30; rounding at most 1.5 dg / h, dg = 100 u max(1, max|g|)
*!       max(1, cond(I - B)) the bound on one evaluation of the test's map. The fifth derivative is not bounded by hand:
*!       its size is ESTIMATED per column from the difference of two Richardson levels, T_c = (16/15) max_i |D_R(h) -
*!       D_R(h/2)| (it contains the noise of D_R(h/2), so it errs high). Bound per column B_c = 10 (1.5 dg / h + T_c)
*!       (the factor 10 is headroom, chosen). The covariance bound per element is
*!       tol = Ba |V| (|J| + Ba)' + |J| |V| Ba' + 1000 u |J| |V| |J|' (Ba: B_c in every row; the last term is the rounding
*!       of the product and of production's analytic J, chosen), symmetrized as production's Vs is. Columns whose row and
*!       column of e(V) are zero (fixed parameters) have no FD column: they multiply zeros in J V J'.
*!       Non-vacuity floors CHOSEN BEFORE MEASURING (not derived): max B_c <= 1e-6; tol_ii <= 1e-6 V*_ii for every
*!       non-constant diagonal; a negative control (one column of J scaled by 1.01) must exceed 10 x tol somewhere.
*!   C, F, G   exact strings, exact return codes (198, 3498), exact presence counts.
*!
*! The command is distributed, so this builds build/ldwlsmv.mlib from src/mata first and runs against the library and
*! src/ado. Both adopath entries are removed at the end. Exit 8 only if dwlsmv_m11_efa_se_mb() is absent from the
*! library; exit 9 on any failure; exit 0 on a pass. The stubs of check C shadow library functions and are dropped at the
*! end (mata drop, then mata mlib index).
*!
*! Helper code copied with attribution from tests/unit/test_esem_mb_se.do (D12a), renamed tp_*: tq_ok, tq_same,
*! tq_samestr, tq_pos, tq_idx, tq_col, tq_covname, tq_ends, tq_sol, tq_ref, tq_align, tq_alignall, tq_lab, tq_vcmp (changed:
*! an SE-row miss is printed as an error); the
*! log capture follows test_esem_mb_surface.do's tm_run and tm_has; the stub installation follows test_esem_post.do
*! section 1.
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
    display as text "test_esem_mb_post: dwlsmv_m11_efa_se_mb() is not in the library; skipped"
    adopath - "`here'/src/ado"
    adopath - "`here'/build"
    exit 8
}

* ---- every expected message text, copied exactly from src/ado/dwlsmv.ado and src/mata/dwlsmv_m11_efa_canon.mata ----
* (a wording change is one edit here). Lines are matched whole after trimming unless the phrase says "phrase".
global TPM_ROTFAIL_A "The geomin rotation of block b"
global TPM_ROTFAIL_B "did not converge"
global TPM_ROTFAIL_C "from any of its 30 starts."
global TPM_UNROT_OK  "The unrotated fit converged."
global TPM_UNROT_BAD "The unrotated fit converged and is inadmissible (an indicator's communality exceeds 1)."
global TPM_NORES     "or more starts with rstarts(). No results were posted."
global TPM_OUT_TTL   "Parameters outside the blocks"
global TPM_JOINT     "Condition number of the bordered matrix, joint for all blocks:"
global TPM_STDHDR    "Standardized (std.all)"
global TPM_INTERNAL  "returned status 4 for block b2."

* the models, as typed (the efa() options follow)
global TP_MBF  "(F1 F2 -> y1-y6) (F3 F4 -> y7-y12), efa(F1 F2) efa(F3 F4)"
global TP_FIT1 "dwlsmv (F1 F2 -> y1-y6) (F3 F4 -> y7-y12), efa(F1 F2) efa(F3 F4)"
global TP_M3   "(F1 F2 -> y1-y6) (F3 -> y7-y12) (F5 F6 F7 -> y13-y21)"
global TP_FIT3 "dwlsmv (F1 F2 -> y1-y6) (F3 -> y7-y12) (F5 F6 F7 -> y13-y21), efa(F1 F2, epsilon(.0005)) efa(F3) efa(F5 F6 F7, epsilon(.002))"

* ---- the Mata externals (one counter of checks and failures; globals the stubs read) -------------------------------
mata: TP_N = 0
mata: TP_NF = 0
mata: TP_ST = ""
mata: TP_MODE = 0
mata: TP_H1 = 0
mata: TP_H12 = 0
mata: TP_CONDIB = 1

* ---- reference fixtures, read before any data replace them (stringcols, comma, strtoreal) -------------------------------
import delimited using "fixtures/expected/lavaan_esem_mb.csv", ///
    clear varnames(1) delimiters(",") stringcols(_all)
mata: TP_LC = st_sdata(., "case")
mata: TP_LQ = st_sdata(., "quantity")
mata: TP_LL = st_sdata(., "label")
mata: TP_LV = strtoreal(st_sdata(., "value"))
import delimited using "fixtures/expected/mplus_esem_mb.csv", ///
    clear varnames(1) delimiters(",") stringcols(_all)
mata: TP_XC = st_sdata(., "case")
mata: TP_XQ = st_sdata(., "quantity")
mata: TP_XL = st_sdata(., "label")
mata: TP_XV = strtoreal(st_sdata(., "value"))
import delimited using "fixtures/expected/lavaan_esem_mb_vcov.csv", ///
    clear varnames(1) delimiters(",") stringcols(_all)
mata: TP_ZC = st_sdata(., "case")
mata: TP_ZR = st_sdata(., "row")
mata: TP_ZK = st_sdata(., "col")
mata: TP_ZV = strtoreal(st_sdata(., "value"))
import delimited using "fixtures/expected/mplus_esem_mb_vcov.csv", ///
    clear varnames(1) delimiters(",") stringcols(_all)
mata: TP_MC = st_sdata(., "case")
mata: TP_MR = st_sdata(., "row")
mata: TP_MK = st_sdata(., "col")
mata: TP_MV = strtoreal(st_sdata(., "value"))

mata:

// ---- the assertion counter (tq_ok of test_esem_mb_se.do): a missing cond is a failure ------------------------------
void tp_ok(string scalar lbl, real scalar cond)
{
    external real scalar TP_N, TP_NF

    TP_N = TP_N + 1
    if (!missing(cond) & cond != 0) {
        printf("{txt}  %s: ok\n", lbl)
    }
    else {
        printf("{err}  %s: FAILED\n", lbl)
        TP_NF = TP_NF + 1
    }
}
// ---- small helpers (tm_same, tm_samestr, tm_pos, tm_col) -------------------------------------------------
real scalar tp_same(real matrix x, real matrix y)
{
    if (rows(x) != rows(y) | cols(x) != cols(y)) {
        return(0)
    }
    if (rows(x) == 0 | cols(x) == 0) {
        return(1)
    }
    return(all((x :== y) :| ((x :>= .) :& (y :>= .))))
}

real scalar tp_samestr(string matrix x, string matrix y)
{
    if (rows(x) != rows(y) | cols(x) != cols(y)) {
        return(0)
    }
    return(all(x :== y))
}

real scalar tp_pos(string rowvector v, string scalar x)
{
    real rowvector k

    k = selectindex(v :== x)
    if (length(k) == 0) {
        return(0)
    }
    return(k[1])
}

// the first index of x in a string column, 0 if none
real scalar tp_idx(string colvector v, string scalar x)
{
    real colvector k

    k = selectindex(v :== x)
    if (rows(k) == 0) {
        return(0)
    }
    return(k[1])
}

real scalar tp_col(string matrix stp, string scalar eq, string scalar nm)
{
    real colvector k

    k = selectindex((stp[., 1] :== eq) :& (stp[., 2] :== nm))
    if (rows(k) != 1) {
        return(0)
    }
    return(k)
}

// "cov(u,v)" with the two factors in the factor line's order
string scalar tp_covname(string rowvector fac, string scalar a, string scalar z)
{
    if (tp_pos(fac, a) < tp_pos(fac, z)) {
        return("cov(" + a + "," + z + ")")
    }
    return("cov(" + z + "," + a + ")")
}

// the two ends of a psi name, "var(a)" or "cov(a,z)", any "e." prefix removed
string rowvector tp_ends(string scalar nm)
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

// ---- reading an e(b)-like vector (exogenous factors, no paths): loadings, Psi, rescov (tm_sol) -----------
void tp_sol(real rowvector b, string matrix stp, string rowvector ind, string rowvector fac,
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
            pe = tp_ends(e2)
            if (anyof(ind, pe[1])) {
                ia = tp_pos(ind, pe[1])
                iz = tp_pos(ind, pe[2])
                if (iz == 0) {
                    errprintf("tp_sol: %s:%s is not a covariance of two indicators\n", e1, e2)
                    _error(3498, "tp_sol: unexpected e(b) column")
                }
                R[ia, iz]  = b[i]
                R[iz, ia]  = b[i]
                mR[ia, iz] = 1
                mR[iz, ia] = 1
            }
            else {
                ia = tp_pos(fac, pe[1])
                iz = tp_pos(fac, pe[2])
                if (ia == 0 | iz == 0) {
                    errprintf("tp_sol: %s:%s names an unknown factor\n", e1, e2)
                    _error(3498, "tp_sol: unexpected e(b) column")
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
            ia = tp_pos(ind, e1)
            iz = tp_pos(fac, e2)
            if (iz == 0) {
                errprintf("tp_sol: %s:%s names an unknown factor\n", e1, e2)
                _error(3498, "tp_sol: unexpected e(b) column")
            }
            Lam[ia, iz] = b[i]
            mL[ia, iz]  = 1
        }
        else {
            errprintf("tp_sol: %s:%s is a path or an unknown column\n", e1, e2)
            _error(3498, "tp_sol: unexpected e(b) column")
        }
    }
    for (k = 1; k <= n; k++) {
        if (!hasv[k]) {
            Psi[k, k] = 1
        }
    }
}

// ---- the fixture est rows of one case: loadings, factor covariances, rescov (tm_ref) ----------------------
real rowvector tp_ref(real scalar src, string scalar c, string rowvector ind, string rowvector fn,
                      real matrix Lref, real matrix mL, real matrix Cref, real matrix mC,
                      real matrix Rref, real matrix mR)
{
    external string colvector TP_LC, TP_LQ, TP_LL, TP_XC, TP_XQ, TP_XL
    external real colvector TP_LV, TP_XV
    string colvector C0, Q0, L0
    real colvector V0
    string scalar lab, a, z
    real scalar k, q, ia, iz, nl, nc, nr

    if (src == 1) {
        C0 = TP_LC
        Q0 = TP_LQ
        L0 = TP_LL
        V0 = TP_LV
    }
    else {
        C0 = TP_XC
        Q0 = TP_XQ
        L0 = TP_XL
        V0 = TP_XV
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
            ia = tp_pos(ind, substr(lab, q + 2, .))
            iz = tp_pos(fn, substr(lab, 1, q - 1))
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
            if (tp_pos(fn, a) > 0 & tp_pos(fn, z) > 0) {
                ia = tp_pos(fn, a)
                iz = tp_pos(fn, z)
                Cref[ia, iz] = V0[k]
                Cref[iz, ia] = V0[k]
                mC[ia, iz]   = 1
                mC[iz, ia]   = 1
                nc++
            }
            else if (tp_pos(ind, a) > 0 & tp_pos(ind, z) > 0) {
                ia = tp_pos(ind, a)
                iz = tp_pos(ind, z)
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
void tp_align(real matrix Lam, real matrix Lref, real matrix mL, real rowvector bc,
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
void tp_alignall(string scalar tag, real matrix Lam, real matrix Lref, real matrix mL, real matrix BC,
                 real rowvector pf, real rowvector sg, real rowvector dbv, real rowvector dsv)
{
    real rowvector bp, bs
    real scalar k, j, db, ds

    pf  = 1..cols(Lam)
    sg  = J(1, cols(Lam), 1)
    dbv = J(1, rows(BC), .)
    dsv = J(1, rows(BC), .)
    for (k = 1; k <= rows(BC); k++) {
        tp_align(Lam, Lref, mL, BC[k, .], bp, bs, db, ds)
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
void tp_lab(string scalar lab, string rowvector ind, string rowvector fn, real rowvector pf, real rowvector sg,
            real rowvector rbk, string matrix nst, real scalar col, real scalar sgn, real scalar typ)
{
    string scalar a, z, u, v
    real scalar c, ra, rz, da, dz

    col = 0
    sgn = 1
    typ = 0
    c   = strpos(lab, "=~")
    if (c > 0) {
        ra = tp_pos(fn, substr(lab, 1, c - 1))
        if (ra > 0) {
            col = tp_col(nst, substr(lab, c + 2, .), fn[pf[ra]])
            sgn = sg[ra]
            typ = rbk[ra]
        }
        return
    }
    c = strpos(lab, "~~")
    if (c > 0) {
        a  = substr(lab, 1, c - 1)
        z  = substr(lab, c + 2, .)
        ra = tp_pos(fn, a)
        rz = tp_pos(fn, z)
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
            col = tp_col(nst, "/", "cov(" + u + "," + v + ")")
            sgn = sg[ra] * sg[rz]
            typ = (rbk[ra] == rbk[rz] ? rbk[ra] : 3)
            return
        }
        if (tp_pos(ind, a) > 0 & tp_pos(ind, z) > 0) {
            if (tp_pos(ind, a) < tp_pos(ind, z)) {
                u = a
                v = z
            }
            else {
                u = z
                v = a
            }
            col = tp_col(nst, "/", "cov(e." + u + ",e." + v + ")")
        }
        return
    }
    c = strpos(lab, "|t")
    if (c > 0) {
        col = tp_col(nst, "/" + substr(lab, 1, c - 1), "cut" + substr(lab, c + 2, .))
    }
}


// ---- every element of the reference covariance fixture (src 1 lavaan, 2 Mplus) against V (stripe nst), by name,
// V_ij sg_i sg_j (tq_vcmp; an SE-row miss is printed as an error). Returns (n elements, n failures, worst
// ratio to the tolerance, n unmatched, n block1 x block2 elements with |b| > 100 tol, n Psi_kl x block elements
// likewise, n Psi_kl x Psi_kl likewise, worst |dV| / sqrt(V_ii V_jj), n elements compared, n SEs compared at the SE row,
// n SE-row misses)
real rowvector tp_vcmp(string scalar c, real scalar src, real matrix V, string matrix nst, string rowvector ind,
                       string rowvector fn, real rowvector pf, real rowvector sg, real rowvector rbk)
{
    external string colvector TP_ZC, TP_ZR, TP_ZK, TP_MC, TP_MR, TP_MK
    external real colvector TP_ZV, TP_MV
    string colvector ZC, ZR, ZK, labs
    real colvector ZV, ix, lc, ls, lt, dv
    real scalar e, i, j, n, nfail, nun, tol, r, worst, cw, a, bb, nb12, nbX, nbXX, lo, hi, ncmp, cc, sgn, typ
    real scalar nse, nsef, wse
    string scalar wl

    if (src == 1) {
        ZC = TP_ZC
        ZR = TP_ZR
        ZK = TP_ZK
        ZV = TP_ZV
    }
    else {
        ZC = TP_MC
        ZR = TP_MR
        ZK = TP_MK
        ZV = TP_MV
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
        tp_lab(labs[i], ind, fn, pf, sg, rbk, nst, cc, sgn, typ)
        lc[i] = cc
        ls[i] = sgn
        lt[i] = typ
    }
    dv = J(rows(labs), 1, .)
    for (e = 1; e <= n; e++) {
        if (ZR[e] == ZK[e]) {
            dv[tp_idx(labs, ZR[e])] = ZV[e]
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
        i = tp_idx(labs, ZR[e])
        j = tp_idx(labs, ZK[e])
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
    // the SEs at spec 7.2's own row for the source: lavaan 1e-8 + 1e-5 SE, Mplus 1e-4 + 1e-3 SE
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
            printf("{err}    SE-row miss: %s ours %18.12f ref %18.12f rel %9.2e\n",
                   labs[i], a, bb, abs(a - bb) / bb)
        }
        if (abs(a - bb) / tol > wse) {
            wse = abs(a - bb) / tol
        }
    }
    printf("{txt}  case %s, %s: %g SEs compared at the SE row, %g misses, worst ratio %9.2e\n",
           c, (src == 1 ? "lavaan" : "Mplus"), nse, nsef, wse)
    return((n, nfail, worst, nun, nb12, nbX, nbXX, cw, ncmp, nse, nsef))
}

// ---- the posted e(b)'s estimates against the fixture's est rows, by NAME, per element (spec 7.2's theta-hat tier) ---
// Returns (n est rows, n matched to an e(b) column, n failures, worst ratio to the tolerance)
real rowvector tp_bcmp(string scalar c, real scalar src, real rowvector b, string matrix nst,
                       string rowvector ind, string rowvector fn, real rowvector pf, real rowvector sg,
                       real rowvector rbk)
{
    external string colvector TP_LC, TP_LQ, TP_LL, TP_XC, TP_XQ, TP_XL
    external real colvector TP_LV, TP_XV
    string colvector C0, Q0, L0
    real colvector V0
    string scalar wl
    real scalar k, nest, nmat, nfail, tabs, trel, col, sgn, typ, a, r, worst

    if (src == 1) {
        C0   = TP_LC
        Q0   = TP_LQ
        L0   = TP_LL
        V0   = TP_LV
        tabs = 1e-5
        trel = 1e-4
    }
    else {
        C0   = TP_XC
        Q0   = TP_XQ
        L0   = TP_XL
        V0   = TP_XV
        tabs = 1e-4
        trel = 1e-3
    }
    nest  = 0
    nmat  = 0
    nfail = 0
    worst = 0
    wl    = ""
    for (k = 1; k <= rows(C0); k++) {
        if (C0[k] != c | Q0[k] != "est") {
            continue
        }
        nest++
        tp_lab(L0[k], ind, fn, pf, sg, rbk, nst, col, sgn, typ)
        if (col == 0) {
            continue
        }
        nmat++
        a = sgn * b[col]
        r = abs(a - V0[k]) / (tabs + trel * abs(V0[k]))
        if (missing(r)) {
            nfail++
            continue
        }
        if (r > worst) {
            worst = r
            wl    = L0[k]
        }
        if (r > 1) {
            nfail++
        }
    }
    printf("{txt}  case %s, %s: %g est rows, %g matched to an e(b) column, %g outside the tier, worst ratio %9.2e (%s)\n",
           c, (src == 1 ? "lavaan" : "Mplus"), nest, nmat, nfail, worst, wl)
    return((nest, nmat, nfail, worst))
}

// ---- the test's own geomin criterion, gradient and stationarity residual (tq_dq, written as a product) -----------------
real scalar tp_gq(real matrix L, real scalar eps)
{
    real colvector r
    real scalar j

    r = J(rows(L), 1, 1)
    for (j = 1; j <= cols(L); j++) {
        r = r :* (L[., j] :^ 2 :+ eps)
    }
    return(sum(r :^ (1 / cols(L))))
}

real matrix tp_gdq(real matrix L, real scalar eps)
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

// Frobenius norm of offdiag(M - diag(M) Phi), M = Lambda' G_Q: zero iff the GPA stationarity condition holds
real scalar tp_stat(real matrix L, real matrix Phi, real scalar eps)
{
    real matrix M, R

    M = L' * tp_gdq(L, eps)
    R = M - diag(diagonal(M)) * Phi
    R = R - diag(diagonal(R))
    return(sqrt(sum(R :^ 2)))
}

// ---- log text utilities. A captured log is a string colvector of lines (tp_load, between the two markers) -------------
string colvector tp_load(string scalar fn)
{
    string colvector L
    real scalar i, a, z

    L = cat(fn)
    a = 0
    z = 0
    for (i = 1; i <= rows(L); i++) {
        if (strpos(L[i], "TPMARK_BEGIN") & !strpos(L[i], "display") & a == 0) {
            a = i
        }
        if (strpos(L[i], "TPMARK_END") & !strpos(L[i], "display")) {
            z = i
        }
    }
    if (a == 0 | z <= a + 1) {
        return(J(0, 1, ""))
    }
    return(L[|a + 1 \ z - 1|])
}

string scalar tp_join(string colvector L)
{
    if (rows(L) == 0) {
        return("")
    }
    return(invtokens(L', char(10)))
}

// the number of non-overlapping occurrences of ph in the joined text
real scalar tp_cnt(string colvector L, string scalar ph)
{
    string scalar t
    real scalar n, p

    if (strlen(ph) == 0) {
        return(.)
    }
    t = tp_join(L)
    n = 0
    p = strpos(t, ph)
    while (p > 0) {
        n++
        t = substr(t, p + strlen(ph), .)
        p = strpos(t, ph)
    }
    return(n)
}

// the number of whole lines (trimmed) equal to s
real scalar tp_cntline(string colvector L, string scalar s)
{
    if (rows(L) == 0) {
        return(0)
    }
    return(sum(strtrim(L) :== s))
}

// the replay's lines R occur in the estimation's lines E in order, from the header line on. Returns 1 if so; nR is
// the number of replay lines compared
real scalar tp_prefixsame(string colvector E, string colvector R, real scalar nR)
{
    real scalar i0, j0, k
    string scalar key

    key = "DWLS estimation, WLSMV test"
    i0  = 0
    j0  = 0
    nR  = 0
    for (k = 1; k <= rows(E); k++) {
        if (i0 == 0 & strpos(E[k], key) == 1) {
            i0 = k
        }
    }
    for (k = 1; k <= rows(R); k++) {
        if (j0 == 0 & strpos(R[k], key) == 1) {
            j0 = k
        }
    }
    if (i0 == 0 | j0 == 0) {
        return(0)
    }
    nR = rows(R) - j0 + 1
    if (i0 + nR - 1 > rows(E)) {
        return(0)
    }
    return(all(E[|i0 \ i0 + nR - 1|] :== R[|j0 \ rows(R)|]))
}

// ---- e(rot) and e(crit): by row order b1..bK (asserted) and column NAME -----------------------------------------------
real colvector tp_rotv(string scalar nm)
{
    string matrix cs
    real scalar j

    cs = st_matrixcolstripe("e(rot)")
    j  = tp_pos(cs[., 2]', nm)
    if (j == 0) {
        return(J(0, 1, .))
    }
    return(st_matrix("e(rot)")[., j])
}

void tp_rotstruct(string scalar tag, real scalar K)
{
    string colvector rn
    real scalar k

    rn = J(K, 1, "")
    for (k = 1; k <= K; k++) {
        rn[k] = "b" + strofreal(k)
    }
    tp_ok(tag + ": e(rot) is " + strofreal(K) + " x 9 with rows b1.. and the nine column names, blank row equation",
          rows(st_matrix("e(rot)")) == K & cols(st_matrix("e(rot)")) == 9 &
          tp_samestr(st_matrixrowstripe("e(rot)"), (J(K, 1, ""), rn)) &
          tp_samestr(st_matrixcolstripe("e(rot)"), (J(9, 1, ""), ("starts" \ "converged" \ "minima" \ "atbest" \ "Q" \ "gpnorm" \ "gap" \ "cond" \ "nose"))))
    tp_ok(tag + ": e(crit) is " + strofreal(K) + " x 1, rows b1.., column epsilon, blank row equation",
          rows(st_matrix("e(crit)")) == K & cols(st_matrix("e(crit)")) == 1 &
          tp_samestr(st_matrixrowstripe("e(crit)"), (J(K, 1, ""), rn)) &
          tp_samestr(st_matrixcolstripe("e(crit)"), ("", "epsilon")))
}

// cond: finite, positive and identical in every row (the one joint bordered matrix)
void tp_condrows(string scalar tag)
{
    real colvector c

    c = tp_rotv("cond")
    tp_ok(tag + ": e(rot) cond is one finite value >= 1, identical in every row (" + strofreal(rows(c)) + " rows)",
          rows(c) >= 2 & !missing(c) & all(c :== c[1]) & c[1] >= 1)
}

// ---- e(Lambda_bk) and e(Phi_bk) against e(b), by name, exactly --------------------------------------------------------
void tp_names(string scalar tag, string rowvector fac)
{
    string matrix nst, rs, cs
    string rowvector ind, blk, items
    real rowvector b
    real matrix L, P
    real scalar K, k, i, j, c, nmat, nl, ok, okp, nph, m, nexpph
    string scalar t

    K   = st_numscalar("e(n_efa)")
    b   = st_matrix("e(b)")
    nst = st_matrixcolstripe("e(b)")
    ind = tokens(st_global("e(indicators)"))
    for (k = 1; k <= K; k++) {
        t     = tag + " block b" + strofreal(k)
        blk   = tokens(st_global("e(efa_b" + strofreal(k) + ")"))
        items = tokens(st_global("e(efa_items_b" + strofreal(k) + ")"))
        L     = st_matrix("e(Lambda_b" + strofreal(k) + ")")
        rs    = st_matrixrowstripe("e(Lambda_b" + strofreal(k) + ")")
        cs    = st_matrixcolstripe("e(Lambda_b" + strofreal(k) + ")")
        tp_ok(t + ": e(Lambda) is items x factors with e(efa_items) and e(efa) as its stripes",
              rows(L) == cols(items) & cols(L) == cols(blk) & tp_samestr(rs[., 2], items') & tp_samestr(cs[., 2], blk'))
        ok   = (rows(L) > 0 & cols(L) > 0)
        nmat = 0
        for (i = 1; i <= rows(L); i++) {
            for (j = 1; j <= cols(L); j++) {
                c = tp_col(nst, rs[i, 2], cs[j, 2])
                if (c == 0) {
                    ok = 0
                }
                else {
                    nmat++
                    if (L[i, j] != b[c]) {
                        ok = 0
                    }
                }
            }
        }
        nl = 0
        for (c = 1; c <= cols(b); c++) {
            if (anyof(ind, nst[c, 1]) & anyof(blk, nst[c, 2])) {
                nl++
            }
        }
        tp_ok(t + ": every entry of e(Lambda_b" + strofreal(k) + ") equals the e(b) loading of that name EXACTLY, and e(b) holds no other loading on the block (" + strofreal(nmat) + " of " + strofreal(nl) + ")",
              ok & nmat == nl & nl == rows(L) * cols(L))
        P = st_matrix("e(Phi_b" + strofreal(k) + ")")
        m = cols(blk)
        okp    = (rows(P) == m & cols(P) == m & tp_samestr(st_matrixrowstripe("e(Phi_b" + strofreal(k) + ")")[., 2], blk') &
                  tp_samestr(st_matrixcolstripe("e(Phi_b" + strofreal(k) + ")")[., 2], blk'))
        nph    = 0
        nexpph = m * (m - 1) / 2
        if (okp) {
            for (i = 1; i <= m; i++) {
                if (abs(P[i, i] - 1) > 100 * epsilon(1)) {
                    okp = 0
                }
                for (j = i + 1; j <= m; j++) {
                    c = tp_col(nst, "/", tp_covname(fac, blk[i], blk[j]))
                    if (c == 0) {
                        okp = 0
                    }
                    else {
                        nph++
                        if (P[i, j] != b[c]) {
                            okp = 0
                        }
                        if (abs(P[j, i] - b[c]) > 100 * epsilon(1)) {
                            okp = 0
                        }
                    }
                }
            }
        }
        tp_ok(t + ": e(Phi_b" + strofreal(k) + ") has unit diagonal (100 u) and its off-diagonal equals /cov(,) of e(b) EXACTLY (upper triangle; lower within 100 u), " + strofreal(nph) + " of " + strofreal(nexpph),
              okp & nph == nexpph)
    }
}

// ---- check A for one case, on the posted e() of a fit made by dwlsmv ----------------------------------------------------
void tp_checkA(string scalar c)
{
    external string colvector TP_LC, TP_LQ, TP_LL, TP_XC, TP_XQ
    string scalar tag, srcname
    string rowvector ind, fn
    string matrix nst
    real matrix BC, Lam, Psi, R, mL, mC, mR, Lr, Cr, Rr, mLr, mCr, mRr, V
    real rowvector b, cnt, pf, sg, rbk, rv, rb, dbv, dsv
    real colvector used
    real scalar src, nest, tabs, trel, j, k, ok, nun, cc, sgn, typ, nC

    fn  = ("F1", "F2", "F3", "F4")
    BC  = (1, 2 \ 3, 4)
    rbk = (1, 1, 2, 2)
    tag = "A case " + c
    ind = tokens(st_global("e(indicators)"))
    b   = st_matrix("e(b)")
    nst = st_matrixcolstripe("e(b)")
    V   = st_matrix("e(V)")
    tp_ok(tag + ": e(V) is " + strofreal(rows(V)) + " x " + strofreal(cols(V)) + ", e(b)'s size, symmetric exactly, stripes e(b)'s, no missing value",
          rows(V) == cols(b) & cols(V) == cols(b) & tp_same(V, V') &
          tp_samestr(st_matrixcolstripe("e(V)"), nst) & tp_samestr(st_matrixrowstripe("e(V)"), nst) & !missing(V))
    tp_sol(b, nst, ind, fn, Lam, Psi, R, mL, mC, mR)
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
        cnt = tp_ref(src, c, ind, fn, Lr, mLr, Cr, mCr, Rr, mRr)
        tp_ok(tag + " " + srcname + ": the fixture has loading rows, " + (c == "mbz" ? "2" : "6") +
              " factor covariance rows and " + (c == "mbr" ? "1" : "0") + " rescov rows (" + strofreal(cnt[1]) + ", " +
              strofreal(cnt[2]) + ", " + strofreal(cnt[3]) + ")",
              cnt[1] > 0 & cnt[2] == (c == "mbz" ? 2 : 6) & cnt[3] == (c == "mbr" ? 1 : 0))
        tp_alignall(tag + " " + srcname, Lam, Lr, mLr, BC, pf, sg, dbv, dsv)
        tp_ok(tag + " " + srcname + ": each block's alignment is within the tier's estimate row and unambiguous (second best > 0.1)",
              all(dbv :<= tabs + trel) & all(dsv :> 0.1))
        if (src == 1) {
            nest = sum((TP_LC :== c) :& (TP_LQ :== "est"))
        }
        else {
            nest = sum((TP_XC :== c) :& (TP_XQ :== "est"))
        }
        // posted e(b) against the est rows, by name, per element at the tier
        rb = tp_bcmp(c, src, b, nst, ind, fn, pf, sg, rbk)
        tp_ok(tag + " " + srcname + ": every est row of the fixture (" + strofreal(nest) + ") is matched to an e(b) column by name and within the tier (worst ratio " +
              strofreal(rb[4], "%9.2e") + ", " + strofreal(rb[3]) + " outside)",
              rb[1] == nest & rb[2] == nest & rb[3] == 0)
        // posted e(V) against the covariance fixture, every lower-triangle element, by name
        rv = tp_vcmp(c, src, V, nst, ind, fn, pf, sg, rbk)
        tp_ok(tag + " " + srcname + (src == 1 ? " (covariances, element form)" : " (tier 3, counted)") +
              ": every covariance element of the fixture is matched and within the tier (worst ratio " +
              strofreal(rv[3], "%9.2e") + ", " + strofreal(rv[1]) + " elements, " + strofreal(rv[4]) + " unmatched)",
              rv[2] == 0 & rv[4] == 0 & rv[1] == nest * (nest + 1) / 2 & rv[9] == rv[1])
        // the SE row, asserted at both tiers; at tier 2 since D12c (2026-12-21), as test_esem_mb_se.do check A
        tp_ok(tag + " " + srcname + ": every SE (" + strofreal(rv[10]) + " of " + strofreal(nest) +
              ") within spec 7.2's " + (src == 1 ? "tier-2 SE row 1e-8 + 1e-5 SE" : "tier-3 SE row 1e-4 + 1e-3 SE"),
              rv[11] == 0 & rv[10] == nest)
        if (src == 1) {
            tp_ok(tag + " lavaan: non-vacuity, block1 x block2 elements above 100 tol: " + strofreal(rv[5]) + " >= 80", rv[5] >= 80)
            if (c == "mbz") {
                tp_ok(tag + " lavaan: no Psi_kl element exists in the fixture (fixed 0, nothing compared 0 against 0)",
                      rv[6] == 0 & rv[7] == 0)
            }
            else {
                tp_ok(tag + " lavaan: non-vacuity, Psi_kl x block elements above 100 tol: " + strofreal(rv[6]) + " >= 80", rv[6] >= 80)
                tp_ok(tag + " lavaan: non-vacuity, Psi_kl x Psi_kl elements above 100 tol: " + strofreal(rv[7]) + " >= 8", rv[7] >= 8)
            }
        }
    }
    // every e(b) column has a lavaan est row
    used = J(rows(nst), 1, 0)
    pf   = 1..4
    sg   = J(1, 4, 1)
    for (k = 1; k <= rows(TP_LC); k++) {
        if (TP_LC[k] == c & TP_LQ[k] == "est") {
            tp_lab(TP_LL[k], ind, fn, pf, sg, rbk, nst, cc, sgn, typ)
            if (cc > 0) {
                used[cc] = used[cc] + 1
            }
        }
    }
    nun = 0
    for (j = 1; j <= rows(nst); j++) {
        if (used[j] == 0) {
            nun++
        }
    }
    tp_ok(tag + ": no e(b) column is without a lavaan est row (" + strofreal(nun) + ")", nun == 0)
    if (c == "mbz") {
        // sem drops a covariance fixed at 0 from its stripe: the four between-block covariances have no column
        tp_ok(tag + ": e(b) has the within-block covariances and no between-block one", sum(substr(nst[., 2], 1, 4) :== "cov(") == 2 &
              anyof(nst[., 2], "cov(F1,F2)") & anyof(nst[., 2], "cov(F3,F4)"))
    }
    tp_names(tag, fn)
    tp_rotstruct(tag, 2)
    tp_condrows(tag)
    tp_ok(tag + ": e(crit) is Mplus rule for m = 2, .0001, in both rows", rows(st_matrix("e(crit)")) == 2 & all(abs(st_matrix("e(crit)") :- .0001) :<= 1e-18))
}

// ---- check B for one K = 3 fit: e(crit), Q and stationarity recomputed per block, the one-factor row ---------------------
void tp_blockcheck(string scalar tag, real rowvector expeps)
{
    real matrix L, Phi
    real colvector Qp, gpn, crit, st, cv, mi, ab, gp, nse
    real scalar K, k, m, qe, qc, tolq, e1, ek, qw, relq, flo, rown, rwrong, lmax
    string scalar t

    K    = cols(expeps)
    Qp   = tp_rotv("Q")
    gpn  = tp_rotv("gpnorm")
    st   = tp_rotv("starts")
    cv   = tp_rotv("converged")
    mi   = tp_rotv("minima")
    ab   = tp_rotv("atbest")
    gp   = tp_rotv("gap")
    nse  = tp_rotv("nose")
    crit = st_matrix("e(crit)")[., 1]
    tp_ok(tag + ": e(rot) and e(crit) have " + strofreal(K) + " rows and every e(rot) column read by name exists",
          rows(crit) == K & rows(Qp) == K & rows(gpn) == K & rows(st) == K & rows(cv) == K & rows(mi) == K &
          rows(ab) == K & rows(gp) == K & rows(nse) == K)
    if (rows(crit) != K | rows(Qp) != K | rows(gpn) != K | rows(st) != K | rows(cv) != K | rows(mi) != K |
        rows(ab) != K | rows(gp) != K | rows(nse) != K) {
        return
    }
    tp_ok(tag + ": every block's nose is 0 (e(V) is posted)", all(nse :== 0))
    e1 = expeps[1]
    for (k = 1; k <= K; k++) {
        t   = tag + " block b" + strofreal(k)
        L   = st_matrix("e(Lambda_b" + strofreal(k) + ")")
        Phi = st_matrix("e(Phi_b" + strofreal(k) + ")")
        m   = cols(L)
        ek  = expeps[k]
        tp_ok(t + ": e(crit) is the epsilon typed or inherited (" + strofreal(ek) + "), got " + strofreal(crit[k]),
              abs(crit[k] - ek) <= 1e-14 * ek)
        qe   = tp_gq(L, ek)
        qc   = tp_gq(L, crit[k])
        tolq = 100 * epsilon(1) * (m + 2 + max(abs(ln(L :^ 2 :+ ek)))) * max((1, cond(Phi)))
        tp_ok(t + ": e(rot) Q equals the criterion recomputed at the expected epsilon (rel " + strofreal(abs(qe - Qp[k]) / Qp[k], "%9.2e") + " <= " + strofreal(tolq, "%9.2e") + ")",
              abs(qe - Qp[k]) <= tolq * Qp[k])
        tp_ok(t + ": e(rot) Q equals the criterion recomputed at e(crit)'s epsilon", abs(qc - Qp[k]) <= tolq * Qp[k])
        if (ek != e1) {
            qw   = tp_gq(L, e1)
            relq = abs(qw - Qp[k]) / min((qw, Qp[k]))
            lmax = max(L :^ 2)
            flo  = 0.99 * abs(ek - e1) / (lmax + max((e1, ek)))
            tp_ok(t + ": negative control, the criterion at block 1's epsilon differs from e(rot) Q by " + strofreal(relq, "%9.2e") + " >= derived floor " + strofreal(flo, "%9.2e") + " > 100 tolQ",
                  relq >= flo & flo > 100 * tolq)
        }
        if (m >= 2) {
            rown = tp_stat(L, Phi, ek)
            tp_ok(t + ": stationarity residual offdiag(M - diag(M) Phi) at its own epsilon " + strofreal(rown, "%9.2e") + " < 1e-4 (derived <= 1.8e-5)", rown < 1e-4)
            tp_ok(t + ": e(rot) gpnorm below the GPA stopping value 1e-5, " + strofreal(st[k]) + " starts, " + strofreal(cv[k]) + " converged",
                  gpn[k] < 1e-5 & st[k] == 30 & cv[k] >= 1 & mi[k] >= 1 & ab[k] >= 1 & ab[k] <= cv[k] & ((gp[k] >= .) == (mi[k] == 1)))
            if (ek != e1) {
                rwrong = tp_stat(L, Phi, e1)
                tp_ok(t + ": negative control, the residual at block 1's epsilon " + strofreal(rwrong, "%9.2e") + " exceeds max(10 x own " + strofreal(rown, "%9.2e") + ", 1e-4)",
                      rwrong > 10 * rown & rwrong > 1e-4)
            }
        }
        else {
            tp_ok(t + ": one factor, the row is starts 1, converged 1, minima 1, atbest 1, gpnorm 0, gap missing",
                  st[k] == 1 & cv[k] == 1 & mi[k] == 1 & ab[k] == 1 & gpn[k] == 0 & gp[k] >= .)
            tp_ok(t + ": one factor, e(Lambda) is " + strofreal(rows(L)) + " x 1 and e(Phi) is 1 x 1 equal to 1", cols(L) == 1 & rows(Phi) == 1 & cols(Phi) == 1 & Phi[1, 1] == 1)
        }
    }
}

// ---- check D: the display at estimation and the two replays --------------------------------------------------------------
void tp_dcmp(string scalar lbl, string colvector E, string colvector R1, string colvector R2, string scalar mk1,
             string scalar mk2)
{
    real scalar nR, ok

    ok = tp_prefixsame(E, R1, nR)
    tp_ok(lbl + ": the display at estimation holds the replay's lines in order from the header on (" + strofreal(nR) + " lines, > 20)",
          ok & nR > 20)
    tp_ok(lbl + ": the replay after estimates save, ereturn clear, estimates use is line for line the replay before (" + strofreal(rows(R1)) + " lines, > 20)",
          rows(R1) > 20 & tp_samestr(R1, R2))
    tp_ok(lbl + ": the replay holds the text [" + mk1 + "] and [" + mk2 + "]", tp_cnt(R1, mk1) > 0 & tp_cnt(R1, mk2) > 0)
}

// ---- check E: the test's own standardization map, written from spec ES-MB6(e),(f) and D7 ---------------------------------
// b: e(b) (q columns, stripe stp); ind: indicators; fac: every factor of the model; unitv: the block factors, whose
// psi_ff = 1 is fixed and not posted. Returns g (1 x (q + nI)): e(b)'s columns standardized, then theta*_j = 1 -
// (Lambda Phi Lambda')_jj per indicator; outst is its stripe. A factor with no variance row that is not a block factor,
// or a name not in the lists, gives an empty result. Phi = (I-B)^-1 Psi (I-B)^-T by luinv (the routine uses the
// finite series), s_f = sqrt(Phi_ff):
//   loading l s_f; path b s_f / s_t; psi_ff / Phi_ff; psi_fg / sqrt(psi_ff psi_gg); threshold unchanged;
//   rescov theta_jk / sqrt(theta*_jj theta*_kk)
real rowvector tp_smap(real rowvector b, string matrix stp, string rowvector ind, string rowvector fac,
                       string rowvector unitv, string matrix outst)
{
    external real scalar TP_CONDIB
    real matrix Lam, Bm, Ps, A, Phi
    real rowvector g, hasv, typ, r1, r2
    real colvector s, th
    string scalar eq, nm, inner, a, z
    real scalar q, nI, nF, c, i, j, p, f

    q    = cols(b)
    nI   = cols(ind)
    nF   = cols(fac)
    Lam  = J(nI, nF, 0)
    Bm   = J(nF, nF, 0)
    Ps   = J(nF, nF, 0)
    hasv = J(1, nF, 0)
    typ  = J(1, q, 0)
    r1   = J(1, q, 0)
    r2   = J(1, q, 0)
    outst = J(0, 2, "")
    for (c = 1; c <= q; c++) {
        eq = stp[c, 1]
        nm = stp[c, 2]
        if (eq == "/") {
            inner = substr(nm, 5, strlen(nm) - 5)
            p     = strpos(inner, ",")
            if (p == 0) {
                a = inner
                z = inner
            }
            else {
                a = substr(inner, 1, p - 1)
                z = substr(inner, p + 1, .)
            }
            if (substr(a, 1, 2) == "e.") {
                a = substr(a, 3, .)
            }
            if (substr(z, 1, 2) == "e.") {
                z = substr(z, 3, .)
            }
            if (anyof(ind, a)) {
                typ[c] = 5
                r1[c]  = tp_pos(ind, a)
                r2[c]  = tp_pos(ind, z)
                if (r1[c] == 0 | r2[c] == 0) {
                    return(J(1, 0, .))
                }
            }
            else {
                typ[c] = 3
                r1[c]  = tp_pos(fac, a)
                r2[c]  = tp_pos(fac, z)
                if (r1[c] == 0 | r2[c] == 0) {
                    return(J(1, 0, .))
                }
                Ps[r1[c], r2[c]] = b[c]
                Ps[r2[c], r1[c]] = b[c]
                if (r1[c] == r2[c]) {
                    hasv[r1[c]] = 1
                }
            }
        }
        else if (substr(eq, 1, 1) == "/") {
            typ[c] = 4
        }
        else if (anyof(ind, eq)) {
            typ[c] = 1
            r1[c]  = tp_pos(ind, eq)
            r2[c]  = tp_pos(fac, nm)
            if (r2[c] == 0) {
                return(J(1, 0, .))
            }
            Lam[r1[c], r2[c]] = b[c]
        }
        else {
            typ[c] = 2
            r1[c]  = tp_pos(fac, eq)
            r2[c]  = tp_pos(fac, nm)
            if (r1[c] == 0 | r2[c] == 0) {
                return(J(1, 0, .))
            }
            Bm[r1[c], r2[c]] = b[c]
        }
    }
    for (f = 1; f <= nF; f++) {
        if (!hasv[f]) {
            if (!anyof(unitv, fac[f])) {
                return(J(1, 0, .))
            }
            Ps[f, f] = 1
        }
    }
    A   = luinv(I(nF) - Bm)
    Phi = A * Ps * A'
    s   = sqrt(diagonal(Phi))
    th  = 1 :- rowsum((Lam * Phi) :* Lam)
    TP_CONDIB = cond(I(nF) - Bm)
    g = J(1, q + nI, .)
    for (c = 1; c <= q; c++) {
        if (typ[c] == 1) {
            g[c] = b[c] * s[r2[c]]
        }
        else if (typ[c] == 2) {
            g[c] = b[c] * s[r2[c]] / s[r1[c]]
        }
        else if (typ[c] == 3) {
            if (r1[c] == r2[c]) {
                g[c] = Ps[r1[c], r1[c]] / Phi[r1[c], r1[c]]
            }
            else {
                g[c] = b[c] / sqrt(Ps[r1[c], r1[c]] * Ps[r2[c], r2[c]])
            }
        }
        else if (typ[c] == 4) {
            g[c] = b[c]
        }
        else {
            g[c] = b[c] / sqrt(th[r1[c]] * th[r2[c]])
        }
    }
    for (j = 1; j <= nI; j++) {
        g[q + j] = th[j]
    }
    outst = stp \ J(nI, 2, "/")
    for (j = 1; j <= nI; j++) {
        outst[q + j, 2] = "var(e." + ind[j] + ")"
    }
    return(g)
}

// central difference of the map at b along column c with step d
real rowvector tp_cd(real rowvector b, real scalar c, real scalar d, string matrix stp, string rowvector ind,
                     string rowvector fac, string rowvector unitv)
{
    real rowvector bp, bm, gp, gm
    string matrix st0

    bp    = b
    bm    = b
    bp[c] = b[c] + d
    bm[c] = b[c] - d
    gp    = tp_smap(bp, stp, ind, fac, unitv, st0)
    gm    = tp_smap(bm, stp, ind, fac, unitv, st0)
    return((gp - gm) / (2 * d))
}

// J (m x q): Richardson-extrapolated central differences of the map over every column with a nonzero row or column of
// V; Bc: the per-column bound; dg: the bound on one evaluation of the map
real matrix tp_fdj(real rowvector b, string matrix stp, string rowvector ind, string rowvector fac,
                   string rowvector unitv, real matrix V, real scalar h, real rowvector Bc, real scalar dg)
{
    external real scalar TP_CONDIB
    real matrix Jm
    real rowvector g0, D1, D2, DR, Q1, DRq
    string matrix st0
    real scalar q, m, c

    g0 = tp_smap(b, stp, ind, fac, unitv, st0)
    q  = cols(b)
    m  = cols(g0)
    Jm = J(m, q, 0)
    Bc = J(1, q, 0)
    dg = 100 * epsilon(1) * max((1, max(abs(g0)))) * max((1, TP_CONDIB))
    for (c = 1; c <= q; c++) {
        if (!(any(V[c, .] :!= 0) | any(V[., c] :!= 0))) {
            continue
        }
        D1  = tp_cd(b, c, h, stp, ind, fac, unitv)
        D2  = tp_cd(b, c, 2 * h, stp, ind, fac, unitv)
        Q1  = tp_cd(b, c, h / 2, stp, ind, fac, unitv)
        DR  = (4 * D1 - D2) / 3
        DRq = (4 * Q1 - D1) / 3
        Jm[., c] = DR'
        Bc[c]    = 10 * (1.5 * dg / h + (16 / 15) * max(abs(DR - DRq)))
    }
    return(Jm)
}

// the whole of check E on the posted e() and the matrices tp_bs, tp_Vs written by dwlsmv_m11_std(); gname: the outside
// factor predicted by the blocks ("" when none), whose loadings must have non-unit J_g rows
void tp_stdcheck(string scalar tag, string scalar gname)
{
    external real scalar TP_CONDIB
    string rowvector ind, fac, unitv, bk, ee
    string matrix stp, sst, myst
    real rowvector b, g, SB, Bc, ex
    real matrix V, SV, Jm, Ja, Va, Ba, tol, SVf, Jp, SVp, Rt
    real scalar q, nI, K, k, c, i, j, nex, ok, dg, h, worstg, worstv, nonv, nunitg, ng, cstar, best, ctrl, nbb

    b   = st_matrix("e(b)")
    V   = st_matrix("e(V)")
    stp = st_matrixcolstripe("e(b)")
    ind = tokens(st_global("e(indicators)"))
    q   = cols(b)
    nI  = cols(ind)
    K   = st_numscalar("e(n_efa)")
    fac = tokens(substr(tokens(st_global("e(canon)"), ";")[1], 8, .))
    unitv = J(1, 0, "")
    for (k = 1; k <= K; k++) {
        unitv = unitv, tokens(st_global("e(efa_b" + strofreal(k) + ")"))
    }
    g = tp_smap(b, stp, ind, fac, unitv, myst)
    tp_ok(tag + ": the test's map reads every e(b) column (factors " + invtokens(fac) + ")", cols(g) == q + nI)
    if (cols(g) != q + nI) {
        return
    }
    SB  = st_matrix("tp_bs")
    sst = st_matrixcolstripe("tp_bs")
    SV  = st_matrix("tp_Vs")
    tp_ok(tag + ": dwlsmv_m11_std writes q + nI = " + strofreal(q + nI) + " values, a covariance of that size, and the stripe of e(b) then var(e.y) per indicator",
          cols(SB) == q + nI & rows(SV) == q + nI & cols(SV) == q + nI & tp_samestr(sst, myst))
    if (cols(SB) != q + nI | rows(SV) != q + nI | cols(SV) != q + nI | !tp_samestr(sst, myst)) {
        return
    }
    worstg = max(abs(g - SB) :/ (1 :+ abs(SB)))
    tp_ok(tag + ": standardized estimates equal the test's own map by name, worst |dg| / (1 + |g|) " + strofreal(worstg, "%9.2e") + " <= 1e-12",
          !missing(g) & !missing(SB) & worstg <= 1e-12)
    // ESS3(c): every block's loadings, and every covariance between block factors, are the raw rotated values EXACTLY
    for (k = 1; k <= K; k++) {
        bk = tokens(st_global("e(efa_b" + strofreal(k) + ")"))
        ex = J(1, 0, .)
        for (c = 1; c <= q; c++) {
            if (anyof(ind, stp[c, 1]) & anyof(bk, stp[c, 2])) {
                ex = ex, c
            }
        }
        tp_ok(tag + ": the " + strofreal(cols(ex)) + " standardized loadings of block b" + strofreal(k) + " equal e(b) EXACTLY (ESS3(c))",
              cols(ex) > 0 & all(SB[ex] :== b[ex]))
    }
    ex = J(1, 0, .)
    for (c = 1; c <= q; c++) {
        if (stp[c, 1] == "/" & substr(stp[c, 2], 1, 4) == "cov(") {
            ee = tp_ends(stp[c, 2])
            if (anyof(unitv, ee[1]) & anyof(unitv, ee[2])) {
                ex = ex, c
            }
        }
    }
    tp_ok(tag + ": the " + strofreal(cols(ex)) + " covariances between block factors (within and between blocks) equal e(b) EXACTLY",
          cols(ex) > 0 & all(SB[ex] :== b[ex]))
    // J V J' against finite differences of the test's own map
    h  = 1e-3
    Jm = tp_fdj(b, stp, ind, fac, unitv, V, h, Bc, dg)
    Va = abs(V)
    Ja = abs(Jm)
    Ba = J(rows(Jm), 1, 1) * Bc
    SVf = Jm * V * Jm'
    SVf = (SVf + SVf') / 2
    tol = Ba * Va * (Ja + Ba)' + Ja * Va * Ba' + 1000 * epsilon(1) * (Ja * Va * Ja')
    tol = (tol + tol') / 2
    Rt  = abs(SV - SVf) :/ (tol :+ (tol :== 0))
    worstv = max(Rt)
    tp_ok(tag + ": J V J' of dwlsmv_m11_std equals the finite-difference one within the derived bound, worst |dV| / tol " + strofreal(worstv, "%9.2e") + " <= 1 (max B_c " + strofreal(max(Bc), "%9.2e") + ", dg " + strofreal(dg, "%9.2e") + ")",
          !missing(SV) & !missing(SVf) & worstv <= 1)
    nonv = 1
    for (i = 1; i <= rows(SV); i++) {
        if (SV[i, i] > 0) {
            if (tol[i, i] > 1e-6 * SV[i, i]) {
                nonv = 0
            }
        }
    }
    tp_ok(tag + ": non-vacuity, max B_c <= 1e-6 and tol_ii <= 1e-6 V*_ii for every non-constant diagonal (floors chosen before measuring)",
          max(Bc) <= 1e-6 & nonv)
    // negative control: one column of J (the one with the largest weight in J V J') scaled by 1.01
    cstar = 0
    best  = 0
    for (c = 1; c <= q; c++) {
        if (any(V[c, .] :!= 0) | any(V[., c] :!= 0)) {
            if (sum(Ja[., c]) * sqrt(V[c, c]) > best) {
                best  = sum(Ja[., c]) * sqrt(V[c, c])
                cstar = c
            }
        }
    }
    ctrl = 0
    if (cstar > 0) {
        Jp = Jm
        Jp[., cstar] = 1.01 * Jm[., cstar]
        SVp = Jp * V * Jp'
        SVp = (SVp + SVp') / 2
        ctrl = max(abs(SVp - SVf) :/ (tol :+ (tol :== 0)))
    }
    tp_ok(tag + ": negative control, scaling one J column by 1.01 moves J V J' by " + strofreal(ctrl, "%9.2e") + " x tol (> 10)", ctrl > 10)
    if (gname != "") {
        nunitg = 0
        ng     = 0
        for (c = 1; c <= q; c++) {
            if (anyof(ind, stp[c, 1]) & stp[c, 2] == gname) {
                ng++
                nbb = max(abs(Jm[c, .] - I(q)[c, .]))
                if (nbb > 0.01) {
                    nunitg++
                }
            }
        }
        tp_ok(tag + ": the J_g rows of the " + strofreal(ng) + " loadings on " + gname + " are not unit rows (" + strofreal(nunitg) + " of them differ from a unit row by > 0.01)",
              ng > 0 & nunitg == ng)
    }
}

// ---- check C: what the output must say when e(V) is withheld (owner, 2026-12-19, display review) --------------------------
// all lines, trimmed, as one text with single blanks: a paragraph is compared whatever its line breaks
string scalar tp_flat(string colvector L)
{
    if (rows(L) == 0) {
        return("")
    }
    return(stritrim(invtokens(strtrim(L)', " ")))
}

real scalar tp_fcnt(string colvector L, string scalar ph)
{
    return(tp_cnt(tp_flat(L), ph))
}

// "F1 F2|F3 F4" -> ("F1 F2", "F3 F4")
string rowvector tp_split(string scalar s)
{
    string rowvector a, v
    real scalar i

    a = tokens(s, "|")
    v = J(1, 0, "")
    for (i = 1; i <= cols(a); i = i + 2) {
        v = v, a[i]
    }
    return(v)
}

// the colour in force at the first occurrence of ph in a smcl log: "err", "txt", "res", ... ; "" when ph is absent
string scalar tp_color(string colvector S, string scalar ph)
{
    string scalar t, c
    real scalar p, q, best
    string rowvector tags
    real scalar i

    t = invtokens(S', " ")
    p = strpos(t, ph)
    if (p == 0) {
        return("")
    }
    t    = substr(t, 1, p - 1)
    tags = ("err", "txt", "res", "com", "inp")
    best = 0
    c    = "none"
    for (i = 1; i <= cols(tags); i++) {
        q = strrpos(t, "{" + tags[i] + "}")
        if (q > best) {
            best = q
            c    = tags[i]
        }
    }
    return(c)
}

// the reason of one block (k), or of the fit (codes 3 and 5), for the nose code c; K blocks; fk the block's factors; an its
// anchor items. Written out here, not read from the ado
string scalar tp_reason(real scalar K, real scalar k, real scalar c, string scalar fk, string scalar an)
{
    string scalar h, o, a

    a = (K > 1 ? " for all blocks" : "")
    if (c == 3) {
        return("Standard errors are withheld" + a + ": at these estimates the model does not determine every parameter (the weighted Jacobian of the unrotated model is rank deficient: smallest to largest singular value below 1e-8). The estimates are a converged solution, but other values may fit equally well.")
    }
    if (c == 5) {
        return("Standard errors are withheld" + a + ": the covariance of the unrotated estimates is not available (it holds a missing value). The estimates do not depend on it and are reported as usual.")
    }
    h = (K > 1 ? "Block b" + strofreal(k) + " (" + fk + "): standard errors are withheld for all blocks" : "Standard errors are withheld")
    o = (K > 1 ? " of this block" : "")
    if (c == 2) {
        return(h + " because the unrotated fit is inadmissible: the communality of an item" + o + " exceeds 1, so its residual variance is negative. The estimates, T3 and the fit indices are shown, but they belong to an inadmissible solution.")
    }
    if (c == 4) {
        return(h + " because the geomin criterion is degenerate at the rotated solution, or a matrix they need has a missing value. If the criterion is degenerate, nearby rotations may be almost as good, so read the rotated loadings and factor correlations" + o + " with caution. T3 and the fit indices do not depend on the rotation.")
    }
    if (cols(tokens(fk)) == 1) {
        a = "anchored at the item " + an + ", whose unrotated loading on the block's factor is zero at the estimate"
    }
    else {
        a = "anchored at the items " + an + ", and the matrix of the unrotated loadings of those items on the block's factors is singular at the estimate"
    }
    return(h + " because of the coordinates the fit was computed in. They are " + a + " (the echelon chart is degenerate there). The covariance of the unrotated estimates, from which the standard errors are computed, does not exist in those coordinates. The estimates, T3 and the fit indices are reported as usual.")
}

// L: the text log, S: the smcl log of the same output. nose: one code per block. fk, an: factors and anchor items per block.
// what: "est" (estimation), "rep" (replay) or "std" (replay, standardized: no tables, so no headings)
void tp_creason(string scalar tg, string colvector L, string colvector S, real rowvector nose, string rowvector fk,
                string rowvector an, string scalar what)
{
    real scalar K, k, n, p, p0, fitl, red, m1
    string scalar top, bl, r, f, flag, hd, cw

    K    = cols(nose)
    fitl = (nose[1] == 3 | nose[1] == 5)
    red  = anyof(nose, 2) | anyof(nose, 3) | anyof(nose, 4)
    f    = tp_flat(L)
    // the one line under the header
    n  = 0
    bl = ""
    for (k = 1; k <= K; k++) {
        if (!fitl & nose[k] != 0) {
            n++
            bl = bl + (n > 1 ? ", " : "") + "b" + strofreal(k)
        }
    }
    if (K == 1) {
        top = "No standard errors are reported for the rotated estimates (reason at the end)."
    }
    else if (fitl) {
        top = "No standard errors for any block (reason at the end)."
    }
    else {
        top = "No standard errors for any block, because of block" + (n > 1 ? "s " : " ") + bl + " (reason" + (n > 1 ? "s" : "") + " at the end)."
    }
    tp_ok(tg + ": the top line [" + top + "] is one line, printed once", tp_cntline(L, top) == 1)
    cw = (red ? "err" : "txt")
    tp_ok(tg + ": the top line's colour is " + cw + " (got " + tp_color(S, substr(top, 1, 32)) + ")", tp_color(S, substr(top, 1, 32)) == cw)
    // the reasons: one per failing block in block order, or the fit's once; each exact, in its colour, after everything else
    p0 = strpos(f, "Category counts")
    if (what == "est") {
        tp_ok(tg + ": the category counts are printed (so that the order check is not vacuous)", p0 > 0)
    }
    m1 = 0
    for (k = 1; k <= (fitl ? 1 : K); k++) {
        if (nose[k] == 0) {
            tp_ok(tg + ": no reason for the healthy block b" + strofreal(k), tp_cnt(f, "Block b" + strofreal(k) + " (" + fk[k] + "): standard errors") == 0)
            continue
        }
        m1++
        r = tp_reason(K, k, nose[k], fk[k], an[k])
        p = strpos(f, r)
        tp_ok(tg + ": the reason for code " + strofreal(nose[k]) + (fitl | K == 1 ? "" : " of block b" + strofreal(k)) + " is exact and printed once", tp_cnt(f, r) == 1)
        tp_ok(tg + ": it comes after the tables, the category counts and the earlier reason", p > p0 & p > strpos(f, top))
        p0 = p
        cw = (anyof((5, 6), nose[k]) ? "txt" : "err")
        tp_ok(tg + ": its colour is " + cw + " (got " + tp_color(S, substr(r, 1, 46)) + ")", tp_color(S, substr(r, 1, 46)) == cw)
    }
    tp_ok(tg + ": the output ends with the reason", substr(f, -strlen(r), .) == r)
    tp_ok(tg + ": no other reason is printed (" + strofreal(m1) + ")", tp_cnt(f, "tandard errors are withheld") == m1)
    tp_ok(tg + ": no line is wider than 80 columns", max(strlen(L)) <= 80)
    // the headings and their flags (several blocks only; a fit-level code flags none)
    if (what != "std" & K > 1) {
        for (k = 1; k <= K; k++) {
            flag = ""
            if (nose[k] == 2) {
                flag = "a communality exceeds 1 (see the end)"
            }
            if (nose[k] == 4) {
                flag = "degenerate rotation (see the end)"
            }
            if (nose[k] == 6) {
                flag = "singular anchor items (see the end)"
            }
            hd = "Block b" + strofreal(k) + " (" + fk[k] + ")"
            if (cols(tokens(fk[k])) == 1) {
                hd = hd + ": one factor, no rotation" + (flag == "" ? "" : "; " + flag)
            }
            else {
                hd = hd + (flag == "" ? "" : ": " + flag)
            }
            tp_ok(tg + ": the heading [" + hd + "] is printed once", tp_cntline(L, hd) == 1)
            cw = (anyof((2, 4), nose[k]) ? "err" : "txt")
            tp_ok(tg + ": the heading's colour is " + cw, tp_color(S, hd) == cw)
        }
    }
    if (what == "std") {
        tp_ok(tg + ": standardized is refused in plain words, once",
              tp_cnt(f, "standardized is not available for this fit: it needs standard errors, and they could not be computed.") == 1)
        tp_ok(tg + ": the refusal does not print a code's name", tp_cnt(f, "(reason: ") == 0)
    }
    tp_ok(tg + ": cond is missing, so the joint-cond line is not printed", tp_cnt(f, st_global("TPM_JOINT")) == 0)
}

// ---- check G: the outside parameters ----------------------------------------------------------------------------------------
void tp_outcheck(string scalar tg, string colvector L, real scalar withv)
{
    string rowvector btw, wth
    real scalar i

    btw = ("cov(F1,F3)", "cov(F1,F4)", "cov(F2,F3)", "cov(F2,F4)")
    wth = ("cov(F1,F2)", "cov(F3,F4)")
    tp_ok(tg + ": the title [" + st_global("TPM_OUT_TTL") + "] is printed once", tp_cnt(L, st_global("TPM_OUT_TTL")) == 1)
    for (i = 1; i <= cols(btw); i++) {
        tp_ok(tg + ": the between-block covariance " + btw[i] + " is listed exactly once", tp_cnt(L, btw[i]) == 1)
    }
    for (i = 1; i <= cols(wth); i++) {
        tp_ok(tg + ": the within-block covariance " + wth[i] + " is not listed", tp_cnt(L, wth[i]) == 0)
    }
    if (!withv) {
        tp_ok(tg + ": without e(V) the title says (no standard errors)", tp_cnt(L, st_global("TPM_OUT_TTL") + " (no standard errors)") == 1)
    }
}

end
mata:

// the replay's lines are contained in the estimation's, from the header on, and there are at least 10 of them
real scalar tp_prefixok(string colvector E, string colvector R)
{
    real scalar nR, ok, k, inb
    real colvector keep

    // the estimation's category counts stand between the tables and the reason: taken out up to the next blank line
    keep = J(rows(E), 1, 1)
    inb   = 0
    for (k = 1; k <= rows(E); k++) {
        if (strpos(E[k], "Category counts") == 1) {
            inb = 1
        }
        else if (inb & strtrim(E[k]) == "") {
            inb = 0
        }
        keep[k] = !inb
    }
    ok = (sum(!keep) > 0) & tp_prefixsame(select(E, keep), R, nR)
    return(ok & nR >= 10)
}

// D15a review, 2026-12-20: the matrix printed under the title ttl (matlist, %9.3f) against W, cell by cell, as
// printed. Rows are found by their label after the title; lower: a symmetric matrix, of which matlist prints the
// lower triangle. Returns the number of cells that agree, or -1 when the title is not printed exactly once
real scalar tp_printed(string colvector L, string scalar ttl, real matrix W, string colvector rn, real scalar lower)
{
    string rowvector t
    real scalar i, j, k, r, n, hit

    if (tp_cntline(L, ttl) != 1) {
        return(-1)
    }
    i = 1
    while (strtrim(L[i]) != ttl) {
        i++
    }
    n = 0
    for (r = 1; r <= rows(W); r++) {
        hit = 0
        // the matrix ends at its third rule: stop at the next title or after 4 + rows(W) + 3 lines
        for (k = i + 1; k <= min((rows(L), i + rows(W) + 7)); k++) {
            t = tokens(subinstr(L[k], "|", " | "))
            if (cols(t) > 2 & hit == 0) {
                if (t[1] == rn[r] & t[2] == "|") {
                    hit = k
                }
            }
        }
        if (hit > 0) {
            t = tokens(subinstr(L[hit], "|", " | "))
            for (j = 1; j <= (lower ? r : cols(W)); j++) {
                if (cols(t) >= 2 + j) {
                    n = n + (t[2 + j] == strtrim(strofreal(W[r, j], "%9.3f")))
                }
            }
        }
    }
    return(n)
}

// every matrix the display prints for block k, against e(Lambda_bk), e(Phi_bk) and the standard errors read from
// e(V) by name (the test's own reading)
void tp_blocktables(string scalar tg, string colvector L, string colvector Lse, real scalar k)
{
    real matrix La, Ph, SL, SP, V
    string matrix stp
    string colvector ri, rf
    string scalar ib
    real scalar i, j, m, p

    ib  = ", block b" + strofreal(k)
    La  = st_matrix("e(Lambda_b" + strofreal(k) + ")")
    Ph  = st_matrix("e(Phi_b" + strofreal(k) + ")")
    ri  = st_matrixrowstripe("e(Lambda_b" + strofreal(k) + ")")[., 2]
    rf  = st_matrixcolstripe("e(Lambda_b" + strofreal(k) + ")")[., 2]
    V   = st_matrix("e(V)")
    stp = st_matrixcolstripe("e(V)")
    p   = rows(La)
    m   = cols(La)
    SL  = J(p, m, .)
    SP  = J(m, m, .)
    for (j = 1; j <= m; j++) {
        for (i = 1; i <= p; i++) {
            SL[i, j] = sqrt(V[tp_col(stp, ri[i], rf[j]), tp_col(stp, ri[i], rf[j])])
        }
        for (i = j + 1; i <= m; i++) {
            SP[i, j] = sqrt(V[tp_col(stp, "/", "cov(" + rf[j] + "," + rf[i] + ")"), tp_col(stp, "/", "cov(" + rf[j] + "," + rf[i] + ")")])
        }
    }
    tp_ok(tg + ib + ": the printed loadings are e(Lambda_bk)'s, every cell", tp_printed(L, "Rotated loadings" + ib, La, ri, 0) == p * m)
    tp_ok(tg + ib + ": the printed factor correlations are e(Phi_bk)'s, every cell", tp_printed(L, "Factor correlations" + ib, Ph, rf, 1) == m * (m + 1) / 2)
    tp_ok(tg + ib + ": the printed standard errors of the loadings are e(V)'s by name, every cell", tp_printed(Lse, "Standard errors of the rotated loadings" + ib, SL, ri, 0) == p * m)
    tp_ok(tg + ib + ": the printed standard errors of the correlations are e(V)'s by name, every cell", tp_printed(Lse, "Standard errors of the factor correlations" + ib, SP, rf, 1) == m * (m + 1) / 2)
}

// the first line holding the phrase ph, 0 if none
real scalar tp_first(string colvector L, string scalar ph)
{
    real scalar i

    for (i = 1; i <= rows(L); i++) {
        if (strpos(L[i], ph) > 0) {
            return(i)
        }
    }
    return(0)
}

end

* ---- Stata-level helpers ------------------------------------------------------------------------------------------------

* one counted check (the counter lives in Mata, shared with every Mata check)
capture program drop tp_note
program tp_note
    args lbl ok
    mata: tp_ok(st_local("lbl"), `ok')
end

* a counted check whose condition is a Mata expression (real scalar): tp_mchk "label" expression
capture program drop tp_mchk
program tp_mchk
    gettoken lbl 0 : 0
    mata: st_local("tpok", strofreal((`0')))
    tp_note "`lbl'" `tpok'
end

* run a command with its output captured between two marker lines; the lines stay in the Mata external TPL_<tag>.
* e() is cleared first (a failed fit must leave nothing behind): use tp_rep for a replay
capture program drop tp_run
program tp_run, rclass
    gettoken tag 0 : 0
    capture mata: dwlsmv_m11_clear()
    ereturn clear
    tempfile lg
    tempfile lgs
    quietly log using "`lg'", text replace name(tplog)
    quietly log using "`lgs'", smcl replace name(tpslog)
    noisily display "TPMARK_BEGIN"
    capture noisily `0'
    local rc = _rc
    noisily display "TPMARK_END"
    quietly log close tpslog
    quietly log close tplog
    mata: TPL_`tag' = tp_load(st_local("lg"))
    mata: TPS_`tag' = tp_load(st_local("lgs"))
    return scalar rc = `rc'
end

* the same for a replay or any command that needs the active results: nothing is cleared
capture program drop tp_rep
program tp_rep, rclass
    gettoken tag 0 : 0
    tempfile lg
    tempfile lgs
    quietly log using "`lg'", text replace name(tplog)
    quietly log using "`lgs'", smcl replace name(tpslog)
    noisily display "TPMARK_BEGIN"
    capture noisily `0'
    local rc = _rc
    noisily display "TPMARK_END"
    quietly log close tpslog
    quietly log close tplog
    mata: TPL_`tag' = tp_load(st_local("lg"))
    mata: TPS_`tag' = tp_load(st_local("lgs"))
    return scalar rc = `rc'
end

capture program drop tp_loadcase
program tp_loadcase
    args c
    import delimited using "fixtures/data/esem_mb_`c'.csv", clear varnames(1) delimiters(",")
end

* the macros of one block of the posted results, exact
capture program drop tp_macs
program tp_macs
    args k names items
    tp_note "e(efa_b`k') is [`names']" `=("`e(efa_b`k')'" == "`names'")'
    tp_note "e(efa_items_b`k') is [`items']" `=("`e(efa_items_b`k')'" == "`items'")'
    tp_note "e(efa_role_b`k') is exogenous" `=("`e(efa_role_b`k')'" == "exogenous")'
    tp_note "e(criterion_b`k') is geomin" `=("`e(criterion_b`k')'" == "geomin")'
    tp_note "e(rotation_b`k') is oblique" `=("`e(rotation_b`k')'" == "oblique")'
    tp_note "e(crit_input_b`k') is raw" `=("`e(crit_input_b`k')'" == "raw")'
    tp_note "e(rot_common_b`k') is common" `=("`e(rot_common_b`k')'" == "common")'
end

* ---- the stubs (check C only). A function in memory is found before the library: drop the library copy first. The
* callers of dwlsmv_m11_efa_comm (dwlsmv_m11_efa_rotloop, dwlsmv_m11_efa_rotate_mb) are dropped from memory too, so that
* they are linked afresh; they reload from the library. Returns r(rc) of the definition.
capture program drop tp_defstub_se
program tp_defstub_se, rclass
    tempname fh
    tempfile sf
    file open `fh' using "`sf'", write text replace
    file write `fh' `"mata:"' _n
    file write `fh' `"real scalar dwlsmv_m11_efa_se_mb(string scalar bn, string scalar vn, string scalar canon, string scalar rbn, string scalar lamstem, string scalar phistem, string scalar vrn, string scalar blocks, string scalar infon)"' _n
    file write `fh' `"{"' _n
    file write `fh' `"    external string scalar TP_ST"' _n
    file write `fh' `"    st_local("rot_se_status", TP_ST)"' _n
    file write `fh' `"    st_local("rot_cond", ".")"' _n
    file write `fh' `"    return(1)"' _n
    file write `fh' `"}"' _n
    file write `fh' `"end"' _n
    file close `fh'
    capture mata: mata drop dwlsmv_m11_efa_se_mb()
    capture noisily do "`sf'"
    return scalar rc = _rc
end

capture program drop tp_defstub_comm
program tp_defstub_comm, rclass
    tempname fh
    tempfile sf
    file open `fh' using "`sf'", write text replace
    file write `fh' `"mata:"' _n
    file write `fh' `"real colvector dwlsmv_m11_efa_comm(real rowvector b, string matrix stp, string rowvector fac, string rowvector ind)"' _n
    file write `fh' `"{"' _n
    file write `fh' `"    external real scalar TP_MODE, TP_H1, TP_H12"' _n
    file write `fh' `"    real colvector h"' _n
    file write `fh' `"    real scalar j, s, t"' _n
    file write `fh' `"    h = J(cols(ind), 1, .5)"' _n
    file write `fh' `"    if (TP_H1) {"' _n
    file write `fh' `"        h[selectindex(ind :== "y1")] = 1.2"' _n
    file write `fh' `"    }"' _n
    file write `fh' `"    if (TP_H12) {"' _n
    file write `fh' `"        h[selectindex(ind :== "y12")] = 1.2"' _n
    file write `fh' `"    }"' _n
    file write `fh' `"    if (TP_MODE == 2) {"' _n
    file write `fh' `"        for (j = 1; j <= 6; j++) {"' _n
    file write `fh' `"            s = selectindex((stp[., 1] :== ("y" + strofreal(j))) :& (stp[., 2] :== "F1"))"' _n
    file write `fh' `"            t = selectindex((stp[., 1] :== ("y" + strofreal(j + 6))) :& (stp[., 2] :== "F3"))"' _n
    file write `fh' `"            b[t] = b[s]"' _n
    file write `fh' `"            s = selectindex((stp[., 1] :== ("y" + strofreal(j))) :& (stp[., 2] :== "F2"))"' _n
    file write `fh' `"            t = selectindex((stp[., 1] :== ("y" + strofreal(j + 6))) :& (stp[., 2] :== "F4"))"' _n
    file write `fh' `"            b[t] = b[s]"' _n
    file write `fh' `"        }"' _n
    file write `fh' `"        for (j = 9; j <= 12; j++) {"' _n
    file write `fh' `"            t = selectindex((stp[., 1] :== ("y" + strofreal(j))) :& (stp[., 2] :== "F4"))"' _n
    file write `fh' `"            b[t] = 0"' _n
    file write `fh' `"        }"' _n
    file write `fh' `"    }"' _n
    file write `fh' `"    if (TP_MODE == 1) {"' _n
    file write `fh' `"        for (j = 3; j <= 6; j++) {"' _n
    file write `fh' `"            t = selectindex((stp[., 1] :== ("y" + strofreal(j))) :& (stp[., 2] :== "F2"))"' _n
    file write `fh' `"            b[t] = 0"' _n
    file write `fh' `"        }"' _n
    file write `fh' `"    }"' _n
    file write `fh' `"    return(h)"' _n
    file write `fh' `"}"' _n
    file write `fh' `"end"' _n
    file close `fh'
    foreach f in dwlsmv_m11_efa_comm dwlsmv_m11_efa_rotloop dwlsmv_m11_efa_rotate_mb {
        capture mata: mata drop `f'()
    }
    capture noisily do "`sf'"
    return scalar rc = _rc
end

* ---- check C, one withheld fit: estimation, replay, replay with standardized. Arguments: tag; the expected nose codes; the
* blocks' factors and anchor items, separated by |; then the command. The stub's state is set by the caller -----------------
capture program drop tp_cfit
program tp_cfit
    gettoken tag 0 : 0
    gettoken nose 0 : 0
    gettoken fk 0 : 0
    gettoken an 0 : 0
    local K : word count `nose'
    mata: TP_NV = strtoreal(tokens(st_local("nose")))
    mata: TP_FK = tp_split(st_local("fk"))
    mata: TP_AN = tp_split(st_local("an"))
    tp_run C_`tag' `0'
    local rc = r(rc)
    tp_note "C `tag': the fit completes, rc 0 (rc `rc')" `=(`rc' == 0)'
    if `rc' != 0 {
        exit
    }
    tp_mchk "C `tag': e(rot) nose, by row name, is `nose'" tp_same(tp_rotv("nose"), TP_NV')
    capture confirm matrix e(V)
    tp_note "C `tag': no e(V) (confirm matrix, rc 111)" `=(_rc == 111)'
    local emats : e(matrices)
    tp_note "C `tag': no e(Cns)" `=(`: list posof "Cns" in emats' == 0)'
    tp_note "C `tag': e(properties) is b eigen" `=("`e(properties)'" == "b eigen")'
    tp_note "C `tag': T3 and the fit indices are posted" `=(e(T3) < . & e(rmsea_s) < . & e(cfi_s) < . & e(tli_s) < .)'
    tp_note "C `tag': e(n_efa) is `K' and e(converged) is 1" `=(e(n_efa) == `K' & e(converged) == 1)'
    mata: tp_creason("C `tag' estimation", TPL_C_`tag', TPS_C_`tag', TP_NV, TP_FK, TP_AN, "est")
    tp_rep C_`tag'r dwlsmv
    tp_note "C `tag': the replay completes, rc 0" `=(r(rc) == 0)'
    mata: tp_creason("C `tag' replay", TPL_C_`tag'r, TPS_C_`tag'r, TP_NV, TP_FK, TP_AN, "rep")
    mata: st_local("same", strofreal(tp_prefixok(TPL_C_`tag', TPL_C_`tag'r)))
    tp_note "C `tag': the replay repeats the display of the estimation, without its category counts" `same'
    tp_rep C_`tag's dwlsmv, standardized
    tp_note "C `tag': dwlsmv, standardized is refused with rc 198 exactly (rc `=r(rc)')" `=(r(rc) == 198)'
    mata: tp_creason("C `tag' standardized", TPL_C_`tag's, TPS_C_`tag's, TP_NV, TP_FK, TP_AN, "std")
end

* one rotation failure: tag, mode, H1, H12, the failing block, "bad" (1: the failing block's rot_inadm entry is 1)
capture program drop tp_crot
program tp_crot
    args tag mode h1 h12 fb bad
    mata: TP_MODE = `mode'
    mata: TP_H1 = `h1'
    mata: TP_H12 = `h12'
    capture mata: rmexternal("dwlsmv_rotfail")
    tp_run C_`tag' dwlsmv $TP_MBF
    local rc = r(rc)
    tp_note "C `tag' (mode `mode', H1 `h1', H12 `h12'): rc 3498 exactly (rc `rc')" `=(`rc' == 3498)'
    local ob = cond(`fb' == 1, 2, 1)
    local names = cond(`fb' == 1, "F1 F2", "F3 F4")
    tp_note "C `tag': nothing is posted, e(cmd) is empty" `=("`e(cmd)'" == "")'
    mata: st_local("has", strofreal(findexternal("dwlsmv_rotfail") != NULL))
    tp_note "C `tag': the Mata external dwlsmv_rotfail exists after the failure" `=(`has' == 1)'
    mata: st_local("n1", strofreal(tp_cntline(TPL_C_`tag', st_global("TPM_ROTFAIL_A") + "`fb' (`names') " + st_global("TPM_ROTFAIL_B")) * tp_cntline(TPL_C_`tag', st_global("TPM_ROTFAIL_C"))))
    tp_note "C `tag': the message names block b`fb' and its factors (`names'), once" `=(`n1' == 1)'
    mata: st_local("n2", strofreal(tp_cnt(TPL_C_`tag', "block b`ob'")))
    tp_note "C `tag': the message does not name block b`ob'" `=(`n2' == 0)'
    mata: st_local("n3", strofreal(tp_cntline(TPL_C_`tag', st_global("TPM_UNROT_OK"))))
    mata: st_local("n4", strofreal(tp_cntline(TPL_C_`tag', st_global("TPM_UNROT_BAD"))))
    mata: st_local("n5", strofreal(tp_cnt(TPL_C_`tag', "and is inadmissible")))
    if `bad' {
        tp_note "C `tag': the failing block's rot_inadm entry is 1: the message says the fit is inadmissible, once" `=(`n4' == 1 & `n3' == 0 & `n5' == 1)'
    }
    else {
        tp_note "C `tag': the failing block's rot_inadm entry is 0: the phrase and is inadmissible is absent" `=(`n3' == 1 & `n4' == 0 & `n5' == 0)'
    }
    mata: st_local("n6", strofreal(tp_cntline(TPL_C_`tag', st_global("TPM_NORES"))))
    tp_note "C `tag': the message ends with No results were posted" `=(`n6' == 1)'
end

* ==========================================================================================================================
* A. the four D8 cases through the command
* ==========================================================================================================================
display as text _n "A. mbf mbz mbi mbr: posted e(b), e(V) and the names, against the fixtures"
foreach c in mbf mbz mbi mbr {
    local mdl "(F1 F2 -> y1-y6) (F3 F4 -> y7-y12)"
    local opt ""
    local it2 "y7 y8 y9 y10 y11 y12"
    if "`c'" == "mbi" {
        local mdl "(F1 F2 -> y1-y6) (F3 F4 -> y4 y7-y12)"
        local it2 "y4 y7 y8 y9 y10 y11 y12"
    }
    if "`c'" == "mbz" local opt "cov(F1*F3@0 F1*F4@0 F2*F3@0 F2*F4@0)"
    if "`c'" == "mbr" local opt "cov(e.y2*e.y8)"
    tp_loadcase `c'
    tp_run A`c' dwlsmv `mdl', `opt' efa(F1 F2) efa(F3 F4)
    local rc = r(rc)
    tp_note "A `c': dwlsmv runs with two blocks, rc 0 (rc `rc')" `=(`rc' == 0)'
    if `rc' != 0 {
        continue
    }
    capture confirm matrix e(V)
    local hv = (_rc == 0)
    tp_note "A `c': e(V) is posted (every block's nose is 0)" `hv'
    tp_note "A `c': e(n_efa) is 2" `=(e(n_efa) == 2)'
    tp_note "A `c': e(converged) is 1, e(properties) is b V eigen" `=(e(converged) == 1 & "`e(properties)'" == "b V eigen")'
    tp_note "A `c': e(metric) is unitvariance" `=("`e(metric)'" == "unitvariance")'
    tp_macs 1 "F1 F2" "y1 y2 y3 y4 y5 y6"
    tp_macs 2 "F3 F4" "`it2'"
    if `hv' {
        mata: tp_checkA("`c'")
    }
    if "`c'" == "mbf" {
        estimates store tpA
    }
}

* ==========================================================================================================================
* B. K = 3, mixed m and epsilon, one one-factor block
* ==========================================================================================================================
display as text _n "B. K = 3: m = 2, 1, 3; epsilon .0005, rule, .002; and a top-level epsilon with one block override"
import delimited using "fixtures/data/esem_mb_mbc.csv", clear varnames(1) delimiters(",")
tp_run B1 $TP_FIT3
local rc = r(rc)
tp_note "B fit 1: K = 3 with mixed m and epsilon runs, rc 0 (rc `rc')" `=(`rc' == 0)'
if `rc' == 0 {
    tp_note "B fit 1: e(n_efa) is 3" `=(e(n_efa) == 3)'
    tp_macs 1 "F1 F2" "y1 y2 y3 y4 y5 y6"
    tp_macs 2 "F3" "y7 y8 y9 y10 y11 y12"
    tp_macs 3 "F5 F6 F7" "y13 y14 y15 y16 y17 y18 y19 y20 y21"
    mata: tp_rotstruct("B fit 1", 3)
    mata: tp_condrows("B fit 1")
    mata: tp_blockcheck("B fit 1", (.0005, .01, .002))
    mata: tp_names("B fit 1", ("F1", "F2", "F3", "F5", "F6", "F7"))
    capture confirm matrix e(V)
    tp_note "B fit 1: e(V) is posted" `=(_rc == 0)'
    tempname R1
    matrix `R1' = e(crit)
    local ea = `R1'[1, 1]
    local ec = `R1'[3, 1]
    tp_mchk "B fit 1: each rotated block's heading is followed by its own epsilon (`ea', `ec'), once" tp_fcnt(TPL_B1, "Block b1 (F1 F2) Rotation: geomin, oblique (epsilon = `ea', ") == 1 & tp_fcnt(TPL_B1, "Block b3 (F5 F6 F7) Rotation: geomin, oblique (epsilon = `ec', ") == 1
    tp_mchk "B fit 1: the one-factor block's heading says so, with no settings" tp_cntline(TPL_B1, "Block b2 (F3): one factor, no rotation") == 1 & tp_cnt(TPL_B1, "geomin, oblique") == 2
    tp_mchk "B fit 1: no correlation table for the one-factor block" tp_cnt(TPL_B1, "Factor correlations, block b2") == 0 & tp_cnt(TPL_B1, "Factor correlations, block b3") == 1
    tp_mchk "B fit 1: the one-factor block has no minima or tie sentence of its own" tp_cnt(TPL_B1, "Block b2: the rotation found") == 0 & tp_cnt(TPL_B1, "Block b2: factors") == 0
    tp_mchk "B fit 1: the joint-cond line is printed once" tp_cnt(TPL_B1, st_global("TPM_JOINT")) == 1
}
display as text _n "B2. the same blocks with a top-level epsilon(.003) and one block override (b1 only)"
tp_run B2 dwlsmv $TP_M3, efa(F1 F2, epsilon(.0005)) efa(F3) efa(F5 F6 F7) epsilon(.003)
local rc = r(rc)
tp_note "B fit 2: top-level epsilon with a block override runs, rc 0 (rc `rc')" `=(`rc' == 0)'
if `rc' == 0 {
    mata: tp_blockcheck("B fit 2", (.0005, .003, .003))
    tempname R2
    matrix `R2' = e(crit)
    local ea = `R2'[1, 1]
    local ec = `R2'[3, 1]
    tp_mchk "B fit 2: each rotated block's heading is followed by its own epsilon (`ea', `ec'), once" tp_fcnt(TPL_B2, "Block b1 (F1 F2) Rotation: geomin, oblique (epsilon = `ea', ") == 1 & tp_fcnt(TPL_B2, "Block b3 (F5 F6 F7) Rotation: geomin, oblique (epsilon = `ec', ") == 1
    tp_mchk "B fit 2: the one-factor block's heading says so, with no settings" tp_cntline(TPL_B2, "Block b2 (F3): one factor, no rotation") == 1 & tp_cnt(TPL_B2, "geomin, oblique") == 2
    tp_mchk "B fit 2: no correlation table for the one-factor block" tp_cnt(TPL_B2, "Factor correlations, block b2") == 0 & tp_cnt(TPL_B2, "Factor correlations, block b3") == 1
}

* ==========================================================================================================================
* D. replay: estimation display, replay, replay after estimates save / clear / use
* ==========================================================================================================================
display as text _n "D. replay of the mbf fit and of the K = 3 fit, five option sets each"
capture program drop tp_dcase
program tp_dcase
    gettoken which 0 : 0
    gettoken tag 0 : 0
    gettoken mode 0 : 0
    local opts `0'
    local fit "${TP_FIT`which'}"
    local mk1 = cond("`mode'" != "std", "block b2", cond(`which' == 1, "Rotation per block", "Rotation, block b3"))
    if "`mode'" == "std" {
        local mk2 = cond(`which' == 1, "Loadings on F4", "Loadings on F7")
    }
    else {
        local mk2 = cond(`which' == 1, "Rotated loadings, block b2", "Rotated loadings, block b3")
    }
    tp_run `tag'e `fit' `opts'
    local rce = r(rc)
    tp_note "D `tag' (`opts'): the estimation runs, rc 0 (rc `rce')" `=(`rce' == 0)'
    if `rce' != 0 {
        exit
    }
    tp_rep `tag'r dwlsmv, `opts'
    local rcr = r(rc)
    tp_note "D `tag' (`opts'): the replay runs, rc 0 (rc `rcr')" `=(`rcr' == 0)'
    tempfile esf0
    local esf "`esf0'.ster"
    quietly estimates save "`esf'", replace
    ereturn clear
    quietly estimates use "`esf'"
    tp_note "D `tag': estimates use restored a dwlsmv fit" `=("`e(cmd)'" == "dwlsmv")'
    tp_rep `tag'u dwlsmv, `opts'
    local rcu = r(rc)
    tp_note "D `tag' (`opts'): the replay after estimates use runs, rc 0 (rc `rcu')" `=(`rcu' == 0)'
    capture erase "`esf'"
    if `rcr' == 0 & `rcu' == 0 {
        mata: tp_dcmp("D `tag' (`opts')", TPL_`tag'e, TPL_`tag'r, TPL_`tag'u, "`mk1'", "`mk2'")
    }
end
tp_loadcase mbf
tp_dcase 1 D1a plain
tp_dcase 1 D1b plain se ci
tp_dcase 1 D1c plain thresholds
tp_dcase 1 D1d std standardized
tp_dcase 1 D1e std standardized level(90)
import delimited using "fixtures/data/esem_mb_mbc.csv", clear varnames(1) delimiters(",")
tp_dcase 3 D3a plain
tp_dcase 3 D3b plain se ci
tp_dcase 3 D3c plain thresholds
tp_dcase 3 D3d std standardized
tp_dcase 3 D3e std standardized level(90)

* ==========================================================================================================================
* E. standardized
* ==========================================================================================================================
display as text _n "E. standardized: estimates against the test's own map, J V J' against finite differences, block rows exact"
foreach c in mbf mbi mbr mbg {
    local mdl "(F1 F2 -> y1-y6) (F3 F4 -> y7-y12)"
    local opt ""
    local gn ""
    if "`c'" == "mbi" local mdl "(F1 F2 -> y1-y6) (F3 F4 -> y4 y7-y12)"
    if "`c'" == "mbr" local opt "cov(e.y2*e.y8)"
    if "`c'" == "mbg" {
        local mdl "(F1 F2 -> y1-y6) (G -> y7-y9) (F3 F4 -> y10-y15) (G <- F1 F2 F3 F4)"
        local opt "metric(unitvariance)"
        local gn "G"
    }
    tp_loadcase `c'
    tp_run E`c' dwlsmv `mdl', `opt' efa(F1 F2) efa(F3 F4)
    local rc = r(rc)
    tp_note "E `c': dwlsmv runs with two blocks, rc 0 (rc `rc')" `=(`rc' == 0)'
    if `rc' != 0 {
        continue
    }
    capture confirm matrix e(V)
    local hv = (_rc == 0)
    tp_note "E `c': e(V) is posted" `hv'
    if !`hv' {
        continue
    }
    capture noisily mata: dwlsmv_m11_std("tp_bs", "tp_Vs", "tp_Cs")
    local rc2 = _rc
    tp_note "E `c': dwlsmv_m11_std runs on the posted results, rc 0 (rc `rc2')" `=(`rc2' == 0)'
    if `rc2' == 0 {
        mata: tp_stdcheck("E `c'", "`gn'")
    }
    * the displayed standardized table: a section for every block factor, no Covariates section (a block-1 reader prints the
    * second block's loadings as covariates)
    tp_rep Es`c' dwlsmv, standardized
    local rc3 = r(rc)
    tp_note "E `c': dwlsmv, standardized (replay) runs, rc 0 (rc `rc3')" `=(`rc3' == 0)'
    if `rc3' == 0 {
        mata: st_local("hdr", strofreal(tp_cnt(TPL_Es`c', st_global("TPM_STDHDR"))))
        tp_note "E `c': the standardized header line is printed once" `=(`hdr' == 1)'
        foreach f in F1 F2 F3 F4 {
            mata: st_local("nf", strofreal(tp_cnt(TPL_Es`c', "Loadings on `f'")))
            tp_note "E `c': the standardized table has the section [Loadings on `f']" `=(`nf' >= 1)'
        }
        mata: st_local("ncov", strofreal(tp_cnt(TPL_Es`c', "Covariates")))
        tp_note "E `c': the standardized table has no Covariates section" `=(`ncov' == 0)'
        * D15a review: the sections follow e(efa_b<k>)'s order, b1's factors first
        forvalues j = 1/4 {
            mata: st_local("p`j'", strofreal(tp_first(TPL_Es`c', "Loadings on F`j'")))
        }
        tp_note "E `c': the sections of F1, F2, F3, F4 come in that order" `=(`p1' > 0 & `p1' < `p2' & `p2' < `p3' & `p3' < `p4')'
    }
}

* ==========================================================================================================================
* F. difftest on a two-block fit
* ==========================================================================================================================
display as text _n "F. difftest refuses a stored two-block fit"
capture estimates restore tpA
local hrs = (_rc == 0)
tp_note "F: the stored mbf two-block fit tpA is restored" `=(`hrs' == 1 & "`e(cmd)'" == "dwlsmv" & e(n_efa) == 2)'
if `hrs' {
    tp_rep Fdt difftest tpA
    local rc = r(rc)
    tp_note "F difftest on a stored two-block fit: rc 3498 exactly (rc `rc')" `=(`rc' == 3498)'
    mata: st_local("nn", strofreal(tp_cnt(TPL_Fdt, "efa(F1 F2) efa(F3 F4)")))
    tp_note "F difftest names both blocks, efa(F1 F2) efa(F3 F4)" `=(`nn' >= 1)'
    mata: st_local("nn2", strofreal(tp_cnt(TPL_Fdt, "tpA is an EFA fit")))
    tp_note "F difftest says that tpA is an EFA fit" `=(`nn2' == 1)'
}

* ==========================================================================================================================
* H. the display review's other rules (owner, 2026-12-19): the shared rotation line, the one-factor block, the minima note of
*    each affected block (standardized included, K = 1 too), the tie note of a block
* ==========================================================================================================================
display as text _n "H. shared rotation line, multiple minima per block, tie note per block"
capture program drop tp_setmin
program tp_setmin, eclass
    * minima, atbest and gap of the rows in `0', by name (no fixture has two minima, so they are posted by hand)
    tempname R
    matrix `R' = e(rot)
    foreach k of local 0 {
        matrix `R'[rownumb(`R', "b`k'"), colnumb(`R', "minima")] = `k' + 1
        matrix `R'[rownumb(`R', "b`k'"), colnumb(`R', "atbest")] = 20 + `k'
        matrix `R'[rownumb(`R', "b`k'"), colnumb(`R', "gap")] = .001 * `k'
    }
    ereturn matrix rot = `R'
end
tp_loadcase mbf
tp_run H1 dwlsmv $TP_MBF
tp_note "H the equal-settings fit runs, rc 0" `=(r(rc) == 0)'
local w "geomin, oblique (epsilon = .0001, 30 starts, 30 converged)"
tp_mchk "H equal settings: one shared rotation line, and no other" tp_cntline(TPL_H1, "Rotation per block: `w'") == 1 & tp_cnt(TPL_H1, "geomin, oblique") == 1
tp_mchk "H each block has its heading with its factors, once" tp_cntline(TPL_H1, "Block b1 (F1 F2)") == 1 & tp_cntline(TPL_H1, "Block b2 (F3 F4)") == 1
tp_mchk "H one minimum in every block: no minima note" tp_cnt(TPL_H1, "distinct minima") == 0
tp_mchk "H no line is wider than 80 columns" max(strlen(TPL_H1)) <= 80
* D15a review, 2026-12-20: each block's printed matrices against the stored results (a reader left on block 1)
tp_rep H1se dwlsmv, se
tp_note "H the replay with se runs, rc 0" `=(r(rc) == 0)'
mata: tp_ok("H non-vacuity: the two blocks' correlations differ as printed", strofreal(st_matrix("e(Phi_b1)")[2, 1], "%9.3f") != strofreal(st_matrix("e(Phi_b2)")[2, 1], "%9.3f"))
mata: tp_blocktables("H tables", TPL_H1, TPL_H1se, 1)
mata: tp_blocktables("H tables", TPL_H1, TPL_H1se, 2)
* D15a review: equal epsilon and starts but unequal converged starts (posted by hand): one line per block
capture program drop tp_setconv
program tp_setconv, eclass
    args k n
    tempname R
    matrix `R' = e(rot)
    matrix `R'[rownumb(`R', "b`k'"), colnumb(`R', "converged")] = `n'
    ereturn matrix rot = `R'
end
tp_setconv 2 29
local w29 "geomin, oblique (epsilon = .0001, 30 starts, 29 converged)"
foreach o in "" standardized {
    tp_rep H6`o' dwlsmv, `o'
    tp_note "H unequal converged starts [`o']: the replay runs, rc 0" `=(r(rc) == 0)'
    tp_mchk "H unequal converged starts [`o']: no shared line, one line per block with its own count" tp_cnt(TPL_H6`o', "Rotation per block") == 0 & tp_cnt(TPL_H6`o', "`w'") == 1 & tp_cnt(TPL_H6`o', "`w29'") == 1
}
foreach set in "1" "2" "1 2" {
    local t = subinstr("`set'", " ", "", .)
    quietly dwlsmv $TP_MBF
    tp_setmin `set'
    foreach o in "" standardized {
        tp_rep H2`t'`o' dwlsmv, `o'
        tp_note "H minima in block(s) `set' [`o']: the replay runs, rc 0" `=(r(rc) == 0)'
        foreach k in 1 2 {
            local want : list posof "`k'" in set
            local want = (`want' > 0)
            local g = cond(`k' == 1, "1.00e-03", "2.00e-03")
            tp_mchk "H minima in block(s) `set' [`o']: the note for b`k' is printed `want' time(s)" tp_fcnt(TPL_H2`t'`o', "Block b`k': the rotation found `=`k'+1' distinct minima; `=20+`k'' of the converged starts reached the reported one (criterion gap to the next `g').") == `want'
        }
        tp_mchk "H minima in block(s) `set' [`o']: the conditional-on-minima sentence, once" tp_fcnt(TPL_H2`t'`o', "Standard errors are conditional on the reported minima and differ between minima.") == 1
    }
}
quietly dwlsmv (F1 F2 -> y1-y6), efa(F1 F2)
tp_setmin 1
foreach o in "" standardized {
    tp_rep H3`o' dwlsmv, `o'
    tp_note "H K = 1, two minima [`o']: the replay runs, rc 0" `=(r(rc) == 0)'
    tp_mchk "H K = 1, two minima [`o']: the note, without a block, once" tp_fcnt(TPL_H3`o', "The rotation found 2 distinct minima; 21 of the converged starts reached the reported one (criterion gap to the next 1.00e-03). Standard errors are conditional on the reported minimum and differ between minima.") == 1
    tp_mchk "H K = 1 [`o']: no block is named" tp_cnt(TPL_H3`o', "Block b") == 0 & tp_cnt(TPL_H3`o', "Blocks:") == 0
}
* a one-factor block beside one rotated block, and its place in the standardized output
tp_run H4 dwlsmv (F1 F2 -> y1-y6) (F3 -> y7-y9) (G -> y10-y12), efa(F1 F2) efa(F3)
tp_note "H one-factor block and an outside factor: rc 0" `=(r(rc) == 0)'
tp_note "H with an outside factor e(metric) is the user's (marker)" `=("`e(metric)'" == "marker")'
* D15a review: the outside factor's marker is a constraint row of e(Cns) at K = 2 and is shown as constrained
capture matrix tp_H4C = e(Cns)
tp_note "H outside marker: e(Cns) is posted (rc `=_rc')" `=(_rc == 0)'
capture matrix drop tp_H4C
local emats : e(matrices)
tp_note "H outside marker: Cns is in e(matrices)" `=(`: list posof "Cns" in emats' > 0)'
tp_note "H outside marker: y10:G is 1" `=(_b[y10:G] == 1)'
tp_mchk "H outside marker: one parameter is shown as (constrained)" tp_cnt(TPL_H4, "(constrained)") == 1
tp_mchk "H one-factor block: its heading, no settings, no correlation table, the title Loadings" tp_cntline(TPL_H4, "Block b2 (F3): one factor, no rotation") == 1 & tp_cnt(TPL_H4, "geomin, oblique") == 1 & tp_cnt(TPL_H4, "Factor correlations, block b2") == 0 & tp_cntline(TPL_H4, "Loadings, block b2") == 1
tp_rep H4s dwlsmv, standardized
tp_mchk "H standardized lists the blocks and their factors" tp_cntline(TPL_H4s, "Blocks: b1 (F1 F2), b2 (F3; one factor, no rotation)") == 1
tp_mchk "H standardized gives the rotated block's settings only" tp_cnt(TPL_H4s, "Rotation, block b1: `w'") == 1 & tp_cnt(TPL_H4s, "geomin, oblique") == 1
* the tie note: block 2 holds the exact-tie data (efatie_T, key 2), block 1 has no tie
tempfile tie
quietly import delimited using "fixtures/data/efatie_T.csv", clear varnames(1) delimiters(",")
rename y* t*
generate long id = _n
quietly save "`tie'"
tp_loadcase mbf
generate long id = _n
quietly merge 1:1 id using "`tie'", nogenerate
tp_run H5 dwlsmv (F1 F2 -> y1-y6) (F3 F4 -> t1-t8), efa(F1 F2) efa(F3 F4)
tp_note "H the tie fit runs, rc 0" `=(r(rc) == 0)'
tp_mchk "H the tie note names block b2 and its factors, once, and no other block" tp_cntline(TPL_H5, "Block b2: factors F3 and F4 tie on the statistic that orders the factors.") == 1 & tp_cnt(TPL_H5, " tie on the statistic") == 1
tp_loadcase mbf

* ==========================================================================================================================
* C. failure statuses through stubs (last: the stubs shadow library functions)
* ==========================================================================================================================
display as text _n "C. se_mb statuses 2 0, 0 2, 6 0, 0 6, 1 1, 3 3 and the undefined 0 4 (a stub of dwlsmv_m11_efa_se_mb)"
tp_loadcase mbf
tp_defstub_se
tp_note "C 0: the se_mb stub was defined over the library function" `=(r(rc) == 0)'
local M2 dwlsmv $TP_MBF
local M1 dwlsmv (F1 F2 -> y1-y6), efa(F1 F2)
local M0 dwlsmv (F1 F2 -> y1-y6) (F3 -> y7-y9) (G -> y10-y12), efa(F1 F2) efa(F3)
* status of se_mb -> code in e(rot): 1 -> 3 rank, 2 -> 4 critical, 3 -> 5 acov, 6 -> 6 chart
foreach z in "20|4 0" "02|0 4" "60|6 0" "06|0 6" "62|6 4" "26|4 6" "22|4 4" "66|6 6" "11|3 3" "33|5 5" {
    gettoken a nz : z, parse("|")
    gettoken bar nz : nz, parse("|")
    mata: TP_ST = substr("`a'", 1, 1) + " " + substr("`a'", 2, 1)
    tp_cfit s`a' "`nz'" "F1 F2|F3 F4" "y1 y2|y7 y8" `M2'
}
* K = 1: the same rules without a block name
foreach z in "1 3" "2 4" "3 5" "6 6" {
    gettoken a nz : z
    mata: TP_ST = "`a'"
    tp_cfit k`a' "`=strtrim("`nz'")'" "F1 F2" "y1 y2" `M1'
}
* a one-factor block's singular anchor
mata: TP_ST = "0 6"
tp_cfit o06 "0 6" "F1 F2|F3" "y1 y2|y7" `M0'
mata: TP_ST = "0 4"
tp_run C_s04 dwlsmv $TP_MBF
local rc = r(rc)
tp_note "C s04 (undefined status 4 for block b2): internal error, rc 3498 exactly (rc `rc')" `=(`rc' == 3498)'
mata: st_local("n1", strofreal(tp_cnt(TPL_C_s04, st_global("TPM_INTERNAL"))))
tp_note "C s04: the message names status 4 and block b2" `=(`n1' == 1)'
tp_note "C s04: nothing is posted, e(cmd) is empty" `=("`e(cmd)'" == "")'
capture noisily mata: mata drop dwlsmv_m11_efa_se_mb()
mata: mata mlib index

display as text _n "C. inadmissibility through a stub of dwlsmv_m11_efa_comm (y1, y12 communality 1.2, the rest .5)"
tp_defstub_comm
tp_note "C 0: the comm stub was defined over the library function" `=(r(rc) == 0)'
mata: TP_MODE = 0
foreach z in "1 0 2 0" "0 1 0 2" "1 1 2 2" {
    tokenize `z'
    mata: TP_H1 = `1'
    mata: TP_H12 = `2'
    tp_cfit i`1'`2' "`3' `4'" "F1 F2|F3 F4" "y1 y2|y7 y8" `M2'
}
mata: TP_H1 = 1
mata: TP_H12 = 0
tp_cfit ki "2" "F1 F2" "y1 y2" `M1'
* D15a review: several minima and no e(V): the note is printed, the sentence about standard errors is not
mata: TP_H1 = 1
quietly dwlsmv $TP_MBF
tp_setmin 1
tp_rep C_imin dwlsmv
tp_note "C minima without e(V): the replay runs, rc 0, and no e(V) is posted" `=(r(rc) == 0 & "`e(properties)'" == "b eigen")'
tp_mchk "C minima without e(V): the note for b1 is printed once" tp_fcnt(TPL_C_imin, "Block b1: the rotation found 2 distinct minima;") == 1
tp_mchk "C minima without e(V): no sentence on standard errors conditional on a minimum" tp_fcnt(TPL_C_imin, "Standard errors are conditional on") == 0

display as text _n "G. the outside parameters of the two-block display, with e(V) (check A's mbf fit) and without (C i10)"
mata: tp_outcheck("G with e(V)", TPL_Ambf, 1)
mata: tp_outcheck("G without e(V)", TPL_C_i10, 0)

display as text _n "C. rotation failure in block 1 only, in block 2 only, with rot_inadm 1, 1 0, 0 1 (rot1: y3-y6 on F2 set to 0; rot2: block 1's loadings copied to block 2, then y9-y12 on F4 set to 0)"
tp_crot r1 1 0 0 1 0
tp_crot r1h 1 1 0 1 1
tp_crot r2 2 0 0 2 0
tp_crot r2a 2 1 0 2 0
tp_crot r2b 2 0 1 2 1
* D15a review: the message states the starts the user asked for
mata: TP_MODE = 2
mata: TP_H1 = 0
mata: TP_H12 = 0
tp_run C_rs dwlsmv $TP_MBF rstarts(7)
tp_note "C rstarts(7), rotation failure: rc 3498 exactly" `=(r(rc) == 3498)'
tp_mchk "C rstarts(7), rotation failure: the message says 7 starts" tp_cntline(TPL_C_rs, "from any of its 7 starts.") == 1
mata: TP_MODE = 0
mata: TP_H1 = 0
mata: TP_H12 = 0

* ---- clean up: drop the stub and the dropped callers' stale copies, restore the library ---------------------------------
capture noisily mata: mata drop dwlsmv_m11_efa_comm()
capture mata: mata drop dwlsmv_m11_efa_rotloop()
capture mata: mata drop dwlsmv_m11_efa_rotate_mb()
mata: mata mlib index
capture estimates drop tpA

mata: st_local("tpn", strofreal(TP_N))
mata: st_local("tpf", strofreal(TP_NF))
adopath - "`here'/src/ado"
adopath - "`here'/build"
display as text _n "test_esem_mb_post: `tpn' checks, `tpf' failures"
if `tpf' > 0 {
    display as error "test_esem_mb_post: `tpf' check(s) FAILED"
    exit 9
}
display as text "test_esem_mb_post: all checks passed"
