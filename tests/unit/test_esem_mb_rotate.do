*! Extended 2026-12-20 (D15a, coverage of surviving mutants M06-M09): check 9, the key 5 data each block is given by
*! the block loop, recorded by a stub of dwlsmv_geomin(). 175 of 175 on StataMP 18.
*! Executed under StataMP 18 on 2026-12-18 and it passes, 159 of 159 (release D, session D11a; drafted
*! by a read-only agent, installed and run by the main session). Nothing broke on the first run; the
*! main session changed two lines before it: check 5 compares the rotated sigma with the echelon sigma
*! from the same assembler (the bound covers the rotation's rounding only), and check 6e flags
*! minima > 1, not atbest > 1 (atbest equals the number of starts in almost every fit). A production
*! mutant (the rotated cross covariances left without M_k) fails 10 checks by assertion.
*! Check 8 (key 5 across blocks on a constructed exact tie, both declared orders of the earlier block;
*! owner's request, 2026-12-18) was written by the main session and passes with the file, 171 of 171.
*! Mutants of dwlsmv_m11_efa_key5rows(), each killed by assertion: the earlier block read in reverse
*! (8a, 8b fail), a later block read (8d), the earlier blocks read before the factors in no block (8a,
*! 8b, 8c). 8f is the select() 0 x 0 case the K = 1 gate found: the call runs under capture at the
*! Stata level, so the original bug (outf a rowvector) fails 8f's two checks on rc 3202 and the file
*! runs to its end (kill mode, not an error stop).
*!
*! Release D, D11a: the rotation loop over several efa() blocks, dwlsmv_m11_efa_rotate_mb() (src/mata/
*! dwlsmv_m11_efa_rotate.mata), at the Mata level (through dwlsmv.ado: test_esem_mb_post.do). The fit route is
*! the seam test's (tests/unit/test_esem_mb_seam.do): a HAND echelon text -> dwls_sample_stats /
*! dwls_identify / dwls_fit / dwls_inference, then bn = every table row with dwlsmv_m11_stripe()'s stripe
*! (as tests/unit/test_esem_rotate.do's tr_fit does), then the rotation.
*!
*! Checks (numbers as in the brief):
*!   1  K = 1 through the multi-block entry point: C5 case esem_i (efa(F1 F2), outside G, paths G <- F1 F2),
*!      dwlsmv_m11_efa_rotate_mb(bn, canon, "F1 F2", "", "", ...) equals dwlsmv_m11_efa_rotate() bit for
*!      bit: newbn values and stripe, Lambda, Phi (values and stripes), info against the rot_* locals.
*!      LIMIT: dwlsmv_m11_efa_rotate() now runs the same loop, so this compares two wrappers; the
*!      bit-identity of 0.9.0 results is test_esem_rotate.do (its release A oracle, check 2) and the
*!      single-block suite, which must pass unchanged.
*!   2  the four exogenous D8 cases mbf mbz mbi mbr (blocks "F1 F2 | F3 F4", eps .0001 as the fixtures):
*!      rotated loadings, each block's Phi, the cross-block covariances and rescov against lavaan (tier 2)
*!      and Mplus (tier 3), by key, each block aligned up to column sign and permutation by the
*!      exhaustive search over m! 2^m signed permutations on the block's loadings (from agreement, as
*!      test_esem_standardized.do's D; the fixtures are already in dwlsmv's canonical order, so whether the
*!      alignment is the identity is PRINTED). No tier-1 rotated reference exists (fixtures/expected holds
*!      lavaan_esem_mb*.csv and mplus_esem_mb*.csv only; the population fixtures are bias checks, not
*!      equality targets). Cells with no reference row (a loading fixed 0 outside the block, a cross
*!      covariance fixed 0 in mbz) are not compared (both sides zero by construction); for mbz the
*!      rotated cross covariances are asserted exactly 0 instead.
*!   3  joint against per-block (derivation Result ES-MBS): a test-only joint oblique GPA over
*!      T = blockdiag(T1, T2), criterion Q1 + Q2, gradient restricted to the block-diagonal entries, one
*!      shared Armijo step size, columns normalised; started from pairs (start i of block 1, start j of
*!      block 2) of the pinned grid with i != j, plus every pair of the single-block good starts.
*!   4  block-order invariance (G-key): mbf, mbi, mbr fitted from hand texts in the two block orders.
*!   5  anchored-CFA oracle (mbf, mbr) through the public ado; and the model-implied correlation matrix
*!      rebuilt from the ROTATED results equals the echelon fit's (all four cases, and the m = 1 case).
*!   6  loop mechanics: (a) per-block eps; (b) an m = 1 block; (c) error paths, rc 3498 exactly; (d)
*!      determinism; (e) per-block notes, printed.
*!   7  timing, printed, never asserted.
*!
*! TOLERANCES, fixed before any run. Nothing was chosen after seeing a result of this file. A factor
*! called "headroom" is a multiple of a bound derived from the terms' precision, stated here.
*!   1  exact (==), missing equal to missing; strings exact.
*!   2  rotated estimates against lavaan: 1e-5 abs + 1e-4 rel (spec 7.2 theta-hat row, as C4); against
*!      Mplus 1e-4 abs + 1e-3 rel (spec 7.2, rotated estimates at tier 3; the spec records that row as
*!      adopted after a measured 2.0e-4, not chosen here). eps from the fixtures: asserted equal to
*!      1e-4 to 1e-15 (a decimal parsed twice).
*!   3  best joint Q against info(1,5) + info(2,5): the production's own same-minimum tolerance,
*!      1e-8 + 1e-6 Q (spec Module 12; two stalls of one basin are one minimum by that rule). The joint
*!      GPA and the production GPA stop where no Armijo step passes, ||Gp||_F < 1e-5 (production's gtol,
*!      restated); a Q difference below that rule is not distinguishable by the rule itself.
*!      Non-vacuity of the start: an eligible joint start has initial Q - final Q > 100 (1e-8 + 1e-6 Qf),
*!      100 times the same tolerance (a floor, not a derived value); only eligible starts count.
*!      Loadings after dwlsmv_geomin_post(): the max abs difference of the joint's and the loop's block
*!      Lambda must not exceed 2 x B, B a FIRST-ORDER bound from the data of the two solutions:
*!         ||dT||_F <= (||Gp(A,T_loop)||_F + s_other) / lambda_min,
*!         ||dL||_F <= ||dA||_F ||T^-1||_F + ||L||_F ||T^-1||_F ||dT||_F,
*!      lambda_min the smallest eigenvalue of the tangent Hessian of the block's criterion at the loop's
*!      T (central differences of the projected gradient in tangent coordinates, h = 1e-5), s_other the
*!      other solution's stall gradient norm (the joint's final, which bounds each block's). The factor 2
*!      is headroom for the neglected second order. lambda_min <= 0 FAILS (not a minimum). As a
*!      non-vacuity cap, B must be below 1e-3 (chosen before running; NOT derived: a looser bound cannot
*!      tell a wrong basin, which differs by order 0.1, from noise).
*!   4  sigma-hat of the two orders: 10 x 1e-11 x (1 + max|theta|) x ||Delta||_F (dwls_fit's polish stops at
*!      a step of 1e-11, spec Module 7 / dwls_fit.mata; 10 = headroom; reading the 1e-11 as relative to
*!      (1 + |theta|) is an assumption); T3 1e-8 relative (the mreldif 1e-8 precedent of
*!      test_esem_rotate.do check 2: same estimator, two code paths to one optimum); df exact. Rotated
*!      loadings, Phi and cross covariances: 2 x the first-order bound of check 3 with the measured
*!      differences of the two fits' unrotated blocks as dA and the other run's gradient at this run's T
*!      (Phi: 2 sqrt(m) dT per entry; Psi_kl: (dT_k sqrt(m_l) + sqrt(m_k) dT_l) ||Psi_E||_F + dPsi
*!      sqrt(m_k m_l), dPsi the measured max difference of the unrotated cross covariances).
*!   5  CFA oracle: T3, rmsea, cfi, tli 1e-8 x (1 + |value|) (the same precedent), df exact. Echelon
*!      sigma from dwls_model against the assembler: 1e-12 (about 20 terms of size <= 1, each at 2.2e-16,
*!      times 100 headroom). Rotated sigma against the echelon's: 100 epsilon(1) max(1, cond Phi_k),
*!      since Lambda = A M^-1 and Phi = M M' each carry cond(M) epsilon and the sigma product carries
*!      cond(M)^2 = cond(Phi_k); 100 = headroom for the roundings of luinv and the sums.
*!      Non-vacuity: the rotation moved the loadings by more than 1e-3 and (not mbz) the cross covariances
*!      by more than 1e-3 (a floor chosen before running; an echelon chart and geomin's differ by
*!      construction).
*!   6  eps 1e-15 absolute; m = 1 loadings exact against A with the sign rule; Q of the m = 1 block
*!      against an independent product form 1e-12 relative (exp/ln against a product, a few ulps per row).
*!
*! INDEPENDENCE LIMITS. Check 3's joint code has its own Q (product form), gradient (chain rule written
*! out, block-diagonal mask), GPA loop and unit() normalisation, but SHARES with production
*! dwlsmv_geomin_start() (the pinned grid), dwlsmv_geomin_gpa() (only to find the single-block good
*! starts), dwlsmv_geomin_post() (sign and order) and luinv(). Key 5 is not exercised by the joint
*! (use5 = 0 in its post step): it acts only under an exact tie of keys 1-4 (spec ES6). Check 2's
*! alignment is chosen from agreement. The Hessian bound is first order.
*!
*! The command is distributed, so this builds build/ldwlsmv.mlib from src/mata first (as the seam test).
*! Both adopath entries are removed at the end.
*!
*! Helper code copied with attribution: tz_ys, tz_indl, tz_split, tz_blk, tz_pair from
*! tests/unit/test_esem_mb_seam.do (renamed tm_*); tr_same, tr_samestr, tr_pos, tr_col, tr_sigma's reading of
*! the stripe, tr_fit's route from tests/unit/test_esem_rotate.do; the permutation loop from
*! dwlsmv_geomin_colorder().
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
capture noisily do "tests/dwlsmv_assert.mata"
if _rc {
    display as error "test_esem_mb_rotate: tests/dwlsmv_assert.mata failed to load"
    exit 9
}

mata: TM_N = 0
mata: TM_NF = 0
mata: TM_SIG = J(0, 1, .)
mata: TM_SM = J(0, 0, .)
mata: TM_FI = J(1, 5, .)
mata: TM_DN = .
mata: TM_TH = .
mata: TM_canon = ""

* ---- reference fixtures, read before any data replace them (stringcols, comma, strtoreal) -----------
import delimited using "fixtures/expected/lavaan_esem_mb.csv", ///
    clear varnames(1) delimiters(",") stringcols(_all)
mata: TM_LC = st_sdata(., "case")
mata: TM_LQ = st_sdata(., "quantity")
mata: TM_LL = st_sdata(., "label")
mata: TM_LV = strtoreal(st_sdata(., "value"))
import delimited using "fixtures/expected/mplus_esem_mb.csv", ///
    clear varnames(1) delimiters(",") stringcols(_all)
mata: TM_XC = st_sdata(., "case")
mata: TM_XQ = st_sdata(., "quantity")
mata: TM_XL = st_sdata(., "label")
mata: TM_XV = strtoreal(st_sdata(., "value"))

mata:

// ---- the assertion counter ----------------------------------------------------------------------
void tm_ok(string scalar lbl, real scalar cond)
{
    external real scalar TM_N, TM_NF

    TM_N = TM_N + 1
    // a missing cond is a failure (a missing is non-zero in Mata)
    if (!missing(cond) & cond != 0) {
        printf("{txt}  %s: ok\n", lbl)
    }
    else {
        printf("{err}  %s: FAILED\n", lbl)
        TM_NF = TM_NF + 1
    }
}

// ---- copies (tr_same, tr_samestr, tr_pos, tr_col of test_esem_rotate.do) --------------------------
real scalar tm_same(real matrix x, real matrix y)
{
    if (rows(x) != rows(y) | cols(x) != cols(y)) {
        return(0)
    }
    if (rows(x) == 0 | cols(x) == 0) {
        return(1)
    }
    return(all((x :== y) :| ((x :>= .) :& (y :>= .))))
}

real scalar tm_samestr(string matrix x, string matrix y)
{
    if (rows(x) != rows(y) | cols(x) != cols(y)) {
        return(0)
    }
    return(all(x :== y))
}

real scalar tm_pos(string rowvector v, string scalar x)
{
    real rowvector k

    k = selectindex(v :== x)
    if (length(k) == 0) {
        return(0)
    }
    return(k[1])
}

real scalar tm_col(string matrix stp, string scalar eq, string scalar nm)
{
    real colvector k

    k = selectindex((stp[., 1] :== eq) :& (stp[., 2] :== nm))
    if (rows(k) != 1) {
        return(0)
    }
    return(k)
}

// ---- hand echelon texts (copies of test_esem_mb_seam.do's tz_* helpers) -----------------------------
string rowvector tm_ys(real scalar a, real scalar b)
{
    string rowvector r
    real scalar j

    r = J(1, 0, "")
    for (j = a; j <= b; j++) {
        r = r, ("y" + strofreal(j))
    }
    return(r)
}

string scalar tm_indl(real scalar n)
{
    return("ind " + invtokens(tm_ys(1, n)))
}

string rowvector tm_split(string scalar s)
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

string rowvector tm_blk(string rowvector fac, string rowvector items)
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

string rowvector tm_pair(string rowvector fa, string rowvector fd, string scalar st)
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

// the echelon text, ";"-joined. c: mbf mbz mbi mbr, or m1 (blocks "F1 | F3 F4" on the mbf data, F1 on
// y1-y6, F3 F4 on y7-y12, cross covariances free). ord 1: block F1 F2 first; ord 2: F3 F4 first
// (the factor line and the block list both swap; the indicator line does not).
string scalar tm_hand(string scalar c, real scalar ord)
{
    string rowvector F12, F34, i1, i2, fa, fb, ia, ib, L
    string scalar st

    F12 = ("F1", "F2")
    F34 = ("F3", "F4")
    i1  = tm_ys(1, 6)
    i2  = tm_ys(7, 12)
    if (c == "m1") {
        L = (("factor F1 F3 F4", tm_indl(12)), tm_blk(("F1"), i1), tm_blk(F34, i2),
             tm_pair(("F1"), F34, "free"))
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
    L = (("factor " + invtokens((fa, fb)), tm_indl(12)), tm_blk(fa, ia), tm_blk(fb, ib),
         tm_pair(fa, fb, st))
    if (c == "mbr") {
        L = (L, "rescov y2 y8 free")
    }
    return(invtokens(L, ";"))
}

// ---- the fit and bn (tr_fit's route) -----------------------------------------------------------------
// Fits the hand text; fills the Stata matrix bnname (EVERY table row, fixed ones included, the stripe of
// dwlsmv_m11_stripe()) and the externals TM_SIG (dwls_model at theta-hat), TM_SM (its correlation matrix),
// TM_FI = (T3, df, rmsea, cfi, tli), TM_DN = ||Delta||_F, TM_TH = max |theta|. Returns the ";"-joined text,
// "" after a failure (reported).
string scalar tm_fit(string scalar c, real scalar ord, real scalar K, string scalar bnname)
{
    external real matrix TM_SIG
    external real matrix TM_SM
    external real matrix TM_FI
    external real scalar TM_DN, TM_TH
    struct dwlsmv_stage1 scalar st
    struct dwlsmv_parmap scalar par
    struct dwlsmv_fit    scalar fit
    string scalar txt
    string rowvector lines, ind, fac
    string matrix stp
    real matrix Y
    real colvector endo
    real rowvector bvec, bb, fi
    real scalar i, p, t

    txt   = tm_hand(c, ord)
    lines = tm_split(txt)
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
    for (i = 1; i <= par.nall; i++) {
        bvec[i] = (par.free[i] ? fit.theta[par.fidx[i]] : par.value[i])
    }
    st_matrix(bnname, bvec)
    st_matrixcolstripe(bnname, stp)
    TM_SIG = dwls_model(fit.theta, par, st.map)
    TM_SM  = I(p)
    for (t = 1; t <= st.map.D; t++) {
        if (st.map.stat_type[t] == 2) {
            TM_SM[st.map.var_i[t], st.map.var_j[t]] = TM_SIG[t]
            TM_SM[st.map.var_j[t], st.map.var_i[t]] = TM_SIG[t]
        }
    }
    bb = dwlsmv_fitidx_base(st)
    fi = dwlsmv_fitidx(fit.T3, fit.T3_df, st.N - 1, 1, bb[1], bb[2])
    TM_FI = (fit.T3, fit.T3_df, fi[1], fi[2], fi[3])
    TM_DN = (rows(fit.Delta) > 0 ? sqrt(sum(fit.Delta :^ 2)) : .)
    TM_TH = max(abs(fit.theta))
    return(txt)
}

// check 1's fit: tr_fit of test_esem_rotate.do through dwlsmv_m11_efa_canon (the translate text canon)
string scalar tm_fit_esem(string scalar canon, string scalar efalist, real scalar K, string scalar bnname)
{
    struct dwlsmv_stage1 scalar st
    struct dwlsmv_parmap scalar par
    struct dwlsmv_fit    scalar fit
    string rowvector lines, ind, fac
    string matrix stp
    string scalar out
    real matrix Y
    real colvector endo
    real rowvector bvec
    real scalar i, p

    lines = select(tokens(canon, ";"), tokens(canon, ";") :!= ";")
    fac   = tokens(substr(lines[1], 8, .))
    ind   = tokens(substr(lines[2], 5, .))
    p     = cols(ind)
    Y     = st_data(., ind)
    st    = dwls_sample_stats(Y, J(p, 1, K))
    st_local("efamsg", "<unset>")
    out = dwlsmv_m11_efa_canon(canon, efalist)
    if (st_local("efamsg") != "") {
        printf("{err}  tm_fit_esem: refused or efamsg not set: '%s'\n", st_local("efamsg"))
        return("")
    }
    par = dwls_identify(subinstr(out, ";", char(10)), st.map)
    fit = dwls_fit(st, par)
    if (fit.converged != 1) {
        printf("{err}  tm_fit_esem: dwls_fit() did not converge\n")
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
    for (i = 1; i <= par.nall; i++) {
        bvec[i] = (par.free[i] ? fit.theta[par.fidx[i]] : par.value[i])
    }
    st_matrix(bnname, bvec)
    st_matrixcolstripe(bnname, stp)
    return(out)
}

// ---- reading an e(b)-like vector (exogenous factors, no paths): loadings, Psi, rescov --------------
// Lam p x n, Psi n x n (a factor with no variance row has variance 1: the block variances are not
// posted), R p x p (rescov, zero diagonal); mL, mC, mR mark the cells that have a row. Thresholds skipped.
void tm_sol(real rowvector b, string matrix stp, string rowvector ind, string rowvector fac,
            real matrix Lam, real matrix Psi, real matrix R, real matrix mL, real matrix mC,
            real matrix mR)
{
    string scalar e1, e2, inner, a, z
    real rowvector hasv
    real scalar i, p, n, c, ia, iz, k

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
            inner = substr(e2, 5, strlen(e2) - 5)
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
            if (anyof(ind, a)) {
                ia = tm_pos(ind, a)
                iz = tm_pos(ind, z)
                if (iz == 0) {
                    errprintf("tm_sol: %s:%s is not a covariance of two indicators\n", e1, e2)
                    _error(3498, "tm_sol: unexpected e(b) column")
                }
                R[ia, iz]  = b[i]
                R[iz, ia]  = b[i]
                mR[ia, iz] = 1
                mR[iz, ia] = 1
            }
            else {
                ia = tm_pos(fac, a)
                iz = tm_pos(fac, z)
                if (ia == 0 | iz == 0) {
                    errprintf("tm_sol: %s:%s names an unknown factor\n", e1, e2)
                    _error(3498, "tm_sol: unexpected e(b) column")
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
            ia = tm_pos(ind, e1)
            iz = tm_pos(fac, e2)
            if (iz == 0) {
                errprintf("tm_sol: %s:%s names an unknown factor\n", e1, e2)
                _error(3498, "tm_sol: unexpected e(b) column")
            }
            Lam[ia, iz] = b[i]
            mL[ia, iz]  = 1
        }
        else {
            errprintf("tm_sol: %s:%s is a path or an unknown column\n", e1, e2)
            _error(3498, "tm_sol: unexpected e(b) column")
        }
    }
    for (k = 1; k <= n; k++) {
        if (!hasv[k]) {
            Psi[k, k] = 1
        }
    }
}

// into the common factor order fn (the fit's own order is fac)
void tm_reorder(real matrix Lam, real matrix Psi, real matrix mL, real matrix mC,
                string rowvector fac, string rowvector fn)
{
    real rowvector idx
    real scalar j

    idx = J(1, cols(fn), 0)
    for (j = 1; j <= cols(fn); j++) {
        idx[j] = tm_pos(fac, fn[j])
        if (idx[j] == 0) {
            errprintf("tm_reorder: factor %s is not in the fit\n", fn[j])
            _error(3498, "tm_reorder: unknown factor")
        }
    }
    Lam = Lam[., idx]
    Psi = Psi[idx, idx]
    mL  = mL[., idx]
    mC  = mC[idx, idx]
}

// the off-diagonal model correlation matrix: Lambda Psi Lambda' + R, unit diagonal (delta
// parameterization: Theta's diagonal is 1 - diag(Lambda Psi Lambda'))
real matrix tm_sigoff(real matrix Lam, real matrix Psi, real matrix R)
{
    real matrix S

    S = Lam * Psi * Lam' + R
    return(S - diag(diagonal(S)) + I(rows(S)))
}

// ---- the fixture rows of one case, by label ---------------------------------------------------------
real scalar tm_get(real scalar src, string scalar c, string scalar q, string scalar l)
{
    external string colvector TM_LC, TM_LQ, TM_LL, TM_XC, TM_XQ, TM_XL
    external real colvector TM_LV, TM_XV
    real colvector k

    if (src == 1) {
        k = selectindex((TM_LC :== c) :& (TM_LQ :== q) :& (TM_LL :== l))
        if (rows(k) != 1) {
            return(.)
        }
        return(TM_LV[k])
    }
    k = selectindex((TM_XC :== c) :& (TM_XQ :== q) :& (TM_XL :== l))
    if (rows(k) != 1) {
        return(.)
    }
    return(TM_XV[k])
}

// the est rows of case c: loadings "F1=~y1", factor covariances "F2~~F1", rescov "y8~~y2" (thresholds and
// anything else skipped). Returns (loadings, factor covariances, rescov) read.
real rowvector tm_ref(real scalar src, string scalar c, string rowvector ind, string rowvector fn,
                      real matrix Lref, real matrix mL, real matrix Cref, real matrix mC,
                      real matrix Rref, real matrix mR)
{
    external string colvector TM_LC, TM_LQ, TM_LL, TM_XC, TM_XQ, TM_XL
    external real colvector TM_LV, TM_XV
    string colvector C0, Q0, L0
    real colvector V0
    string scalar lab, a, z
    real scalar k, q, ia, iz, nl, nc, nr

    if (src == 1) {
        C0 = TM_LC
        Q0 = TM_LQ
        L0 = TM_LL
        V0 = TM_LV
    }
    else {
        C0 = TM_XC
        Q0 = TM_XQ
        L0 = TM_XL
        V0 = TM_XV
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
            ia = tm_pos(ind, substr(lab, q + 2, .))
            iz = tm_pos(fn, substr(lab, 1, q - 1))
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
            if (tm_pos(fn, a) > 0 & tm_pos(fn, z) > 0) {
                ia = tm_pos(fn, a)
                iz = tm_pos(fn, z)
                Cref[ia, iz] = V0[k]
                Cref[iz, ia] = V0[k]
                mC[ia, iz]   = 1
                mC[iz, ia]   = 1
                nc++
            }
            else if (tm_pos(ind, a) > 0 & tm_pos(ind, z) > 0) {
                ia = tm_pos(ind, a)
                iz = tm_pos(ind, z)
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

// ---- alignment of one block up to column sign and permutation, from agreement ---------------------
// bc: the block's columns (in the common order). Finds the signed permutation of Lam's block columns that
// minimises the max abs difference to Lref on the cells with mask mL. dbest/dsec: best and second best.
void tm_align(real matrix Lam, real matrix Lref, real matrix mL, real rowvector bc,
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

// every block (rows of BC): Lam and Psi REPLACED by the aligned copies. Returns 1 if every block's
// alignment is the identity with all signs +. Prints each block's best and second-best distance.
real scalar tm_alignall(string scalar tag, real matrix Lam, real matrix Psi, real matrix Lref,
                        real matrix mL, real matrix BC)
{
    real matrix Pm
    real rowvector bp, bs
    real scalar k, j, m, db, ds, ident

    Pm    = I(cols(Lam))
    m     = cols(BC)
    ident = 1
    for (k = 1; k <= rows(BC); k++) {
        tm_align(Lam, Lref, mL, BC[k, .], bp, bs, db, ds)
        printf("{txt}  %s block %g: alignment best max|dL| %9.2e, second %9.2e, perm %s, signs %s\n",
               tag, k, db, ds, invtokens(strofreal(bp)), invtokens(strofreal(bs)))
        Pm[BC[k, .], BC[k, .]] = J(m, m, 0)
        for (j = 1; j <= m; j++) {
            Pm[BC[k, bp[j]], BC[k, j]] = bs[j]
            if (bp[j] != j | bs[j] != 1) {
                ident = 0
            }
        }
    }
    Lam = Lam * Pm
    Psi = Pm' * Psi * Pm
    return(ident)
}

// the worst ratio |x - y| / (abs + rel |y|) over the cells with a reference row: loadings (mL), factor
// covariances (upper triangle of mC), rescov (upper triangle of mR). ncell the number compared; wl the
// label of the worst. Missing if any compared value is missing.
real scalar tm_cmpsol(real matrix Lam, real matrix Lref, real matrix mL, real matrix Psi,
                      real matrix Cref, real matrix mC, real matrix R, real matrix Rref, real matrix mR,
                      real scalar tabs, real scalar trel, string rowvector ind, string rowvector fn,
                      real scalar ncell, string scalar wl)
{
    real scalar i, j, r, worst, bad

    worst = 0
    bad   = 0
    ncell = 0
    wl    = ""
    for (i = 1; i <= rows(Lam); i++) {
        for (j = 1; j <= cols(Lam); j++) {
            if (mL[i, j]) {
                ncell++
                if (missing(Lam[i, j]) | missing(Lref[i, j])) {
                    bad = 1
                    continue
                }
                r = abs(Lam[i, j] - Lref[i, j]) / (tabs + trel * abs(Lref[i, j]))
                if (r > worst) {
                    worst = r
                    wl    = fn[j] + "=~" + ind[i]
                }
            }
        }
    }
    for (i = 1; i < cols(Psi); i++) {
        for (j = i + 1; j <= cols(Psi); j++) {
            if (mC[i, j]) {
                ncell++
                if (missing(Psi[i, j]) | missing(Cref[i, j])) {
                    bad = 1
                    continue
                }
                r = abs(Psi[i, j] - Cref[i, j]) / (tabs + trel * abs(Cref[i, j]))
                if (r > worst) {
                    worst = r
                    wl    = fn[j] + "~~" + fn[i]
                }
            }
        }
    }
    for (i = 1; i < cols(R); i++) {
        for (j = i + 1; j <= cols(R); j++) {
            if (mR[i, j]) {
                ncell++
                if (missing(R[i, j]) | missing(Rref[i, j])) {
                    bad = 1
                    continue
                }
                r = abs(R[i, j] - Rref[i, j]) / (tabs + trel * abs(Rref[i, j]))
                if (r > worst) {
                    worst = r
                    wl    = ind[j] + "~~" + ind[i]
                }
            }
        }
    }
    if (bad) {
        return(.)
    }
    return(worst)
}

// ---- the geomin criterion and gradient, independent forms (product, not exp/ln) --------------------
real scalar tm_q(real matrix L, real scalar eps)
{
    real colvector r
    real scalar j

    r = J(rows(L), 1, 1)
    for (j = 1; j <= cols(L); j++) {
        r = r :* (L[., j] :^ 2 :+ eps)
    }
    return(sum(r :^ (1 / cols(L))))
}

real matrix tm_dq(real matrix L, real scalar eps)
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

real matrix tm_unit(real matrix X)
{
    return(X :/ sqrt(colsum(X :^ 2)))
}

// the single block's projected gradient at T (Lambda = A (T')^-1)
real matrix tm_gradp(real matrix A, real matrix T, real scalar eps)
{
    real matrix L, G

    L = A * luinv(T')
    G = -(L' * tm_dq(L, eps) * luinv(T))'
    return(G - T * diag(colsum(T :* G)))
}

// an orthonormal basis (m x (m-1)) of the complement of the unit vector t, Gram-Schmidt on the standard
// basis vectors, the largest remainder first
real matrix tm_tang(real colvector t)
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

real colvector tm_gt(real matrix A, real matrix T, real scalar eps, real matrix Ub, real rowvector cj)
{
    real matrix Gp
    real colvector g
    real scalar q

    Gp = tm_gradp(A, T, eps)
    g  = J(cols(Ub), 1, .)
    for (q = 1; q <= cols(Ub); q++) {
        g[q] = Ub[., q]' * Gp[., cj[q]]
    }
    return(g)
}

// the smallest eigenvalue of the tangent Hessian of the block's criterion at T (central differences
// of the projected gradient in tangent coordinates, h = 1e-5); missing at m = 1
real scalar tm_lmin(real matrix A, real matrix T, real scalar eps)
{
    real scalar m, n, q, j, l, h
    real matrix Ub, H, Tp, Tm, U
    real rowvector cj

    m = cols(T)
    if (m < 2) {
        return(.)
    }
    n  = m * (m - 1)
    Ub = J(m, n, .)
    cj = J(1, n, .)
    q  = 0
    for (j = 1; j <= m; j++) {
        U = tm_tang(T[., j])
        for (l = 1; l <= m - 1; l++) {
            q++
            Ub[., q] = U[., l]
            cj[q]    = j
        }
    }
    h = 1e-5
    H = J(n, n, .)
    for (q = 1; q <= n; q++) {
        Tp = T
        Tm = T
        Tp[., cj[q]] = tm_unit(T[., cj[q]] + h * Ub[., q])
        Tm[., cj[q]] = tm_unit(T[., cj[q]] - h * Ub[., q])
        H[., q] = (tm_gt(A, Tp, eps, Ub, cj) - tm_gt(A, Tm, eps, Ub, cj)) / (2 * h)
    }
    return(min(symeigenvalues((H + H') / 2)))
}

// first-order bound on ||dT||_F between the solution T (of A's criterion, or of a neighbour) and the other
// solution whose stall gradient norm is s2, for the criterion of Aoth read at T. Missing if lambda_min <= 0.
real scalar tm_dtb(real matrix Aoth, real matrix T, real scalar eps, real scalar s2)
{
    real scalar lam

    lam = tm_lmin(Aoth, T, eps)
    if (missing(lam)) {
        return(.)
    }
    if (lam <= 0) {
        return(.)
    }
    return((sqrt(sum(tm_gradp(Aoth, T, eps) :^ 2)) + s2) / lam)
}

// first-order bound on ||dL||_F (dA the Frobenius norm of the change of A, dt the bound on ||dT||_F)
real scalar tm_dLb(real matrix L, real matrix T, real scalar dA, real scalar dt)
{
    real scalar ti

    ti = sqrt(sum(luinv(T) :^ 2))
    return(dA * ti + sqrt(sum(L :^ 2)) * ti * dt)
}

// T from the posted Lambda: Lambda = A (T')^-1, so T' = qrsolve(Lambda, A)
real matrix tm_Tfrom(real matrix L, real matrix A)
{
    return(qrsolve(L, A)')
}

// block loadings from an UNROTATED bn: rows the items with a loading row on blk[1], in ind order
real matrix tm_A(string scalar bn, string rowvector ind, string rowvector blk, string rowvector items)
{
    real rowvector b
    string matrix stp
    real matrix A
    real scalar j, k, c

    b     = st_matrix(bn)
    stp   = st_matrixcolstripe(bn)
    items = J(1, 0, "")
    for (j = 1; j <= cols(ind); j++) {
        if (tm_col(stp, ind[j], blk[1]) > 0) {
            items = items, ind[j]
        }
    }
    A = J(cols(items), cols(blk), .)
    for (j = 1; j <= cols(items); j++) {
        for (k = 1; k <= cols(blk); k++) {
            c = tm_col(stp, items[j], blk[k])
            if (c == 0) {
                errprintf("tm_A: no loading %s:%s in %s\n", items[j], blk[k], bn)
                _error(3498, "tm_A: a block loading is not in bn")
            }
            A[j, k] = b[c]
        }
    }
    return(A)
}

// ---- check 3: the joint oblique GPA over blockdiag(T1, T2) (test-only) ----------------------------
real scalar tm_jq(real matrix Aj, real matrix Tj, real scalar p1, real scalar m1, real scalar e1,
                  real scalar e2)
{
    real matrix L

    L = Aj * luinv(Tj')
    return(tm_q(L[1..p1, 1..m1], e1) + tm_q(L[(p1 + 1)..rows(L), (m1 + 1)..cols(L)], e2))
}

// the gradient with respect to T, restricted to the block-diagonal entries
real matrix tm_jgrad(real matrix Aj, real matrix Tj, real scalar p1, real scalar m1, real scalar e1,
                     real scalar e2)
{
    real matrix L, GL, G, Gm

    L  = Aj * luinv(Tj')
    GL = J(rows(L), cols(L), 0)
    GL[1..p1, 1..m1] = tm_dq(L[1..p1, 1..m1], e1)
    GL[(p1 + 1)..rows(L), (m1 + 1)..cols(L)] = tm_dq(L[(p1 + 1)..rows(L), (m1 + 1)..cols(L)], e2)
    G  = -(L' * GL * luinv(Tj))'
    Gm = J(rows(G), cols(G), 0)
    Gm[1..m1, 1..m1] = G[1..m1, 1..m1]
    Gm[(m1 + 1)..rows(G), (m1 + 1)..cols(G)] = G[(m1 + 1)..rows(G), (m1 + 1)..cols(G)]
    return(Gm)
}

// one shared step size, the projection per column; the production's Armijo constants (2 al, 60 halvings,
// fn < f - 0.5 s^2 al, maxit 10000); f and s (the joint ||Gp||_F at the returned T) by reference
real matrix tm_jgpa(real matrix Aj, real matrix T0, real scalar p1, real scalar m1, real scalar e1,
                    real scalar e2, real scalar f, real scalar s)
{
    real matrix T, Tn, G, Gp
    real scalar al, fn, it, h, ok

    T  = T0
    al = 1
    f  = tm_jq(Aj, T, p1, m1, e1, e2)
    G  = tm_jgrad(Aj, T, p1, m1, e1, e2)
    for (it = 0; it <= 10000; it++) {
        Gp = G - T * diag(colsum(T :* G))
        s  = sqrt(sum(Gp :^ 2))
        al = 2 * al
        ok = 0
        for (h = 1; h <= 60; h++) {
            Tn = tm_unit(T - al * Gp)
            fn = tm_jq(Aj, Tn, p1, m1, e1, e2)
            if (fn < f - 0.5 * s^2 * al) {
                ok = 1
                break
            }
            al = al / 2
        }
        if (!ok) {
            break
        }
        T = Tn
        f = fn
        G = tm_jgrad(Aj, T, p1, m1, e1, e2)
    }
    s = sqrt(sum((G - T * diag(colsum(T :* G))) :^ 2))
    return(T)
}

// the blocks of case c ("F1 F2" and "F3 F4"), loop matrices TM_l1, TM_l2 and info TM_i from the last
// rotate_mb call with stem "TM_l" and info "TM_i"; bn the unrotated bn
void tm_joint(string scalar c, string scalar bn, string rowvector ind, real scalar e1, real scalar e2)
{
    string rowvector b1, b2, it1, it2
    real matrix A1, A2, Aj, T0, Tj, Tj1, Tbest, L1, L2, Tz1, Tz2, Ll1, Ll2, Tl1, Tl2, PR, Ip, Tb1, Tb2
    real rowvector f1, s1, f2, s2, good1, good2, ft
    real scalar ns, p1, p2, m1, m2, k, i, j, np, npairs, f0, f, s, fbest, jbest, nelig, Qsum, tol, margin
    real scalar sbest, d1, d2, dt1, dt2, B1, B2, dmax1, dmax2, fb1, fb2, sk, tb1, tb2, ntot, q
    real colvector info
    real matrix TI

    ns = 30
    b1 = ("F1", "F2")
    b2 = ("F3", "F4")
    A1 = tm_A(bn, ind, b1, it1)
    A2 = tm_A(bn, ind, b2, it2)
    p1 = rows(A1)
    p2 = rows(A2)
    m1 = cols(A1)
    m2 = cols(A2)
    TI = st_matrix("TM_i")
    Ll1 = st_matrix("TM_l1")
    Ll2 = st_matrix("TM_l2")
    tm_ok("check 3 " + c + ": the loop's Lambda rows are the block items (stripe)",
          tm_samestr(st_matrixrowstripe("TM_l1")[., 2]', it1) & tm_samestr(st_matrixrowstripe("TM_l2")[., 2]', it2))

    // the single-block good starts, by the production's own start grid and GPA
    f1 = J(1, ns, .)
    s1 = J(1, ns, .)
    f2 = J(1, ns, .)
    s2 = J(1, ns, .)
    for (k = 1; k <= ns; k++) {
        (void) dwlsmv_geomin_gpa(A1, dwlsmv_geomin_start(m1, k - 1), e1, 10000, f, s)
        f1[k] = f
        s1[k] = s
        (void) dwlsmv_geomin_gpa(A2, dwlsmv_geomin_start(m2, k - 1), e2, 10000, f, s)
        f2[k] = f
        s2[k] = s
    }
    good1 = J(1, 0, .)
    good2 = J(1, 0, .)
    fb1   = .
    fb2   = .
    for (k = 1; k <= ns; k++) {
        if (s1[k] < 1e-5) {
            if (missing(fb1)) {
                fb1 = f1[k]
            }
            else if (f1[k] < fb1) {
                fb1 = f1[k]
            }
        }
        if (s2[k] < 1e-5) {
            if (missing(fb2)) {
                fb2 = f2[k]
            }
            else if (f2[k] < fb2) {
                fb2 = f2[k]
            }
        }
    }
    if (missing(fb1) | missing(fb2)) {
        tm_ok("check 3 " + c + ": each block has a converged single-block start", 0)
        return
    }
    for (k = 1; k <= ns; k++) {
        if (s1[k] < 1e-5) {
            if (f1[k] - fb1 <= 1e-8 + 1e-6 * abs(fb1)) {
                good1 = good1, k
            }
        }
        if (s2[k] < 1e-5) {
            if (f2[k] - fb2 <= 1e-8 + 1e-6 * abs(fb2)) {
                good2 = good2, k
            }
        }
    }

    // the pairs: (i, i + d mod ns) for d = 1 and 7, then every good pair (i may equal j there)
    PR = J(2 * ns + cols(good1) * cols(good2), 2, .)
    np = 0
    for (k = 0; k < ns; k++) {
        np++
        PR[np, .] = (k, mod(k + 1, ns))
        np++
        PR[np, .] = (k, mod(k + 7, ns))
    }
    for (i = 1; i <= cols(good1); i++) {
        for (j = 1; j <= cols(good2); j++) {
            np++
            PR[np, .] = (good1[i] - 1, good2[j] - 1)
        }
    }

    Aj = J(p1 + p2, m1 + m2, 0)
    Aj[1..p1, 1..m1] = A1
    Aj[(p1 + 1)..(p1 + p2), (m1 + 1)..(m1 + m2)] = A2
    fbest = .
    jbest = 0
    nelig = 0
    ntot  = 0
    margin = .
    for (k = 1; k <= np; k++) {
        T0 = J(m1 + m2, m1 + m2, 0)
        T0[1..m1, 1..m1] = dwlsmv_geomin_start(m1, PR[k, 1])
        T0[(m1 + 1)..(m1 + m2), (m1 + 1)..(m1 + m2)] = dwlsmv_geomin_start(m2, PR[k, 2])
        f0 = tm_jq(Aj, T0, p1, m1, e1, e2)
        Tj = tm_jgpa(Aj, T0, p1, m1, e1, e2, f, s)
        ntot++
        if (s < 1e-5) {
            if (f0 - f > 100 * (1e-8 + 1e-6 * abs(f))) {
                nelig++
                if (missing(fbest)) {
                    fbest  = f
                    jbest  = k
                    Tbest  = Tj
                    sbest  = s
                    margin = f0 - f
                }
                else if (f < fbest) {
                    fbest  = f
                    jbest  = k
                    Tbest  = Tj
                    sbest  = s
                    margin = f0 - f
                }
            }
        }
    }
    printf("{txt}  check 3 %s: %g joint starts, %g converged and off the solution; best pair (%g, %g), initial - final Q %9.3e\n",
           c, ntot, nelig, (jbest > 0 ? PR[jbest, 1] : .), (jbest > 0 ? PR[jbest, 2] : .), margin)
    tm_ok("check 3 " + c + ": at least one eligible joint start (converged, initial Q above the final by 100 times the tolerance)",
          nelig > 0)
    if (nelig == 0) {
        return
    }
    Qsum = TI[1, 5] + TI[2, 5]
    tol  = 1e-8 + 1e-6 * abs(Qsum)
    printf("{txt}  check 3 %s: best joint Q %14.10f, loop Q1 + Q2 %14.10f, difference %9.2e (tolerance %9.2e)\n",
           c, fbest, Qsum, fbest - Qsum, tol)
    tm_ok("check 3 " + c + ": the best joint Q equals info Q of block 1 plus block 2 (production's same-minimum tolerance)",
          abs(fbest - Qsum) <= tol)

    // the joint's blocks through the production's sign and order, against the loop's Lambda
    Tz1 = Tbest[1..m1, 1..m1]
    Tz2 = Tbest[(m1 + 1)..(m1 + m2), (m1 + 1)..(m1 + m2)]
    dwlsmv_geomin_post(A1, Tz1, J(0, m1, .), J(0, m1, .), 0, L1, Tb1)
    dwlsmv_geomin_post(A2, Tz2, J(0, m2, .), J(0, m2, .), 0, L2, Tb2)
    Tl1 = tm_Tfrom(Ll1, A1)
    Tl2 = tm_Tfrom(Ll2, A2)
    dt1 = tm_dtb(A1, Tl1, e1, sbest)
    dt2 = tm_dtb(A2, Tl2, e2, sbest)
    tm_ok("check 3 " + c + ": the Hessian of each block's criterion at the loop's T is positive definite (lambda_min > 0)",
          !missing(dt1) & !missing(dt2))
    if (missing(dt1) | missing(dt2)) {
        return
    }
    B1 = 2 * tm_dLb(Ll1, Tl1, 0, dt1)
    B2 = 2 * tm_dLb(Ll2, Tl2, 0, dt2)
    dmax1 = max(abs(L1 - Ll1))
    dmax2 = max(abs(L2 - Ll2))
    printf("{txt}  check 3 %s: loadings joint vs loop, block 1 max|d| %9.2e (bound %9.2e, lambda_min %9.2e), block 2 %9.2e (bound %9.2e, lambda_min %9.2e)\n",
           c, dmax1, B1, tm_lmin(A1, Tl1, e1), dmax2, B2, tm_lmin(A2, Tl2, e2))
    tm_ok("check 3 " + c + ": block 1 joint loadings equal the loop's within the first-order bound", dmax1 <= B1)
    tm_ok("check 3 " + c + ": block 2 joint loadings equal the loop's within the first-order bound", dmax2 <= B2)
    tm_ok("check 3 " + c + ": the bounds are below the non-vacuity cap 1e-3", B1 < 1e-3 & B2 < 1e-3)
    // the order and sign: the joint's Phi blocks equal the loop's (a wrong basin or order would show here)
    tm_ok("check 3 " + c + ": the joint's block Phi equal e(Phi_b1), e(Phi_b2) within 2 sqrt(m) times the bound",
          max(abs(Tb1' * Tb1 - st_matrix("TM_p1"))) <= 2 * 2 * sqrt(m1) * dt1 &
          max(abs(Tb2' * Tb2 - st_matrix("TM_p2"))) <= 2 * 2 * sqrt(m2) * dt2)
}

// ---- check 5: the rotated table carries sigma* ----------------------------------------------------
void tm_sigcheck(string scalar tag, string scalar bn0, string scalar nb, string rowvector ind,
                 string rowvector fac, string rowvector phin, real scalar cross)
{
    external real matrix TM_SM
    real matrix L0, P0, R0, m1, m2, m3, L1, P1, R1, S0, S1, mc0, mc1
    real scalar d0, d1, cmax, cc, k, bound, dl, dp

    tm_sol(st_matrix(bn0), st_matrixcolstripe(bn0), ind, fac, L0, P0, R0, m1, mc0, m3)
    tm_sol(st_matrix(nb), st_matrixcolstripe(nb), ind, fac, L1, P1, R1, m2, mc1, m3)
    S0 = tm_sigoff(L0, P0, R0)
    S1 = tm_sigoff(L1, P1, R1)
    d0 = max(abs(S0 - TM_SM))
    tm_ok("check 5 " + tag + ": the assembled sigma of the echelon bn equals dwls_model's (" + strofreal(d0, "%9.2e") + " <= 1e-12)",
          d0 <= 1e-12)
    cmax = 1
    for (k = 1; k <= cols(phin); k++) {
        cc = cond(st_matrix(phin[k]))
        if (missing(cc)) {
            cmax = .
        }
        else if (!missing(cmax)) {
            if (cc > cmax) {
                cmax = cc
            }
        }
    }
    bound = 100 * epsilon(1) * cmax
    // against the echelon sigma from the SAME assembler: the bound covers the rotation's rounding
    // only, not the assembler's own difference from dwls_model (checked just above at 1e-12)
    d1 = max(abs(S1 - S0))
    printf("{txt}  check 5 %s: rotated sigma against the echelon's: max diff %9.2e, bound %9.2e (max cond Phi_k %g)\n",
           tag, d1, bound, cmax)
    tm_ok("check 5 " + tag + ": sigma rebuilt from the ROTATED loadings, Phi and cross covariances equals the echelon sigma",
          d1 <= bound)
    dl = max(abs(L1 - L0))
    tm_ok("check 5 " + tag + ": non-vacuity, the rotation moved the loadings (" + strofreal(dl, "%9.2e") + " > 1e-3)", dl > 1e-3)
    if (cross) {
        dp = max(abs(P1 - P0))
        tm_ok("check 5 " + tag + ": non-vacuity, the rotation moved the covariances (" + strofreal(dp, "%9.2e") + " > 1e-3)",
              dp > 1e-3)
    }
}

// ---- one D8 case: checks 2, 3, 5, 6a, 6d, 6e ------------------------------------------------------
void tm_main(string scalar c, real scalar K)
{
    external real scalar TM_N, TM_NF
    string scalar txt, tag, wl, srcname
    string rowvector ind, fac, fn, lines
    string matrix stp, stp0, stpd
    real matrix BC, Lam, Psi, R, mL, mC, mR, LamA, PsiA, Lr, Cr, Rr, mLr, mCr, mRr, TI
    real rowvector b, cnt
    real scalar src, e1, e2, ident, ratio, ncell, tabs, trel, k, j, ok
    string rowvector lines2

    fn  = ("F1", "F2", "F3", "F4")
    BC  = (1, 2 \ 3, 4)
    txt = tm_fit(c, 1, K, "TM_bn")
    if (txt == "") {
        tm_ok("case " + c + ": the hand echelon fit", 0)
        return
    }
    tm_ok("case " + c + ": the hand echelon fit converged", 1)
    lines = tm_split(txt)
    fac   = tokens(substr(lines[1], 8, .))
    ind   = tokens(substr(lines[2], 5, .))

    // the fixtures' eps, then the rotation with it
    e1 = tm_get(1, c, "rot", "eps")
    e2 = tm_get(2, c, "rot", "eps")
    tm_ok("case " + c + ": both fixtures used eps 1e-4", abs(e1 - 1e-4) <= 1e-15 & abs(e2 - 1e-4) <= 1e-15)
    dwlsmv_m11_efa_rotate_mb("TM_bn", txt, "F1 F2 | F3 F4", ".0001 .0001", "", "TM_nb", "TM_l", "TM_p", "TM_i")
    b   = st_matrix("TM_nb")
    stp = st_matrixcolstripe("TM_nb")
    tm_sol(b, stp, ind, fac, Lam, Psi, R, mL, mC, mR)
    tm_reorder(Lam, Psi, mL, mC, fac, fn)

    // check 6e: the per-block notes (never one joint count)
    TI = st_matrix("TM_i")
    for (k = 1; k <= rows(TI); k++) {
        printf("{txt}  case %s b%g: starts %g, converged %g, minima %g, atbest %g, Q %12.8f, gpnorm %9.2e, eps %g, gap %g%s\n",
               c, k, TI[k, 1], TI[k, 2], TI[k, 3], TI[k, 4], TI[k, 5], TI[k, 6], TI[k, 7], TI[k, 8],
               (TI[k, 3] > 1 ? "   MINIMA_GT_1" : ""))
    }
    tm_ok("case " + c + ": info is 2 x 8, 30 starts per block, at least one converged and one at the best",
          rows(TI) == 2 & cols(TI) == 8 & TI[1, 1] == 30 & TI[2, 1] == 30 & TI[1, 2] >= 1 & TI[2, 2] >= 1 &
          TI[1, 4] >= 1 & TI[2, 4] >= 1)

    // check 2: against lavaan (src 1) and Mplus (src 2), by key, up to sign and permutation per block
    for (src = 1; src <= 2; src++) {
        srcname = (src == 1 ? "lavaan" : "Mplus")
        if (src == 1) {
            tabs = 1e-5
            trel = 1e-4
        }
        else {
            tabs = 1e-4
            trel = 1e-3
            tm_ok("case " + c + ": the Mplus fixture holds a reference (status 1)", tm_get(2, c, "status", "reference") == 1)
        }
        cnt = tm_ref(src, c, ind, fn, Lr, mLr, Cr, mCr, Rr, mRr)
        printf("{txt}  case %s %s: %g loading rows, %g factor covariance rows, %g rescov rows read\n",
               c, srcname, cnt[1], cnt[2], cnt[3])
        tm_ok("case " + c + " " + srcname + ": the fixture has loading rows for every block cell and the cross rows expected",
              cnt[1] > 0 & cnt[2] == (c == "mbz" ? 2 : 6) & cnt[3] == (c == "mbr" ? 1 : 0))
        LamA = Lam
        PsiA = Psi
        ident = tm_alignall("case " + c + " " + srcname, LamA, PsiA, Lr, mLr, BC)
        printf("{txt}  case %s %s: alignment is the identity with all signs +: %g (printed, not asserted)\n", c, srcname, ident)
        ratio = tm_cmpsol(LamA, Lr, mLr, PsiA, Cr, mCr, R, Rr, mRr, tabs, trel, ind, fn, ncell, wl)
        printf("{txt}  case %s %s: %g cells, worst ratio %9.2e of the tier (%g abs + %g rel) at %s\n",
               c, srcname, ncell, ratio, tabs, trel, wl)
        tm_ok("case " + c + " " + srcname + ": rotated loadings, Phi_k, cross covariances and rescov within the tier",
              !missing(ratio) & ratio <= 1 & ncell == cnt[1] + cnt[2] + cnt[3])
    }
    printf("{txt}  case %s: fixture Q_b1 %9.6f, Q_b2 %9.6f against info %9.6f, %9.6f (printed, not asserted)\n",
           c, tm_get(1, c, "rot", "Q_b1"), tm_get(1, c, "rot", "Q_b2"), TI[1, 5], TI[2, 5])
    if (c == "mbz") {
        tm_ok("case mbz: the fixed-0 cross covariances have rows in the rotated e(b) and stay exactly 0",
              sum(mC[1..2, 3..4]) == 4 & all(Psi[1..2, 3..4] :== 0))
    }

    // check 5: sigma rebuilt from the rotated table
    tm_sigcheck("case " + c, "TM_bn", "TM_nb", ind, fac, ("TM_p1", "TM_p2"), (c != "mbz"))

    // check 3: the joint rotation against the loop
    tm_joint(c, "TM_bn", ind, 1e-4, 1e-4)

    // check 6d: determinism, two calls bit for bit
    dwlsmv_m11_efa_rotate_mb("TM_bn", txt, "F1 F2 | F3 F4", ".0001 .0001", "", "TM_nbd", "TM_d", "TM_pd", "TM_id")
    ok = tm_same(st_matrix("TM_nb"), st_matrix("TM_nbd")) & tm_samestr(st_matrixcolstripe("TM_nb"), st_matrixcolstripe("TM_nbd")) &
         tm_same(st_matrix("TM_l1"), st_matrix("TM_d1")) & tm_same(st_matrix("TM_l2"), st_matrix("TM_d2")) &
         tm_same(st_matrix("TM_p1"), st_matrix("TM_pd1")) & tm_same(st_matrix("TM_p2"), st_matrix("TM_pd2")) &
         tm_same(st_matrix("TM_i"), st_matrix("TM_id"))
    tm_ok("case " + c + ": determinism, two calls give bit-identical newbn, Lambdas, Phis and info", ok)
}

// ---- check 4: block-order invariance ----------------------------------------------------------------
void tm_order(string scalar c, real scalar K)
{
    external real matrix TM_SIG
    external real matrix TM_FI
    external real scalar TM_DN, TM_TH
    string scalar tA, tB, wl
    string rowvector indA, facA, facB, fn, linesA, linesB, itA, itB, blkk
    real colvector sA, sB
    real rowvector fiA, fiB, bA, bB, dtk, dLk
    real matrix BC, LamA, PsiA, RA, mLA, mCA, mRA, LamB, PsiB, RB, mLB, mCB, mRB, IA, IB, Ak, Bk, Lk, Tk
    real matrix PEA, PEB, Pm
    real scalar dsig, bsig, dth, dnn, k, kk, i, j, ident, ratio, ncell, dA, dt, dPsi, m, nbx, tabs
    real scalar dLmax, dPhiMax, dPsiMax, bL, bPhi, bPsi, psiE, fnorm
    string matrix stA, stB

    fn = ("F1", "F2", "F3", "F4")
    BC = (1, 2 \ 3, 4)
    tA = tm_fit(c, 1, K, "TM_bnA")
    if (tA == "") {
        tm_ok("check 4 " + c + ": fit in block order 1", 0)
        return
    }
    sA  = TM_SIG
    fiA = TM_FI
    dth = TM_TH
    dnn = TM_DN
    tB  = tm_fit(c, 2, K, "TM_bnB")
    if (tB == "") {
        tm_ok("check 4 " + c + ": fit in block order 2", 0)
        return
    }
    sB  = TM_SIG
    fiB = TM_FI
    linesA = tm_split(tA)
    linesB = tm_split(tB)
    facA   = tokens(substr(linesA[1], 8, .))
    facB   = tokens(substr(linesB[1], 8, .))
    indA   = tokens(substr(linesA[2], 5, .))
    tm_ok("check 4 " + c + ": the two texts have the factor lines F1 F2 F3 F4 and F3 F4 F1 F2",
          invtokens(facA) == "F1 F2 F3 F4" & invtokens(facB) == "F3 F4 F1 F2")

    bsig = 10 * 1e-11 * (1 + max((dth, TM_TH))) * max((dnn, TM_DN))
    dsig = max(abs(sA - sB))
    printf("{txt}  check 4 %s: sigma-hat max diff %9.2e (bound %9.2e), T3 %14.10f vs %14.10f, df %g vs %g\n",
           c, dsig, bsig, fiA[1], fiB[1], fiA[2], fiB[2])
    tm_ok("check 4 " + c + ": the two orders give the same sigma-hat", !missing(bsig) & dsig <= bsig)
    tm_ok("check 4 " + c + ": T3 equal to 1e-8 relative", abs(fiA[1] - fiB[1]) <= 1e-8 * (1 + abs(fiA[1])))
    tm_ok("check 4 " + c + ": df equal exactly", fiA[2] == fiB[2])

    dwlsmv_m11_efa_rotate_mb("TM_bnA", tA, "F1 F2 | F3 F4", ".0001 .0001", "", "TM_nbA", "TM_lA", "TM_pA", "TM_iA")
    dwlsmv_m11_efa_rotate_mb("TM_bnB", tB, "F3 F4 | F1 F2", ".0001 .0001", "", "TM_nbB", "TM_lB", "TM_pB", "TM_iB")
    tm_sol(st_matrix("TM_nbA"), st_matrixcolstripe("TM_nbA"), indA, facA, LamA, PsiA, RA, mLA, mCA, mRA)
    tm_reorder(LamA, PsiA, mLA, mCA, facA, fn)
    tm_sol(st_matrix("TM_nbB"), st_matrixcolstripe("TM_nbB"), indA, facB, LamB, PsiB, RB, mLB, mCB, mRB)
    tm_reorder(LamB, PsiB, mLB, mCB, facB, fn)
    IA = st_matrix("TM_iA")
    IB = st_matrix("TM_iB")
    for (k = 1; k <= 2; k++) {
        printf("{txt}  check 4 %s: order 1 b%g Q %12.8f atbest %g; order 2 b%g Q %12.8f atbest %g\n",
               c, k, IA[k, 5], IA[k, 4], k, IB[k, 5], IB[k, 4])
    }
    tm_ok("check 4 " + c + ": each block's best Q is the same in both orders (production's same-minimum tolerance)",
          abs(IA[1, 5] - IB[2, 5]) <= 1e-8 + 1e-6 * abs(IA[1, 5]) & abs(IA[2, 5] - IB[1, 5]) <= 1e-8 + 1e-6 * abs(IA[2, 5]))

    // rotated results: the first-order bounds from the measured differences of the two fits
    dtk = J(1, 2, .)
    dLk = J(1, 2, .)
    dPsi = 0
    stA = st_matrixcolstripe("TM_bnA")
    stB = st_matrixcolstripe("TM_bnB")
    for (k = 1; k <= 2; k++) {
        blkk = (k == 1 ? ("F1", "F2") : ("F3", "F4"))
        Ak = tm_A("TM_bnA", indA, blkk, itA)
        Bk = tm_A("TM_bnB", indA, blkk, itB)
        Lk = st_matrix("TM_lA" + strofreal(k))
        Tk = tm_Tfrom(Lk, Ak)
        dA = sqrt(sum((Ak - Bk) :^ 2))
        dtk[k] = tm_dtb(Bk, Tk, 1e-4, IB[3 - k, 6])
        dLk[k] = 2 * tm_dLb(Lk, Tk, dA, dtk[k])
        printf("{txt}  check 4 %s: block %g dA %9.2e, dT bound %9.2e, dL bound x2 %9.2e\n", c, k, dA, dtk[k], dLk[k])
    }
    tm_ok("check 4 " + c + ": the Hessian is positive definite at both blocks' solutions", !missing(dtk[1]) & !missing(dtk[2]))
    if (missing(dtk[1]) | missing(dtk[2])) {
        return
    }
    // the measured difference of the unrotated cross covariances (by key), for the Psi_kl bound
    bA = st_matrix("TM_bnA")
    bB = st_matrix("TM_bnB")
    psiE = 0
    for (i = 1; i <= 2; i++) {
        for (j = 3; j <= 4; j++) {
            k  = tm_col(stA, "/", "cov(" + fn[i] + "," + fn[j] + ")")
            if (k == 0) {
                k = tm_col(stA, "/", "cov(" + fn[j] + "," + fn[i] + ")")
            }
            kk = tm_col(stB, "/", "cov(" + fn[i] + "," + fn[j] + ")")
            if (kk == 0) {
                kk = tm_col(stB, "/", "cov(" + fn[j] + "," + fn[i] + ")")
            }
            if (k == 0 | kk == 0) {
                tm_ok("check 4 " + c + ": the cross covariance " + fn[i] + "," + fn[j] + " has a row in both bn", 0)
                return
            }
            dPsi = max((dPsi, abs(bA[k] - bB[kk])))
            psiE = psiE + bA[k]^2
        }
    }
    psiE = sqrt(psiE)

    ident = tm_alignall("check 4 " + c, LamB, PsiB, LamA, mLA, BC)
    printf("{txt}  check 4 %s: the order-2 solution aligned to the order-1 solution is the identity: %g (printed)\n", c, ident)
    dLmax = 0
    for (i = 1; i <= rows(LamA); i++) {
        for (j = 1; j <= 4; j++) {
            if (mLA[i, j]) {
                dLmax = max((dLmax, abs(LamA[i, j] - LamB[i, j])))
            }
        }
    }
    bL = max(dLk)
    tm_ok("check 4 " + c + ": rotated loadings equal up to sign and within-block permutation (max diff " + strofreal(dLmax, "%9.2e") +
          ", bound " + strofreal(bL, "%9.2e") + ")", dLmax <= bL)
    dPhiMax = max((abs(PsiA[1, 2] - PsiB[1, 2]), abs(PsiA[3, 4] - PsiB[3, 4])))
    bPhi    = 2 * 2 * sqrt(2) * max(dtk)
    tm_ok("check 4 " + c + ": each block's Phi equal (max diff " + strofreal(dPhiMax, "%9.2e") + ", bound " + strofreal(bPhi, "%9.2e") + ")",
          dPhiMax <= bPhi)
    dPsiMax = 0
    for (i = 1; i <= 2; i++) {
        for (j = 3; j <= 4; j++) {
            dPsiMax = max((dPsiMax, abs(PsiA[i, j] - PsiB[i, j])))
        }
    }
    bPsi = 2 * ((dtk[1] * sqrt(2) + sqrt(2) * dtk[2]) * psiE + dPsi * 2)
    tm_ok("check 4 " + c + ": cross-block covariances equal (max diff " + strofreal(dPsiMax, "%9.2e") + ", bound " + strofreal(bPsi, "%9.2e") + ")",
          dPsiMax <= bPsi)
    tm_ok("check 4 " + c + ": the bounds are below the non-vacuity cap 1e-3", bL < 1e-3 & bPhi < 1e-3 & bPsi < 1e-3)
}

// ---- check 5, the oracle: the anchored CFA through the public ado against the Mata echelon fit --------
// call right after tm_main(c) (TM_FI is that case's hand fit) and after the public dwlsmv call
void tm_cfacmp(string scalar c)
{
    external real matrix TM_FI
    real rowvector pub, TF
    string rowvector nm
    real scalar j

    TF  = TM_FI
    pub = (st_numscalar("e(T3)"), st_numscalar("e(df_T3)"), st_numscalar("e(rmsea_s)"),
           st_numscalar("e(cfi_s)"), st_numscalar("e(tli_s)"))
    nm  = ("T3", "df", "rmsea", "cfi", "tli")
    printf("{txt}  check 5 %s: public CFA T3 %14.10f df %g rmsea %9.6f cfi %9.6f tli %9.6f\n", c, pub[1], pub[2], pub[3], pub[4], pub[5])
    printf("{txt}  check 5 %s: Mata echelon  T3 %14.10f df %g rmsea %9.6f cfi %9.6f tli %9.6f\n", c, TF[1], TF[2], TF[3], TF[4], TF[5])
    tm_ok("check 5 " + c + ": the anchored CFA's df equals the echelon fit's exactly", pub[2] == TF[2])
    for (j = 1; j <= 5; j++) {
        if (j == 2) {
            continue
        }
        tm_ok("check 5 " + c + ": the anchored CFA's " + nm[j] + " equals the echelon fit's to 1e-8 x (1 + |value|)",
              abs(pub[j] - TF[j]) <= 1e-8 * (1 + abs(TF[j])))
    }
}

// ---- check 1 -----------------------------------------------------------------------------------------
void tm_c1(string scalar canon, real scalar K)
{
    string scalar out, inad0
    string rowvector nm, loc0
    real matrix inf
    real scalar j, ok

    out = tm_fit_esem(canon, "F1 F2", K, "TM_b1")
    if (out == "") {
        tm_ok("check 1: the esem_i fit", 0)
        return
    }
    nm = ("rot_starts", "rot_converged", "rot_minima", "rot_atbest", "rot_Q", "rot_gpnorm", "rot_eps", "rot_gap")
    dwlsmv_m11_efa_rotate("TM_b1", out, "", "", "TM_o_nb", "TM_o_l", "TM_o_p", "F1 F2")
    loc0 = J(1, 8, "")
    for (j = 1; j <= 8; j++) {
        loc0[j] = st_local(nm[j])
    }
    inad0 = st_local("rot_inadm")
    dwlsmv_m11_efa_rotate_mb("TM_b1", out, "F1 F2", "", "", "TM_m_nb", "TM_m_l", "TM_m_p", "TM_m_i")
    inf = st_matrix("TM_m_i")
    tm_ok("check 1: info is 1 x 8", rows(inf) == 1 & cols(inf) == 8)
    ok = 1
    for (j = 1; j <= 8; j++) {
        if (strofreal(inf[1, j], "%21.0g") != loc0[j]) {
            printf("{err}    info column %g: %s against the local %s\n", j, strofreal(inf[1, j], "%21.0g"), loc0[j])
            ok = 0
        }
    }
    tm_ok("check 1: info equals the rot_* locals (same %21.0g text)", ok)
    tm_ok("check 1: rot_inadm equal", st_local("rot_inadm") == inad0)
    tm_ok("check 1: newbn values equal bit for bit", tm_same(st_matrix("TM_o_nb"), st_matrix("TM_m_nb")))
    tm_ok("check 1: newbn stripe equal", tm_samestr(st_matrixcolstripe("TM_o_nb"), st_matrixcolstripe("TM_m_nb")))
    tm_ok("check 1: Lambda equal bit for bit", tm_same(st_matrix("TM_o_l"), st_matrix("TM_m_l1")))
    tm_ok("check 1: Lambda stripes equal",
          tm_samestr(st_matrixrowstripe("TM_o_l"), st_matrixrowstripe("TM_m_l1")) &
          tm_samestr(st_matrixcolstripe("TM_o_l"), st_matrixcolstripe("TM_m_l1")))
    tm_ok("check 1: Phi equal bit for bit", tm_same(st_matrix("TM_o_p"), st_matrix("TM_m_p1")))
    tm_ok("check 1: Phi stripes equal",
          tm_samestr(st_matrixrowstripe("TM_o_p"), st_matrixrowstripe("TM_m_p1")) &
          tm_samestr(st_matrixcolstripe("TM_o_p"), st_matrixcolstripe("TM_m_p1")))
    // non-vacuity: the table has an outside factor and a path that the rotation moves
    tm_ok("check 1: non-vacuity, the rotated e(b) has the path G:F1 and the outside loading y7:G",
          tm_col(st_matrixcolstripe("TM_m_nb"), "G", "F1") > 0 & tm_col(st_matrixcolstripe("TM_m_nb"), "y7", "G") > 0)
    tm_ok("check 1: non-vacuity, the rotation moved the path G <- F1 (differs from the unrotated by more than 1e-3)",
          abs(st_matrix("TM_m_nb")[tm_col(st_matrixcolstripe("TM_m_nb"), "G", "F1")] -
              st_matrix("TM_b1")[tm_col(st_matrixcolstripe("TM_b1"), "G", "F1")]) > 1e-3)
}

// ---- check 6: loop mechanics, 7: timing --------------------------------------------------------------
void tm_errcall(real scalar k)
{
    external string scalar TM_canon

    if (k == 1) {
        dwlsmv_m11_efa_rotate_mb("TM_bnf", TM_canon, "F1 F2 | | F3 F4", "", "", "TM_e", "TM_el", "TM_ep", "TM_ei")
    }
    else if (k == 2) {
        dwlsmv_m11_efa_rotate_mb("TM_bnf", TM_canon, "| F1 F2", "", "", "TM_e", "TM_el", "TM_ep", "TM_ei")
    }
    else if (k == 3) {
        dwlsmv_m11_efa_rotate_mb("TM_bnf", TM_canon, "F1 F2 |", "", "", "TM_e", "TM_el", "TM_ep", "TM_ei")
    }
    else if (k == 4) {
        dwlsmv_m11_efa_rotate_mb("TM_bnf", TM_canon, "F1 F2 | F3 F4", ".001 .002 .003", "", "TM_e", "TM_el", "TM_ep", "TM_ei")
    }
    else if (k == 5) {
        dwlsmv_m11_efa_rotate_mb("TM_bnf", TM_canon, "F1 F2 | F3 F4", "-1 .", "", "TM_e", "TM_el", "TM_ep", "TM_ei")
    }
    else if (k == 6) {
        dwlsmv_m11_efa_rotate_mb("TM_bnf", TM_canon, "F1 F2 | F3 F4", ". -1", "", "TM_e", "TM_el", "TM_ep", "TM_ei")
    }
    else if (k == 7) {
        dwlsmv_m11_efa_rotate_mb("TM_bnf", TM_canon, "F1 F2 | F3 F4", "0 .", "", "TM_e", "TM_el", "TM_ep", "TM_ei")
    }
    else if (k == 8) {
        dwlsmv_m11_efa_rotate_mb("TM_bnf", TM_canon, "F1 F2 | F3 F4", "x .", "", "TM_e", "TM_el", "TM_ep", "TM_ei")
    }
    else if (k == 9) {
        dwlsmv_m11_efa_rotate_mb("TM_bnf", TM_canon, "F1 F2 | F3 F4", "", "0", "TM_e", "TM_el", "TM_ep", "TM_ei")
    }
    else if (k == 10) {
        dwlsmv_m11_efa_rotate_mb("TM_bnf", TM_canon, "F1 F2 | F3 F4", "", "abc", "TM_e", "TM_el", "TM_ep", "TM_ei")
    }
}

// mbf data in memory. Fits mbf (TM_bnf, TM_canon) and the m = 1 case (TM_bn1); 6a, 6b, 7
void tm_mech(real scalar K)
{
    external string scalar TM_canon
    external real scalar TM_N, TM_NF
    string scalar t1
    string rowvector ind, fac, ind1, fac1, lines
    real matrix TI, TJ, A, L1, Ph, Lam, Psi, R, mL, mC, mR
    real rowvector b
    real scalar k, q, sec, eps1, sA

    TM_canon = tm_fit("mbf", 1, K, "TM_bnf")
    if (TM_canon == "") {
        tm_ok("check 6: the mbf hand fit", 0)
        return
    }
    // 6a: eps per block
    dwlsmv_m11_efa_rotate_mb("TM_bnf", TM_canon, "F1 F2 | F3 F4", "", "", "TM_a", "TM_al", "TM_ap", "TM_ai")
    TI = st_matrix("TM_ai")
    tm_ok("check 6a: epslist empty gives eps 1e-4 in both m = 2 blocks (Mplus's rule by each block's m)",
          abs(TI[1, 7] - 1e-4) <= 1e-15 & abs(TI[2, 7] - 1e-4) <= 1e-15)
    dwlsmv_m11_efa_rotate_mb("TM_bnf", TM_canon, "F1 F2 | F3 F4", ".001 .", "", "TM_a", "TM_al", "TM_ap", "TM_ai")
    TJ = st_matrix("TM_ai")
    tm_ok("check 6a: epslist .001 . gives .001 then 1e-4", abs(TJ[1, 7] - .001) <= 1e-15 & abs(TJ[2, 7] - 1e-4) <= 1e-15)
    tm_ok("check 6a: block 2 is unchanged by block 1's eps (the blocks are rotated independently)",
          tm_same(TI[2, .], TJ[2, .]))

    // 6b: an m = 1 block, "F1 | F3 F4" on the mbf data
    t1 = tm_fit("m1", 1, K, "TM_bn1")
    if (t1 == "") {
        tm_ok("check 6b: the m = 1 hand fit (F1 on y1-y6, F3 F4 on y7-y12) runs", 0)
    }
    else {
        tm_ok("check 6b: the m = 1 hand fit runs and converged", 1)
        lines = tm_split(t1)
        fac1  = tokens(substr(lines[1], 8, .))
        ind1  = tokens(substr(lines[2], 5, .))
        dwlsmv_m11_efa_rotate_mb("TM_bn1", t1, "F1 | F3 F4", "", "", "TM_m1nb", "TM_m1l", "TM_m1p", "TM_m1i")
        TI = st_matrix("TM_m1i")
        A  = tm_A("TM_bn1", ind1, ("F1"), ind)
        L1 = st_matrix("TM_m1l1")
        Ph = st_matrix("TM_m1p1")
        eps1 = TI[1, 7]
        printf("{txt}  check 6b: block 1 (m = 1) info %s; eps %g is what dwlsmv_m11_efa_rotate_mb() chose for m = 1 (spec silent: Mplus's rule is stated for m >= 2)\n",
               invtokens(strofreal(TI[1, .])), eps1)
        tm_ok("check 6b: block 1 info is (1, 1, 1, 1, Q, 0, eps, .)",
              TI[1, 1] == 1 & TI[1, 2] == 1 & TI[1, 3] == 1 & TI[1, 4] == 1 & TI[1, 6] == 0 & missing(TI[1, 8]) & !missing(TI[1, 5]))
        tm_ok("check 6b: block 1 Lambda is A with the sign rule (reflected to a positive sum), exactly",
              tm_same(L1, (sum(A) < 0 ? -A : A)) & colsum(L1) > 0 & rows(L1) == 6 & cols(L1) == 1)
        tm_ok("check 6b: block 1 Phi is 1", tm_same(Ph, 1))
        tm_ok("check 6b: block 1 Q equals the independent product form at the reported eps to 1e-12 relative",
              abs(TI[1, 5] - tm_q(L1, eps1)) <= 1e-12 * abs(TI[1, 5]))
        tm_ok("check 6b: block 2 (m = 2) has 30 starts and eps 1e-4", TI[2, 1] == 30 & abs(TI[2, 7] - 1e-4) <= 1e-15)
        tm_ok("check 6b: the posted e(b) has no variance column for F1", tm_col(st_matrixcolstripe("TM_m1nb"), "/", "var(F1)") == 0)
        tm_sol(st_matrix("TM_m1nb"), st_matrixcolstripe("TM_m1nb"), ind1, fac1, Lam, Psi, R, mL, mC, mR)
        tm_sigcheck("m = 1 case", "TM_bn1", "TM_m1nb", ind1, fac1, ("TM_m1p1", "TM_m1p2"), 1)
    }

    // 7: timing, reported
    for (k = 1; k <= 3; k++) {
        timer_clear(99)
        timer_on(99)
        dwlsmv_m11_efa_rotate_mb("TM_bnf", TM_canon, "F1 F2 | F3 F4", "", "", "TM_a", "TM_al", "TM_ap", "TM_ai")
        timer_off(99)
        printf("{txt}  check 7 (timing, not asserted): mbf, dwlsmv_m11_efa_rotate_mb() call %g: %9.3f seconds\n", k, timer_value(99)[1])
    }
}

// ---- check 8 (main session, 2026-12-18, owner's request): key 5 across blocks on an EXACT tie -------
// No D8 fit ties in keys 1-4, and a geomin run cannot hold one (identical columns drive T to
// singular), so the tie is built by hand as in test_esem_rotate.do check 3: block 2 (F3 F4) at
// T0 = I with identical loading columns, Phi = I, so keys 1-4 tie exactly and key 5 decides. Its
// rows come from PRODUCTION's dwlsmv_m11_efa_key5rows() (the function dwlsmv_m11_efa_rot1() calls);
// the order from dwlsmv_geomin_post(). The table's outside factors in the factor line's order:
// F1 F2 (block 1, earlier) and G (no block). B_oe = 0 (tied), so Psi_oe decides. Expected orders
// worked out by hand from spec Module 12 key 5 (lexicographic maximum, columns read down their rows):
// rows G, F1, F2 with Psi_oe G (.2, .2), F1 (.1, .3), F2 (.3, .1): F4 first; rows G, F2, F1: F3 first.
real matrix tm_k5post(real matrix A, real matrix Q0, real rowvector ke)
{
    real matrix L, Tb

    dwlsmv_geomin_post(A, I(2), J(cols(ke), 2, 0), Q0[ke, .], 1, L, Tb)
    return(Tb)
}

void tm_key5tie()
{
    string rowvector outf
    real matrix A, Q0, Qg, Qs, swap, Tb, Tb2
    real rowvector ke, ke2

    outf = ("F1", "F2", "G")
    A    = (.7, .7 \ .6, .6 \ .5, .5 \ .4, .4)
    Q0   = (.1, .3 \ .3, .1 \ .2, .2)
    swap = (0, 1 \ 1, 0)

    // the tie is exact in keys 1-4 (non-vacuity: without key 5 data nothing decides)
    tm_ok("check 8: block 2's columns tie exactly in keys 1-4 (tiekeys 0)",
          dwlsmv_geomin_tiekeys(A, I(2)) == 0)

    // (a) block 1 declared F1 F2: rows G, F1, F2; F4 first
    ke = dwlsmv_m11_efa_key5rows(outf, ("F1", "F2"), J(1, 0, ""))
    tm_ok("check 8a: key 5 rows with efa(F1 F2) earlier are G, F1, F2 (3, 1, 2)", tm_same(ke, (3, 1, 2)))
    Tb = tm_k5post(A, Q0, ke)
    tm_ok("check 8a: efa(F1 F2) earlier, key 5 puts F4 first", tm_same(Tb, swap))

    // (b) block 1 declared F2 F1: rows G, F2, F1; F3 first; the declared order decides
    ke2 = dwlsmv_m11_efa_key5rows(outf, ("F2", "F1"), J(1, 0, ""))
    tm_ok("check 8b: key 5 rows with efa(F2 F1) earlier are G, F2, F1 (3, 2, 1)", tm_same(ke2, (3, 2, 1)))
    Tb2 = tm_k5post(A, Q0, ke2)
    tm_ok("check 8b: efa(F2 F1) earlier, key 5 keeps F3 first", tm_same(Tb2, I(2)))
    tm_ok("check 8b: the two declared orders give different block 2 orders", !tm_same(Tb, Tb2))

    // (c) the factors in no block come FIRST: G untied (.15, .25) decides F4 first even with
    // efa(F2 F1), whose rows alone would keep F3 first
    Qg = Q0
    Qg[3, .] = (.15, .25)
    tm_ok("check 8c: G (no block) is read before the earlier block: F4 first under efa(F2 F1)",
          tm_same(tm_k5post(A, Qg, ke2), swap))

    // (d) a LATER block is never read: F1 F2 later, rows G only (tied), so swapping their rows
    // changes nothing, and the order stays as given
    ke = dwlsmv_m11_efa_key5rows(outf, J(1, 0, ""), ("F1", "F2"))
    tm_ok("check 8d: with F1 F2 in a later block the key 5 rows are G only (3)", tm_same(ke, 3))
    Qs = Q0[(2, 1, 3), .]
    tm_ok("check 8d: a later block's rows do not move the order",
          tm_same(tm_k5post(A, Q0, ke), I(2)) & tm_same(tm_k5post(A, Qs, ke), I(2)))

    // (e) one block (K = 1): every outside factor, in the factor line's order
    tm_ok("check 8e: no other block, the key 5 rows are 1..no (release C)",
          tm_same(dwlsmv_m11_efa_key5rows(outf, J(1, 0, ""), J(1, 0, "")), (1, 2, 3)))
}

// (f) no outside factor: select() gives outf 0 x 0 for a one-factor table (rc 3202 before the fix,
// found by tools/esem_k1_dump.do). Its own function, CALLED UNDER capture at the Stata level, so a
// regression is a failed check on the return code, not a stop of this file (kill mode); the result
// goes to an external for the shape check
void tm_k5empty()
{
    external real matrix TM_K5E

    TM_K5E = dwlsmv_m11_efa_key5rows(J(0, 0, ""), J(1, 0, ""), J(1, 0, ""))
}

// ---- check 9 (D15a review, 2026-12-20): the key 5 data the LOOP hands to dwlsmv_geomin() ------------------
// Check 8 tests the row function alone. Here dwlsmv_geomin() is a stub (defined below, at the Stata level) that
// returns A unrotated (T = I) and records its B_oe and Psi_oe arguments, so the rows dwlsmv_m11_efa_rotloop()
// and dwlsmv_m11_efa_rot1() choose (earlier and later blocks, the factors in no block) are read directly. A real
// geomin run cannot hold the exact tie under which key 5 acts (check 8). The table is written by hand: factor
// line F1 F2 G F3 F4 H F5 F6 (outside factors between the blocks), H:Fi = i/10, cov(G,Fi) = i/100 and
// cov(Fi,Fj) = (10 i + j)/1000 for i < j, so every entry names its own row and column.
string scalar tm_k5row(real rowvector r)
{
    return(invtokens(strofreal(r, "%9.0g")))
}

void tm_k5loop(string scalar fac, string scalar blocks)
{
    external string colvector TM_K5
    string rowvector fl, bl, it
    string matrix stp
    real rowvector b
    real scalar i, j, k

    TM_K5 = J(0, 1, "")
    fl    = tokens(fac)
    bl    = tm_split(subinstr(blocks, "|", ";"))
    stp   = J(0, 2, "")
    b     = J(1, 0, .)
    for (k = 1; k <= cols(bl); k++) {
        it = ("y" + strofreal(2 * k - 1), "y" + strofreal(2 * k))
        for (i = 1; i <= 2; i++) {
            for (j = 1; j <= 2; j++) {
                stp = stp \ (it[i], tokens(bl[k])[j])
                b   = b, (i == j ? .7 : .1)
            }
        }
    }
    for (i = 1; i <= 2 * cols(bl); i++) {
        if (anyof(fl, "H")) {
            stp = stp \ ("H", "F" + strofreal(i)) \ ("/", "cov(G,F" + strofreal(i) + ")")
            b   = b, i / 10, i / 100
        }
        for (j = i + 1; j <= 2 * cols(bl); j++) {
            stp = stp \ ("/", "cov(F" + strofreal(i) + ",F" + strofreal(j) + ")")
            b   = b, (10 * i + j) / 1000
        }
    }
    st_matrix("TM_k5b", b)
    st_matrixcolstripe("TM_k5b", stp)
    dwlsmv_m11_efa_rotate_mb("TM_k5b", "factor " + fac + ";" + tm_indl(2 * cols(bl)), blocks, "", "",
                             "TM_k5n", "TM_k5l", "TM_k5p", "TM_k5i")
}

void tm_k5expect(string scalar lbl, string colvector want)
{
    external string colvector TM_K5

    tm_ok(lbl + " (got " + invtokens(TM_K5', " / ") + ")", tm_samestr(TM_K5, want))
}

end

capture program drop tm_case
program tm_case
    args c
    import delimited using "fixtures/data/esem_mb_`c'.csv", clear varnames(1) delimiters(",")
    capture noisily mata: tm_main("`c'", 4)
    if _rc {
        display as error "  case `c': tm_main aborted, rc " _rc "; the case FAILS"
        mata: TM_N = TM_N + 1
        mata: TM_NF = TM_NF + 1
    }
end

capture program drop tm_cfa
program tm_cfa
    args c opts
    capture noisily quietly dwlsmv (F1 -> y1-y6) (F2 -> y2-y6) (F3 -> y7-y12) (F4 -> y8-y12), `opts' metric(unitvariance)
    if _rc {
        display as error "  check 5 `c': the anchored CFA through the ado failed, rc " _rc "; FAILS"
        mata: TM_N = TM_N + 1
        mata: TM_NF = TM_NF + 1
        exit
    }
    capture noisily mata: tm_cfacmp("`c'")
    if _rc {
        display as error "  check 5 `c': tm_cfacmp aborted, rc " _rc "; FAILS"
        mata: TM_N = TM_N + 1
        mata: TM_NF = TM_NF + 1
    }
end

capture program drop tm_order_case
program tm_order_case
    args c
    import delimited using "fixtures/data/esem_mb_`c'.csv", clear varnames(1) delimiters(",")
    capture noisily mata: tm_order("`c'", 4)
    if _rc {
        display as error "  check 4 `c': tm_order aborted, rc " _rc "; FAILS"
        mata: TM_N = TM_N + 1
        mata: TM_NF = TM_NF + 1
    }
end

display as text "2, 3, 5, 6d, 6e. the four exogenous D8 cases: lavaan and Mplus by key, joint against loop, sigma carried, determinism"
tm_case mbf
tm_cfa mbf "cov(F1*F2@0 F3*F4@0)"
tm_case mbz
tm_case mbi
tm_case mbr
tm_cfa mbr "cov(F1*F2@0 F3*F4@0 e.y2*e.y8)"

display as text "4. block-order invariance"
tm_order_case mbf
tm_order_case mbi
tm_order_case mbr

display as text "1. K = 1 through the multi-block entry point (C5 case esem_i)"
import delimited using "fixtures/data/esem_i.csv", clear varnames(1) delimiters(",")
capture noisily _dwlsmv_translate , paths((F1 F2 -> y1-y6) (G -> y7-y9) (G <- F1 F2)) semopts() metric(unitvariance) efa(F1 F2)
if _rc {
    display as error "  check 1: _dwlsmv_translate rc " _rc "; FAILS"
    mata: TM_N = TM_N + 1
    mata: TM_NF = TM_NF + 1
}
else {
    local canon `"`r(canon)'"'
    capture noisily mata: tm_c1(st_local("canon"), 4)
    if _rc {
        display as error "  check 1: tm_c1 aborted, rc " _rc "; FAILS"
        mata: TM_N = TM_N + 1
        mata: TM_NF = TM_NF + 1
    }
}

display as text "6, 7. loop mechanics, error paths (rc 3498 exactly), timing"
import delimited using "fixtures/data/esem_mb_mbf.csv", clear varnames(1) delimiters(",")
capture noisily mata: tm_mech(4)
if _rc {
    display as error "  check 6: tm_mech aborted, rc " _rc "; FAILS"
    mata: TM_N = TM_N + 1
    mata: TM_NF = TM_NF + 1
}
* the output arguments of dwlsmv_m11_efa_rotate_mb() are Stata matrix NAMES (strings): no shape trap
*
local nerr 0
forvalues k = 1/10 {
    capture mata: tm_errcall(`k')
    if _rc != 3498 {
        display as error "  check 6c.`k': rc " _rc ", want 3498"
        local ++nerr
    }
    else {
        display as text "  check 6c.`k': rc 3498"
    }
    mata: TM_N = TM_N + 1
}
mata: TM_NF = TM_NF + `nerr'

display as text "8. key 5 across blocks on a constructed exact tie (both declared orders of the earlier block)"
capture noisily mata: tm_key5tie()
if _rc {
    display as error "  check 8: tm_key5tie aborted, rc " _rc "; FAILS"
    mata: TM_N = TM_N + 1
    mata: TM_NF = TM_NF + 1
}
mata: TM_K5E = J(9, 9, .)
capture noisily mata: tm_k5empty()
local rc8f = _rc
mata: tm_ok("check 8f: no outside factor (outf 0 x 0, as select() gives it): the call returns rc 0 (got " + st_local("rc8f") + ")", `rc8f' == 0)
mata: tm_ok("check 8f: and its key 5 rows are 1 x 0", rows(TM_K5E) == 1 & cols(TM_K5E) == 0)

display as text "9. the key 5 data the loop hands to dwlsmv_geomin(), read by a stub"
* the stub and every caller are dropped first: a function in memory is found before the library, and a loaded caller
* keeps the routine it was linked to
foreach f in dwlsmv_geomin dwlsmv_m11_efa_rot1 dwlsmv_m11_efa_rotloop dwlsmv_m11_efa_rotate_mb {
    capture mata: mata drop `f'()
}
mata: TM_K5 = J(0, 1, "")
mata:
real matrix dwlsmv_geomin(real matrix A, real scalar eps, real scalar nstart, real matrix Phi, real rowvector info,
                          | real scalar maxit, real matrix Tf, real matrix Boe, real matrix Poe)
{
    external string colvector TM_K5
    string scalar s
    real scalar i

    s = (args() < 8 ? "none" : strofreal(rows(Boe)) + " rows")
    if (args() >= 9) {
        for (i = 1; i <= rows(Boe); i++) {
            s = s + "; " + tm_k5row(Boe[i, .]) + ", " + tm_k5row(Poe[i, .])
        }
    }
    TM_K5 = TM_K5 \ s
    Phi   = I(cols(A))
    info  = (1, 1, 1, 1, 0, 0, eps, .)
    Tf    = I(cols(A))
    return(A)
}
end
* rows of key 5: the factors in no block (G, H), then the earlier blocks' factors in efa() order; per row the paths
* B_oe, then the covariances Psi_oe, with the block's two factors
* Block 1 is declared efa(F2 F1): once rotated, its first column (here the table's F1, since the stub does not rotate)
* carries the name F2, so the row read first, F2's, holds .013 .014. Reading F1 first would give .023 .024 first
capture noisily mata: tm_k5loop("F1 F2 G F3 F4 H F5 F6", "F2 F1 | F3 F4 | F5 F6")
local rc9 = _rc
mata: tm_ok("check 9a: the loop runs over three hand-written blocks, rc 0 (got " + st_local("rc9") + ")", `rc9' == 0)
#delimit ;
mata: tm_k5expect("check 9a: block 1 reads G and H only; block 2 also F2, F1; block 3 also F2, F1, F3, F4",
    ("2 rows; 0 0, .01 .02; .1 .2, 0 0" \
     "4 rows; 0 0, .03 .04; .3 .4, 0 0; 0 0, .013 .014; 0 0, .023 .024" \
     "6 rows; 0 0, .05 .06; .5 .6, 0 0; 0 0, .015 .016; 0 0, .025 .026; 0 0, .035 .036; 0 0, .045 .046"));
#delimit cr
* no outside factor: block 1 has only a later block beside it, so key 5 gets no row
capture noisily mata: tm_k5loop("F1 F2 F3 F4", "F1 F2 | F3 F4")
local rc9 = _rc
mata: tm_ok("check 9b: the loop runs over two blocks and no outside factor, rc 0 (got " + st_local("rc9") + ")", `rc9' == 0)
mata: tm_k5expect("check 9b: block 1 gets no key 5 row, block 2 gets F1 and F2", ("0 rows" \ "2 rows; 0 0, .013 .014; 0 0, .023 .024"))
foreach f in dwlsmv_geomin dwlsmv_m11_efa_rot1 dwlsmv_m11_efa_rotloop dwlsmv_m11_efa_rotate_mb {
    capture mata: mata drop `f'()
}
mata: mata mlib index


adopath - "`here'/src/ado"
adopath - "`here'/build"

mata: st_local("nchk", strofreal(TM_N))
mata: st_local("nfail", strofreal(TM_NF))
local npass = `nchk' - `nfail'
display as text _n "test_esem_mb_rotate: `nchk' checks, `npass' passed, `nfail' failed"
if `nfail' {
    display as error "test_esem_mb_rotate: `nfail' failure(s)"
    exit 9
}
display as result "test_esem_mb_rotate: the multi-block rotation loop passes"
exit 0
