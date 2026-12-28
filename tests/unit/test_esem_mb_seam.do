*! Executed under StataMP 18 on 2026-12-18 and it passes (release D, session D10; drafted by a read-only
*! agent, installed and run by the main session). Nothing broke on the first run.
*!
*! The seam check for several efa() blocks: Modules 3, 5 and 6 from HAND-WRITTEN echelon canonical
*! text, with no Module 11 and no rotation in the loop. The eight D8 cases (mbf mbz mbi mbr mbp mbc
*! mbo mbg; fixtures/data/esem_mb_<case>.csv) are fitted at the echelon point and compared with
*! lavaan's multi-block fit (fixtures/expected/lavaan_esem_mb.csv, quantity test, labels df and T3).
*! T3 and df do not depend on the rotation, so the unrotated echelon fit must reproduce them.
*!
*! The echelon text of a case (spec Module 12, ESEM Release D, G-canon; per block): the k-th factor
*! of a block fixed 0 on the block's first k-1 items (the block's items in ind order), every other
*! block loading free; every within-block psi fixed 0 (an exogenous block's covariance, and a
*! predicted block's disturbance covariance: its echelon chart is Psi_kk = I on the disturbance);
*! every factor metric unitvariance (Module 3 expands it to the disturbance variance of a
*! predicted block or of an endogenous outside factor); cross-block covariances free (mbz: fixed 0);
*! paths free; a rescov free. Case table (gen_esem_mb_data.R, gen_esem_mb_lavaan.R):
*!   mbf  b1 F1 F2 y1-y6, b2 F3 F4 y7-y12; four cross covariances free                p 12
*!   mbz  as mbf, the four cross covariances fixed 0                                     p 12
*!   mbi  as mbf, y4 also in b2 (items y4 y7-y12; y4 loads on F1..F4)                    p 12
*!   mbr  as mbf plus rescov y2 y8                                                       p 12
*!   mbp  b2 predicted by b1 (F3,F4 <- F1,F2), no cross covariance                       p 12
*!   mbc  b1 F1 F2 y1-y6, b2 F3 F4 y7-y12, b3 F5 F6 F7 y13-y21; b2 <- b1, b3 <- b2       p 21
*!   mbo  G on y13-y15 outside; b1 <- G (F1,F2 <- G); b2 <- b1; b1, b2 as mbp           p 15
*!   mbg  b1 F1 F2 y1-y6, G on y7-y9, b2 F3 F4 y10-y15; G <- F1,F2; F3,F4 <- G           p 15
*!
*! Checks, per case: dwls_identify / dwls_fit / dwls_inference on the hand text (dwls_fit converged),
*! df equal to lavaan's exactly, T3 equal to lavaan's at 1e-6 abs + 1e-5 rel (spec 7.2's
*! test-statistic tier, as test_esem_canon.do check 4). A fit that does not converge, or a text
*! that dwls_identify() refuses, FAILS the case and says which. Then, for all eight cases (the four
*! predicted ones since D13a, 2026-12-21, written with no line for the disturbance covariances)
*! _dwlsmv_translate on the sem paths followed by dwlsmv_m11_efa_canon(canon, <blocks>)
*! returns the same text as the hand text: the first two lines (factor, ind; for mbo and mbg the
*! same factors in sem's order) and the remaining lines as a set (both sides sorted, so the
*! check does not depend on the order of lines, which Module 3 ignores); for mbz both a fixed 0
*! cross line and an absent line are accepted (whether sem keeps a fixed-0 covariance in its
*! stripe was not read from a run), and the one that matched is printed.
*!
*! Tolerances, fixed before any run (2026-12-18): df exact; T3 1e-6 abs + 1e-5 rel; the text exact
*! as stated above. (N-1)F against lavaan's T is printed, not asserted.
*!
*! The command is distributed, so this builds build/ldwlsmv.mlib from src/mata first (as
*! test_esem_canon.do does). Both adopath entries are removed at the end.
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
* the comparator (not in the library)
capture noisily do "tests/dwlsmv_assert.mata"
if _rc {
    display as error "test_esem_mb_seam: tests/dwlsmv_assert.mata failed to load"
    exit 9
}

global TZ_NFAIL 0
global TZ_NCASE 0
mata: TZ_N = 0

* ---- reference fixture, read before any data replace it (stringcols, comma, strtoreal) ----------
import delimited using "fixtures/expected/lavaan_esem_mb.csv", ///
    clear varnames(1) delimiters(",") stringcols(_all)
mata: TZ_C = st_sdata(., "case")
mata: TZ_Q = st_sdata(., "quantity")
mata: TZ_L = st_sdata(., "label")
mata: TZ_V = strtoreal(st_sdata(., "value"))

* ---- Mata: the hand text of each case, the fit, the translate comparison -------------------------
mata:

string rowvector tz_ys(real scalar a, real scalar b)
{
    string rowvector r
    real scalar j

    r = J(1, 0, "")
    for (j = a; j <= b; j++) {
        r = r, ("y" + strofreal(j))
    }
    return(r)
}

string scalar tz_indl(real scalar n)
{
    return("ind " + invtokens(tz_ys(1, n)))
}

// the lines of ";"-joined text, split by hand (tokens() would split at blanks too)
string rowvector tz_split(string scalar s)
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

// one exploratory block in echelon form: factor k fixed 0 on the block's first k-1 items (items in
// ind order), the others free; metric unitvariance; every within-block psi fixed 0
string rowvector tz_blk(string rowvector fac, string rowvector items)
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

// an outside factor: every loading free, unit variance
string rowvector tz_out(string scalar f, string rowvector items)
{
    string rowvector out
    real scalar j

    out = J(1, 0, "")
    for (j = 1; j <= cols(items); j++) {
        out = out, ("lambda " + f + " " + items[j] + " free")
    }
    return((out, ("metric unitvariance " + f)))
}

// psi lines between fa (earlier in the factor line) and fd (later): psi <later> <earlier>
string rowvector tz_pair(string rowvector fa, string rowvector fd, string scalar st)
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

// beta lines: every factor of `to` predicted by every factor of `from`, free
string rowvector tz_beta(string rowvector to, string rowvector from)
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

// the echelon text of case c, ";"-joined. variant 1 is mbz with the cross lines absent instead of
// fixed 0; for every other case variant 1 is the empty string
string scalar tz_hand(string scalar c, real scalar variant)
{
    string rowvector F12, F34, F567, L
    string scalar st

    F12  = ("F1", "F2")
    F34  = ("F3", "F4")
    F567 = ("F5", "F6", "F7")
    if (variant == 1) {
        if (c != "mbz") {
            return("")
        }
    }
    if (c == "mbf") {
        L = (("factor F1 F2 F3 F4", tz_indl(12)), tz_blk(F12, tz_ys(1, 6)), tz_blk(F34, tz_ys(7, 12)),
             tz_pair(F12, F34, "free"))
    }
    else if (c == "mbz") {
        if (variant == 1) {
            L = (("factor F1 F2 F3 F4", tz_indl(12)), tz_blk(F12, tz_ys(1, 6)), tz_blk(F34, tz_ys(7, 12)))
        }
        else {
            L = (("factor F1 F2 F3 F4", tz_indl(12)), tz_blk(F12, tz_ys(1, 6)), tz_blk(F34, tz_ys(7, 12)),
                 tz_pair(F12, F34, "fixed 0"))
        }
    }
    else if (c == "mbi") {
        L = (("factor F1 F2 F3 F4", tz_indl(12)), tz_blk(F12, tz_ys(1, 6)), tz_blk(F34, ("y4", tz_ys(7, 12))),
             tz_pair(F12, F34, "free"))
    }
    else if (c == "mbr") {
        L = (("factor F1 F2 F3 F4", tz_indl(12)), tz_blk(F12, tz_ys(1, 6)), tz_blk(F34, tz_ys(7, 12)),
             tz_pair(F12, F34, "free"), ("rescov y2 y8 free"))
    }
    else if (c == "mbp") {
        L = (("factor F1 F2 F3 F4", tz_indl(12)), tz_blk(F12, tz_ys(1, 6)), tz_blk(F34, tz_ys(7, 12)),
             tz_beta(F34, F12))
    }
    else if (c == "mbc") {
        L = (("factor F1 F2 F3 F4 F5 F6 F7", tz_indl(21)), tz_blk(F12, tz_ys(1, 6)), tz_blk(F34, tz_ys(7, 12)),
             tz_blk(F567, tz_ys(13, 21)), tz_beta(F34, F12), tz_beta(F567, F34))
    }
    else if (c == "mbo") {
        L = (("factor F1 F2 F3 F4 G", tz_indl(15)), tz_blk(F12, tz_ys(1, 6)), tz_blk(F34, tz_ys(7, 12)),
             tz_out("G", tz_ys(13, 15)), tz_beta(F12, ("G")), tz_beta(F34, F12))
    }
    else if (c == "mbg") {
        L = (("factor F1 F2 F3 F4 G", tz_indl(15)), tz_blk(F12, tz_ys(1, 6)), tz_out("G", tz_ys(7, 9)),
             tz_blk(F34, tz_ys(10, 15)), tz_beta(("G"), F12), tz_beta(F34, ("G")))
    }
    else {
        errprintf("  tz_hand: unknown case %s (test bug)\n", c)
        return("")
    }
    return(invtokens(L, ";"))
}

real scalar tz_get(string scalar c, string scalar q, string scalar l)
{
    external string colvector TZ_C, TZ_Q, TZ_L
    external real colvector TZ_V
    real colvector k

    k = selectindex((TZ_C :== c) :& (TZ_Q :== q) :& (TZ_L :== l))
    if (rows(k) != 1) {
        return(.)
    }
    return(TZ_V[k])
}

// the hand text fitted by Modules 3, 5 and 6; df and T3 against lavaan's. Returns the failures.
real scalar tz_fitcase(string scalar c, real scalar p, real scalar K)
{
    external real scalar TZ_N
    struct dwlsmv_stage1 scalar st
    struct dwlsmv_parmap scalar par
    struct dwlsmv_fit    scalar fit
    string scalar canon
    real matrix Y
    real scalar nf, r, dfx, t3x

    nf  = 0
    dfx = tz_get(c, "test", "df")
    t3x = tz_get(c, "test", "T3")
    if (missing(dfx) | missing(t3x)) {
        printf("{err}  case %s: the fixture has no unique test/df or test/T3 row\n", c)
        return(1)
    }
    canon = subinstr(tz_hand(c, 0), ";", char(10))
    Y     = st_data(., tokens(invtokens(tz_ys(1, p))))
    if (cols(Y) != p) {
        printf("{err}  case %s: the data hold %g of the %g indicators\n", c, cols(Y), p)
        return(1)
    }
    st  = dwls_sample_stats(Y, J(p, 1, K))
    par = dwls_identify(canon, st.map)
    fit = dwls_fit(st, par)
    TZ_N = TZ_N + 1
    if (fit.converged != 1) {
        printf("{err}  case %s: dwls_fit() did not converge on the echelon text\n", c)
        return(1)
    }
    dwls_inference(fit)
    r = dwlsmv_gapratio(fit.T3, t3x, 1e-6, 1e-5)
    printf("{txt}  case %s: p %g, npar %g, df %g vs %g, T3 %14.8f vs %14.8f, ratio %8.2e of the test-statistic tier; (N-1)F %12.6f vs T %12.6f\n",
           c, p, par.npar, fit.T3_df, dfx, fit.T3, t3x, r, (st.N - 1) * fit.fmin, tz_get(c, "test", "T"))
    TZ_N = TZ_N + 1
    if (fit.T3_df != dfx) {
        printf("{err}  case %s: df %g, lavaan %g\n", c, fit.T3_df, dfx)
        nf++
    }
    TZ_N = TZ_N + 1
    if (missing(r)) {
        printf("{err}  case %s: T3 ratio is missing\n", c)
        nf++
    }
    else if (!(r <= 1)) {
        printf("{err}  case %s: T3 ratio %g of the tier\n", c, r)
        nf++
    }
    return(nf)
}

// the first two lines in order, the rest as a set
real scalar tz_same(string rowvector g, string rowvector w)
{
    string colvector gs, ws

    if (cols(g) != cols(w)) {
        return(0)
    }
    if (cols(g) < 3) {
        return(0)
    }
    if (g[1] != w[1]) {
        return(0)
    }
    if (g[2] != w[2]) {
        return(0)
    }
    gs = sort(g[3..cols(g)]', 1)
    ws = sort(w[3..cols(w)]', 1)
    return(all(gs :== ws))
}

// the translate output through the several-block canon function against the hand text. efalist: the
// blocks; facline: the factor line in sem's order, exogenous factors first ("" = the hand text's)
real scalar tz_trans(string scalar c, string scalar canon, string scalar efalist, string scalar facline)
{
    external real scalar TZ_N
    string scalar got, w0, w1
    string rowvector g
    real scalar ok

    TZ_N = TZ_N + 1
    st_local("efamsg", "<unset>")
    st_local("efaout", "<unset>")
    got = dwlsmv_m11_efa_canon(canon, efalist)
    if (st_local("efamsg") != "") {
        printf("{err}  case %s: refused or efamsg not set: '%s'\n", c, st_local("efamsg"))
        return(1)
    }
    if (st_local("efaout") != "1") {
        printf("{err}  case %s: efaout is '%s', want '1'\n", c, st_local("efaout"))
        return(1)
    }
    g  = tz_split(got)
    w0 = tz_hand(c, 0)
    w1 = tz_hand(c, 1)
    if (facline != "") {
        // the same factors in another order: only the line itself is replaced
        if (sort(tokens(facline)', 1) != sort(tokens(tz_split(w0)[1])', 1)) {
            printf("{err}  case %s: the factor line '%s' does not hold the hand text's factors\n", c, facline)
            return(1)
        }
        w0 = facline + substr(w0, strpos(w0, ";"), .)
    }
    ok = tz_same(g, tz_split(w0))
    if (ok) {
        printf("{txt}  case %s: translate + canon equals the hand text (%g lines)\n", c, cols(g))
        return(0)
    }
    if (w1 != "") {
        if (tz_same(g, tz_split(w1))) {
            printf("{txt}  case %s: translate + canon equals the hand text WITHOUT the fixed-0 cross lines (sem dropped them)\n", c)
            return(0)
        }
    }
    printf("{err}  case %s: translate + canon differs from the hand text\n", c)
    printf("{err}    got:  %s\n", got)
    printf("{err}    want: %s\n", w0)
    return(1)
}

end

* ---- one case through Modules 3, 5, 6 -------------------------------------------------------------
capture program drop tz_case
program tz_case
    args c p
    import delimited using "fixtures/data/esem_mb_`c'.csv", clear varnames(1) delimiters(",")
    local nf 1
    capture noisily mata: st_local("nf", strofreal(tz_fitcase("`c'", `p', 4)))
    if _rc {
        display as error "  case `c': the hand text did not run (dwls_identify, dwls_fit or dwls_inference stopped, rc " _rc "); the case FAILS"
        local nf 1
        capture mata: TZ_N = TZ_N + 1
    }
    global TZ_NCASE = ${TZ_NCASE} + 1
    global TZ_NFAIL = ${TZ_NFAIL} + `nf'
end

* ---- translate + canon of one case ---------------------------------------------------------
capture program drop tz_tcase
program tz_tcase
    args c model opts blocks facline
    if "`blocks'" == "" local blocks F1 F2 | F3 F4
    import delimited using "fixtures/data/esem_mb_`c'.csv", clear varnames(1) delimiters(",")
    capture noisily _dwlsmv_translate , paths(`model') semopts(`opts') metric(unitvariance) efa(`blocks')
    if _rc {
        display as error "  case `c': _dwlsmv_translate rc " _rc "; the case FAILS"
        global TZ_NFAIL = ${TZ_NFAIL} + 1
        exit
    }
    local canon `"`r(canon)'"'
    local nf 1
    capture noisily mata: st_local("nf", strofreal(tz_trans("`c'", st_local("canon"), "`blocks'", "`facline'")))
    if _rc {
        display as error "  case `c': tz_trans aborted, rc " _rc "; the case FAILS"
        local nf 1
        capture mata: TZ_N = TZ_N + 1
    }
    global TZ_NFAIL = ${TZ_NFAIL} + `nf'
end

display as text "1. the eight D8 cases: hand echelon text -> dwls_identify / dwls_fit / dwls_inference; df exact, T3 at 1e-6 abs + 1e-5 rel against lavaan"
tz_case mbf 12
tz_case mbz 12
tz_case mbi 12
tz_case mbr 12
tz_case mbp 12
tz_case mbc 21
tz_case mbo 15
tz_case mbg 15

display as text "2. the four exogenous cases: _dwlsmv_translate + dwlsmv_m11_efa_canon equal the hand text"
local pm "(F1 F2 -> y1-y6) (F3 F4 -> y7-y12)"
tz_tcase mbf "`pm'" ""
tz_tcase mbz "`pm'" "cov(F1*F3@0 F1*F4@0 F2*F3@0 F2*F4@0)"
tz_tcase mbi "(F1 F2 -> y1-y6) (F3 F4 -> y4 y7-y12)" ""
tz_tcase mbr "`pm'" "cov(e.y2*e.y8)"

* D13a: written plainly, with no line for the disturbance covariances, which Module 11 frees (O1); an
* absent one would be refused by dwlsmv_m11_efa_canon, so equality here also tests the injection
display as text "3. the four predicted cases, written plainly: translate + canon equal the hand text"
tz_tcase mbp "`pm' (F3 F4 <- F1 F2)" ""
tz_tcase mbc "`pm' (F5 F6 F7 -> y13-y21) (F3 F4 <- F1 F2) (F5 F6 F7 <- F3 F4)" "" "F1 F2 | F3 F4 | F5 F6 F7"
tz_tcase mbo "`pm' (G -> y13-y15) (F1 F2 <- G) (F3 F4 <- F1 F2)" "" "" "factor G F1 F2 F3 F4"
tz_tcase mbg "(F1 F2 -> y1-y6) (G -> y7-y9) (F3 F4 -> y10-y15) (G <- F1 F2) (F3 F4 <- G)" "" "" "factor F1 F2 G F3 F4"

adopath - "`here'/src/ado"
adopath - "`here'/build"

mata: st_local("nchk", strofreal(TZ_N))
local nfail = ${TZ_NFAIL}
local ncase = ${TZ_NCASE}
global TZ_NFAIL
global TZ_NCASE
local npass = `nchk' - `nfail'

display as text _n "test_esem_mb_seam: `ncase' fitted cases, `nchk' checks, `npass' passed, `nfail' failed"
if `nfail' {
    display as error "test_esem_mb_seam: `nfail' failure(s)"
    exit 9
}
display as result "test_esem_mb_seam: the hand-written echelon text of each of the eight D8 cases fits at lavaan's df and T3 through Modules 3, 5 and 6, and the eight cases' translate + canon output is that text"
exit 0
