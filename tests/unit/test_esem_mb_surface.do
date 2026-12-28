*! Executed under StataMP 18 on 2026-12-18 and it passes (release D, session D10; drafted by a read-only
*! agent, installed and run by the main session). Nothing broke on the first run; the S3ix cases
*! were added by the main session. D12b (2026-12-19): S3i, the interim refusal, is replaced by fits.
*! D13a (2026-12-21): predicted blocks (S2b, S4); the refusal of any path into a block is gone from S2.
*!
*! Several efa() blocks (spec Module 12, Surface (G-surface), Refused before fitting). Checks:
*!   S1 Mata unit tests of dwlsmv_m11_efa_canon(canon, efalist) with a block list "F1 F2 | F3 F4",
*!      hand-written canonical texts, exact string comparison of the echelon text and of efaout:
*!      one block without "|" (release C's output), two blocks with the four cross covariances free /
*!      absent / fixed 0 / written in the upper spelling, a reversed block list, an item in two blocks
*!      (three ind orders: anchors counted per block, in ind order), a rescov between blocks, three
*!      blocks, an outside factor predicted by one block and covarying with another ((e) must not fire)
*!   S2 every refusal with its EXACT text, in the specified order of checks: names, a path into a
*!      block factor, (h), (g), (b)/(d)/(e) in the SECOND block, the within-block psi count, the
*!      partial cross covariance in both readings, and the order where two refusals apply
*!   S3 the surface through dwlsmv on fixtures/data/esem_mb_mbf.csv: two blocks are
*!      fitted (D12b; an interim refusal before); block ORDER (b1..bK by the order of the options) in the cross-covariance message;
*!      a misspelled option beside one and several blocks; rotation(); epsilon() at both levels;
*!      one block with rotation(geomin) at either level equals the plain fit
*!   S2b predicted blocks on hand-written texts: the echelon text (Psi_kk = I on the disturbance) of the
*!      admitted patterns, and each Release D refusal with its exact text and its place in the order
*!   S4 predicted blocks through _dwlsmv_translate and dwlsmv on esem_mb_mbo.csv: O1 (plain = the user's own
*!      free line; @0, a value or a diagonal structure refused), every refusal at rc 198 exactly, the
*!      (e)-pair with an exogenous block at sem's rc 498; every admitted predicted model fits and has its roles (D13c)
*!
*! Tolerances, fixed before any run (2026-12-18):
*!   every message, echelon text and efaout: exact; every refusal rc: exactly 198
*!   e(b) of a one-block fit against the same fit written another way: 1e-12 relative (mreldif);
*!     the computation is identical (same seed set before each fit), so any difference is a surface bug
*!   e(crit)[b1,epsilon] against the value typed: 1e-12 relative
*!   non-vacuity: e(crit)[b1,epsilon] of epsilon(.001) and epsilon(.01) differ; their e(b) differ (mreldif > 0)
*!
*! The command is distributed, so this builds build/ldwlsmv.mlib from src/mata first (as
*! test_esem_canon.do does) and runs against the library and src/ado. Both adopath entries are
*! removed at the end.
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

global TM_NFAIL 0
global TM_NCHK  0
global TM_LASTOK 0
mata: TM_N = 0

* ---- helpers ------------------------------------------------------------------------------------

* one counted check
capture program drop tm_note
program tm_note
    args label ok
    global TM_NCHK = ${TM_NCHK} + 1
    if !`ok' {
        global TM_NFAIL = ${TM_NFAIL} + 1
        display as error "  FAIL: `label'"
    }
    else {
        display as text "  ok: `label'"
    }
end

* run a command with its output captured; the log text stays in the Mata external TM_LOG
capture program drop tm_run
program tm_run, rclass
    capture mata: dwlsmv_m11_clear()
    ereturn clear
    tempfile lg
    quietly log using "`lg'", text replace name(tmlog)
    capture noisily `0'
    local rc = _rc
    quietly log close tmlog
    mata: TM_LOG = invtokens(cat(st_local("lg"))', " ")
    return scalar rc = `rc'
end

* whether a phrase is in the captured log
capture program drop tm_has
program tm_has, rclass
    gettoken phrase 0 : 0
    mata: st_local("found", strofreal(strpos(TM_LOG, st_local("phrase")) > 0))
    return scalar found = `found'
end

* a refusal: label, want (the rc, exact), nomf (1: "No model was fitted." must be in the log too),
* phrase, then the command
capture program drop tm_ref
program tm_ref
    gettoken label 0 : 0
    gettoken want 0 : 0
    gettoken nomf 0 : 0
    gettoken phrase 0 : 0
    tm_run `0'
    local rc = r(rc)
    tm_has "`phrase'"
    local found = r(found)
    tm_has "No model was fitted."
    local found2 = r(found)
    local ok = (`rc' == `want') & `found' & (`found2' | !`nomf')
    if !`ok' {
        display as error "    rc `rc' (want `want'); phrase found `found'; 'No model was fitted.' found `found2' (needed: `nomf')"
        display as error "    phrase: `phrase'"
    }
    tm_note "`label'" `ok'
end

* a misspelled option: rc 198 exactly, nothing fitted, no "efa():" text (sem refused it)
capture program drop tm_misspell
program tm_misspell
    gettoken label 0 : 0
    tm_run `0'
    local rc = r(rc)
    tm_has "DWLS estimation"
    local f1 = r(found)
    tm_has "efa():"
    local f2 = r(found)
    local ok = (`rc' == 198) & !`f1' & !`f2'
    if !`ok' {
        display as error "    rc `rc' (want 198); a fit's header found `f1' (want 0); 'efa():' found `f2' (want 0)"
    }
    tm_note "`label'" `ok'
end

* a fit that must run: rc 0 and e(converged) 1; the seed is set so two spellings of one model compare
capture program drop tm_fit
program tm_fit
    gettoken label 0 : 0
    capture mata: dwlsmv_m11_clear()
    ereturn clear
    set seed 20261218
    capture noisily quietly `0'
    local rc = _rc
    local conv = .
    if `rc' == 0 {
        local conv = e(converged)
    }
    local ok = (`rc' == 0) & (`conv' == 1)
    if !`ok' {
        display as error "    rc `rc' (want 0); e(converged) `conv' (want 1)"
    }
    global TM_LASTOK = `ok'
    tm_note "`label'" `ok'
end

capture program drop tm_load
program tm_load
    import delimited using "fixtures/data/esem_mb_mbf.csv", clear varnames(1) delimiters(",")
end

* ---- Mata: text builders, unit tests --------------------------------------------------------------
mata:

// ---- message texts (exact) ----

string scalar tm_ht()
{
    return("The rotation sets the block's parameters, so a path, covariance or loading involving the block can be free or fixed at 0, never constrained or fixed elsewhere.")
}

string scalar tm_h(string scalar what)
{
    return("efa(): " + what + " is constrained. " + tm_ht())
}

string scalar tm_cov()
{
    return("efa(): constraints on the factor covariances are not available with efa(); the rotation sets the factor correlations.")
}

string scalar tm_pr()
{
    return(". The rotation mixes each block's factors, so paths between two blocks run from every factor of one to every factor of the other, or there are none.")
}

// f of bl is predicted by x of bk but not by y
string scalar tm_pp(string scalar f, string scalar bl, string scalar x, string scalar bk, string scalar y)
{
    return("efa(): " + f + " of " + bl + " is predicted by " + x + " of " + bk + " but not by " + y + tm_pr())
}

// x of bk predicts f of bl but not h
string scalar tm_pq(string scalar x, string scalar bk, string scalar f, string scalar bl, string scalar h)
{
    return("efa(): " + x + " of " + bk + " predicts " + f + " of " + bl + " but not " + h + tm_pr())
}

// outside g predicts f of b but not h
string scalar tm_po(string scalar g, string scalar f, string scalar b, string scalar h)
{
    return("efa(): " + g + " predicts " + f + " of " + b + " but not " + h + ". The rotation mixes a block's factors, so an outside factor predicts every factor of a block or none.")
}

// a path within a block
string scalar tm_pw(string scalar f, string scalar x, string scalar b)
{
    return("efa(): " + f + " is predicted by " + x + ", a factor of the same block " + b + ". The rotation mixes a block's factors, so there are no paths within a block.")
}

// the disturbance covariance of f and h in block b, fixed
string scalar tm_dc(string scalar f, string scalar h, string scalar b)
{
    return("efa(): the covariance of the disturbances of " + f + " and " + h + " in " + b + " is fixed. The rotation sets the disturbance correlations of a predicted block.")
}

// the (e)-pair: paths from bk into bl and disturbance covariances between them
string scalar tm_ep(string scalar bl, string scalar bk)
{
    return("efa(): " + bl + " has both a path from " + bk + " and a covariance between their disturbances. With both, the model is not identified in general. Declare either the paths or the covariances.")
}

// a shared item in a predicted block
string scalar tm_sh(string scalar y, string scalar g, string scalar b)
{
    return("efa(): " + y + " loads on " + g + " and on the predicted block " + b + ". An item of a predicted block cannot load on an outside factor in this version.")
}

string scalar tm_mg(string scalar y, string scalar fin, string scalar fout)
{
    return("efa(): " + y + " loads on " + fin + " but not on " + fout + ". The rotation mixes a block's factors, so an item loads on every factor of the block or on none.")
}

string scalar tm_mb(string scalar g, string scalar fin, string scalar fout)
{
    return("efa(): " + g + " is predicted by " + fin + " but not by " + fout + ". The rotation mixes a block's factors, so an outside factor is predicted by every factor of the block or by none.")
}

string scalar tm_md(string scalar g, string scalar fin, string scalar fout)
{
    return("efa(): " + g + " covaries with " + fin + " but not with " + fout + ". The rotation mixes a block's factors, so an outside factor covaries with every factor of the block or with none.")
}

string scalar tm_me(string scalar g)
{
    return("efa(): " + g + " has both a path from the block and a covariance with it. With both, the model is not identified after rotation. Declare either the paths or the covariances.")
}

string scalar tm_named(string scalar f, string scalar bk, string scalar bl)
{
    return("efa(): " + f + " is named in blocks " + bk + " and " + bl + ". A factor belongs to one block.")
}

// a of bk covaries with c of bl but not with d
string scalar tm_x(string scalar a, string scalar bk, string scalar c, string scalar bl, string scalar d)
{
    return("efa(): " + a + " of " + bk + " covaries with " + c + " of " + bl + " but not with " + d + ". The rotation mixes each block's factors, so two blocks covary through every pair of their factors or through none.")
}

// ---- line builders ----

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

string rowvector tm_rev(string rowvector v)
{
    string rowvector r
    real scalar j

    r = J(1, 0, "")
    for (j = cols(v); j >= 1; j--) {
        r = r, v[j]
    }
    return(r)
}

string scalar tm_indl(real scalar a, real scalar b)
{
    return("ind " + invtokens(tm_ys(a, b)))
}

// lambda lines for factor f on items ys; an item in fx is 'fixed 0'
string rowvector tm_lam(string scalar f, string rowvector ys, string rowvector fx)
{
    string rowvector out
    real scalar j

    out = J(1, 0, "")
    for (j = 1; j <= cols(ys); j++) {
        if (anyof(fx, ys[j])) {
            out = out, ("lambda " + f + " " + ys[j] + " fixed 0")
        }
        else {
            out = out, ("lambda " + f + " " + ys[j] + " free")
        }
    }
    return(out)
}

string scalar tm_j(string rowvector L)
{
    return(invtokens(L, ";"))
}

string rowvector tm_rep(string rowvector L, string scalar old, string scalar repl)
{
    string rowvector R
    real scalar j

    if (!anyof(L, old)) {
        errprintf("  tm_rep: no line '%s' (test bug)\n", old)
    }
    R = L
    for (j = 1; j <= cols(R); j++) {
        if (R[j] == old) {
            R[j] = repl
        }
    }
    return(R)
}

string rowvector tm_del(string rowvector L, string scalar old)
{
    if (!anyof(L, old)) {
        errprintf("  tm_del: no line '%s' (test bug)\n", old)
    }
    return(select(L, L :!= old))
}

// the psi lines between factors fa (earlier in the declaration) and fd (later): psi <later> <earlier>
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

// cross lines of the two blocks (F1 F2) and (F3 F4): C[a, d], rows F1 F2, columns F3 F4;
// 1 free, 2 fixed 0, 0 no line. upper = 1 writes psi F1 F3 instead of psi F3 F1
string rowvector tm_cr(real matrix C, real scalar upper)
{
    string rowvector out
    real scalar a, d
    string scalar nm

    out = J(1, 0, "")
    for (d = 1; d <= 2; d++) {
        for (a = 1; a <= 2; a++) {
            if (upper) {
                nm = "psi F" + strofreal(a) + " F" + strofreal(d + 2)
            }
            else {
                nm = "psi F" + strofreal(d + 2) + " F" + strofreal(a)
            }
            if (C[a, d] == 1) {
                out = out, (nm + " free")
            }
            else if (C[a, d] == 2) {
                out = out, (nm + " fixed 0")
            }
        }
    }
    return(out)
}

// two blocks F1 F2 (items i1) and F3 F4 (items i2), the items in ind order within each list.
// ech = 0: the input text; ech = 1: the echelon text (the second factor of each block fixed 0 on the
// block's first item, the within-block psi fixed 0)
string rowvector tm_blocks(real scalar ech, string scalar facline, string rowvector indord,
                           string rowvector i1, string rowvector i2, string rowvector cross,
                           string rowvector extra)
{
    string rowvector N0, f2, f4
    string scalar st

    N0 = J(1, 0, "")
    f2 = N0
    f4 = N0
    st = "free"
    if (ech) {
        f2 = (i1[1])
        f4 = (i2[1])
        st = "fixed 0"
    }
    return(((facline, "ind " + invtokens(indord)),
            tm_lam("F1", i1, N0), tm_lam("F2", i1, f2),
            tm_lam("F3", i2, N0), tm_lam("F4", i2, f4),
            ("metric unitvariance F1", "metric unitvariance F2", "metric unitvariance F3", "metric unitvariance F4",
             "psi F2 F1 " + st, "psi F4 F3 " + st),
            cross, extra))
}

// the outside factor G on y13-y15, unit variance
string rowvector tm_gl()
{
    return(("lambda G y13 free", "lambda G y14 free", "lambda G y15 free", "metric unitvariance G"))
}

// the cross lines of three blocks (F1 F2) (F3 F4) (F5 F6 F7), all free
string rowvector tm_cr3()
{
    string rowvector b1, b2, b3

    b1 = ("F1", "F2")
    b2 = ("F3", "F4")
    b3 = ("F5", "F6", "F7")
    return((tm_pair(b1, b2, "free"), tm_pair(b1, b3, "free"), tm_pair(b2, b3, "free")))
}

// three blocks on y1-y6, y7-y12, y13-y21
string rowvector tm_three(real scalar ech, string rowvector cross)
{
    string rowvector N0, f2, f4, f6, f7
    string scalar st

    N0 = J(1, 0, "")
    f2 = N0
    f4 = N0
    f6 = N0
    f7 = N0
    st = "free"
    if (ech) {
        f2 = ("y1")
        f4 = ("y7")
        f6 = ("y13")
        f7 = ("y13", "y14")
        st = "fixed 0"
    }
    return((("factor F1 F2 F3 F4 F5 F6 F7", tm_indl(1, 21)),
            tm_lam("F1", tm_ys(1, 6), N0), tm_lam("F2", tm_ys(1, 6), f2),
            tm_lam("F3", tm_ys(7, 12), N0), tm_lam("F4", tm_ys(7, 12), f4),
            tm_lam("F5", tm_ys(13, 21), N0), tm_lam("F6", tm_ys(13, 21), f6), tm_lam("F7", tm_ys(13, 21), f7),
            ("metric unitvariance F1", "metric unitvariance F2", "metric unitvariance F3", "metric unitvariance F4",
             "metric unitvariance F5", "metric unitvariance F6", "metric unitvariance F7",
             "psi F2 F1 " + st, "psi F4 F3 " + st, "psi F6 F5 " + st, "psi F7 F5 " + st, "psi F7 F6 " + st),
            cross))
}

// ---- the assertion helpers ----

// a success: exact text, efamsg empty, efaout as given
real scalar tm_ok(string scalar lbl, string scalar canon, string scalar efalist,
                  string scalar want, string scalar wantout)
{
    external real scalar TM_N
    string scalar got

    TM_N = TM_N + 1
    st_local("efamsg", "<unset>")
    st_local("efaout", "<unset>")
    got = dwlsmv_m11_efa_canon(canon, efalist)
    if (st_local("efamsg") != "") {
        printf("{err}  %s: refused or efamsg not set: '%s'\n", lbl, st_local("efamsg"))
        return(1)
    }
    if (got != want) {
        printf("{err}  %s: echelon text differs\n", lbl)
        printf("{err}    got:  %s\n", got)
        printf("{err}    want: %s\n", want)
        return(1)
    }
    if (st_local("efaout") != wantout) {
        printf("{err}  %s: efaout is '%s', want '%s'\n", lbl, st_local("efaout"), wantout)
        return(1)
    }
    printf("{txt}  %s: ok (efaout %s)\n", lbl, wantout)
    return(0)
}

// a refusal: efamsg is exactly wantmsg
real scalar tm_no(string scalar lbl, string scalar canon, string scalar efalist, string scalar wantmsg)
{
    external real scalar TM_N
    string scalar got

    TM_N = TM_N + 1
    st_local("efamsg", "<unset>")
    got = dwlsmv_m11_efa_canon(canon, efalist)
    if (st_local("efamsg") != wantmsg) {
        printf("{err}  %s: efamsg differs\n", lbl)
        printf("{err}    got:  %s\n", st_local("efamsg"))
        printf("{err}    want: %s\n", wantmsg)
        return(1)
    }
    printf("{txt}  %s: refused with its own text\n", lbl)
    return(0)
}

// a refusal whose wording of one operand pair is not fixed by the brief: either text passes
real scalar tm_no2(string scalar lbl, string scalar canon, string scalar efalist,
                   string scalar w1, string scalar w2)
{
    external real scalar TM_N
    string scalar got

    TM_N = TM_N + 1
    st_local("efamsg", "<unset>")
    got = dwlsmv_m11_efa_canon(canon, efalist)
    if (st_local("efamsg") != w1) {
        if (st_local("efamsg") != w2) {
            printf("{err}  %s: efamsg differs from both accepted texts\n", lbl)
            printf("{err}    got:   %s\n", st_local("efamsg"))
            printf("{err}    want1: %s\n", w1)
            printf("{err}    want2: %s\n", w2)
            return(1)
        }
    }
    printf("{txt}  %s: refused (accepted wording %s)\n", lbl, (st_local("efamsg") == w1 ? "1" : "2"))
    return(0)
}

// ---- S1: successes ----

real scalar tm_u_ok()
{
    string rowvector Y6, Yb, Y12, Y15, N0, L, ind3b, i1b, i2
    real matrix CF, C0, CZ
    string scalar efl, fl4, fl5
    real scalar nf

    nf  = 0
    Y6  = tm_ys(1, 6)
    Yb  = tm_ys(7, 12)
    Y12 = tm_ys(1, 12)
    Y15 = tm_ys(1, 15)
    N0  = J(1, 0, "")
    CF  = (1, 1 \ 1, 1)
    C0  = (0, 0 \ 0, 0)
    CZ  = (2, 2 \ 2, 2)
    efl = "F1 F2 | F3 F4"
    fl4 = "factor F1 F2 F3 F4"
    fl5 = "factor F1 F2 F3 F4 G"

    // 1a: one block, no "|": release C's rule, efaout "0"
    L = (("factor F1 F2", tm_indl(1, 6)), tm_lam("F1", Y6, N0), tm_lam("F2", Y6, N0),
         ("metric unitvariance F1", "metric unitvariance F2", "psi F2 F1 free"))
    nf = nf + tm_ok("1a  one block without |, pure", tm_j(L), "F1 F2",
                    tm_j((("factor F1 F2", tm_indl(1, 6)), tm_lam("F1", Y6, N0), tm_lam("F2", Y6, ("y1")),
                          ("metric unitvariance F1", "metric unitvariance F2", "psi F2 F1 fixed 0"))), "0")
    // 1b: one block F1 F2 on y1-y6, G on y7-y9 (marker), beta G F1, beta G F2: efaout "1"
    L = (("factor F1 F2 G", tm_indl(1, 9), "beta G F1 free", "beta G F2 free"),
         tm_lam("F1", Y6, N0), tm_lam("F2", Y6, N0),
         ("lambda G y8 free", "lambda G y9 free", "metric marker G y7",
          "metric unitvariance F1", "metric unitvariance F2", "psi F2 F1 free", "psi G G free"))
    nf = nf + tm_ok("1b  one block without |, G predicted by both factors", tm_j(L), "F1 F2",
                    tm_j((("factor F1 F2 G", tm_indl(1, 9), "beta G F1 free", "beta G F2 free"),
                          tm_lam("F1", Y6, N0), tm_lam("F2", Y6, ("y1")),
                          ("lambda G y8 free", "lambda G y9 free", "metric marker G y7",
                           "metric unitvariance F1", "metric unitvariance F2", "psi F2 F1 fixed 0", "psi G G free"))), "1")

    // 2: two blocks, the four cross covariances
    nf = nf + tm_ok("2a  two blocks, four cross covariances free", tm_j(tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr(CF, 0), N0)), efl,
                    tm_j(tm_blocks(1, fl4, Y12, Y6, Yb, tm_cr(CF, 0), N0)), "1")
    nf = nf + tm_ok("2b  two blocks, no cross line (absent)", tm_j(tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr(C0, 0), N0)), efl,
                    tm_j(tm_blocks(1, fl4, Y12, Y6, Yb, tm_cr(C0, 0), N0)), "1")
    nf = nf + tm_ok("2c  two blocks, all four cross covariances fixed 0", tm_j(tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr(CZ, 0), N0)), efl,
                    tm_j(tm_blocks(1, fl4, Y12, Y6, Yb, tm_cr(CZ, 0), N0)), "1")
    nf = nf + tm_ok("2d  block list in the other order: the same text", tm_j(tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr(CF, 0), N0)),
                    "F3 F4 | F1 F2",
                    tm_j(tm_blocks(1, fl4, Y12, Y6, Yb, tm_cr(CF, 0), N0)), "1")
    nf = nf + tm_ok("2e  cross covariances in the upper spelling (copied as written)", tm_j(tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr(CF, 1), N0)), efl,
                    tm_j(tm_blocks(1, fl4, Y12, Y6, Yb, tm_cr(CF, 1), N0)), "1")

    // 3: an item in two blocks; anchors are counted per block, in ind order
    i2 = ("y4", Yb)
    nf = nf + tm_ok("3a  y4 in both blocks (ind y1..y12): F2 on y1, F4 on y4", tm_j(tm_blocks(0, fl4, Y12, Y6, i2, tm_cr(CF, 0), N0)), efl,
                    tm_j(tm_blocks(1, fl4, Y12, Y6, i2, tm_cr(CF, 0), N0)), "1")
    i1b   = ("y4", "y1", "y2", "y3", "y5", "y6")
    ind3b = (i1b, Yb)
    nf = nf + tm_ok("3b  y4 first in ind: it anchors F2 in b1 and F4 in b2", tm_j(tm_blocks(0, fl4, ind3b, i1b, i2, tm_cr(CF, 0), N0)), efl,
                    tm_j(tm_blocks(1, fl4, ind3b, i1b, i2, tm_cr(CF, 0), N0)), "1")
    nf = nf + tm_ok("3c  ind reversed: F2 on y6, F4 on y12", tm_j(tm_blocks(0, fl4, tm_rev(Y12), tm_rev(Y6), tm_rev(Yb), tm_cr(CF, 0), N0)), efl,
                    tm_j(tm_blocks(1, fl4, tm_rev(Y12), tm_rev(Y6), tm_rev(Yb), tm_cr(CF, 0), N0)), "1")

    // 4: rescov lines pass through verbatim, between blocks and inside one
    nf = nf + tm_ok("4a  rescov y2 y8 between blocks",
                    tm_j(tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr(CF, 0), ("rescov y2 y8 free"))), efl,
                    tm_j(tm_blocks(1, fl4, Y12, Y6, Yb, tm_cr(CF, 0), ("rescov y2 y8 free"))), "1")
    nf = nf + tm_ok("4b  rescov y1 y2 (inside b1) and y8 y12 (inside b2)",
                    tm_j(tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr(C0, 0), ("rescov y2 y1 free", "rescov y12 y8 free"))), efl,
                    tm_j(tm_blocks(1, fl4, Y12, Y6, Yb, tm_cr(C0, 0), ("rescov y2 y1 free", "rescov y12 y8 free"))), "1")

    // 5: three blocks (m = 2, 2, 3)
    nf = nf + tm_ok("5a  three blocks, every cross covariance free", tm_j(tm_three(0, tm_cr3())), "F1 F2 | F3 F4 | F5 F6 F7",
                    tm_j(tm_three(1, tm_cr3())), "1")
    nf = nf + tm_ok("5b  three blocks, no cross line", tm_j(tm_three(0, N0)), "F1 F2 | F3 F4 | F5 F6 F7",
                    tm_j(tm_three(1, N0)), "1")

    // 6: an outside factor G on y13-y15 against two blocks; the rule is per block
    L = ("beta G F1 free", "beta G F2 free", "psi G F3 free", "psi G F4 free")
    nf = nf + tm_ok("6a  G predicted by all of b1 and covarying with all of b2: (e) does not fire",
                    tm_j(tm_blocks(0, fl5, Y15, Y6, Yb, tm_cr(C0, 0), (tm_gl(), L))), efl,
                    tm_j(tm_blocks(1, fl5, Y15, Y6, Yb, tm_cr(C0, 0), (tm_gl(), L))), "1")
    L = ("beta G F1 free", "beta G F2 free", "beta G F3 free", "beta G F4 free")
    nf = nf + tm_ok("6b  G predicted by all of b1 and all of b2",
                    tm_j(tm_blocks(0, fl5, Y15, Y6, Yb, tm_cr(CF, 0), (tm_gl(), L))), efl,
                    tm_j(tm_blocks(1, fl5, Y15, Y6, Yb, tm_cr(CF, 0), (tm_gl(), L))), "1")
    L = ("psi G F1 free", "psi G F2 free", "psi G F3 free", "psi G F4 free")
    nf = nf + tm_ok("6c  G covarying with all four block factors",
                    tm_j(tm_blocks(0, fl5, Y15, Y6, Yb, tm_cr(CF, 0), (tm_gl(), L))), efl,
                    tm_j(tm_blocks(1, fl5, Y15, Y6, Yb, tm_cr(CF, 0), (tm_gl(), L))), "1")
    return(nf)
}

// ---- S2: refusals ----

real scalar tm_u_no()
{
    string rowvector Y6, Yb, Y12, Y15, N0, L, G0
    real matrix CF, C0, C
    string scalar efl, fl4, fl5
    real scalar nf

    nf  = 0
    Y6  = tm_ys(1, 6)
    Yb  = tm_ys(7, 12)
    Y12 = tm_ys(1, 12)
    Y15 = tm_ys(1, 15)
    N0  = J(1, 0, "")
    CF  = (1, 1 \ 1, 1)
    C0  = (0, 0 \ 0, 0)
    efl = "F1 F2 | F3 F4"
    fl4 = "factor F1 F2 F3 F4"
    fl5 = "factor F1 F2 F3 F4 G"
    G0  = tm_gl()

    // names (item 1)
    L = tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr(CF, 0), N0)
    nf = nf + tm_no("N1  not a latent variable, in the second block", tm_j(L), "F1 F2 | F3 Z7", "efa(): Z7 is not a latent variable of the model.")
    nf = nf + tm_no("N2  listed twice, in the second block", tm_j(L), "F1 F2 | F3 F3", "efa(): F3 is listed twice.")
    nf = nf + tm_no("N3  F2 named in b1 and b2", tm_j(L), "F1 F2 | F2 F3", tm_named("F2", "b1", "b2"))
    nf = nf + tm_no("N4  F4 named in b1 and b2", tm_j(L), "F1 F4 | F3 F4", tm_named("F4", "b1", "b2"))
    nf = nf + tm_no("N5  three blocks: F1 in b1 and b3", tm_j(tm_three(0, tm_cr3())), "F1 F2 | F3 F4 | F1 F5 F6 F7",
                    tm_named("F1", "b1", "b3"))
    // a name refusal comes before the path refusal (item 1 before item 2)
    nf = nf + tm_no("N6  named twice and a path into F3: the names text", tm_j(tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr(C0, 0), ("beta F3 F1 free"))),
                    "F1 F2 | F2 F3", tm_named("F2", "b1", "b2"))

    // partial paths into a block and paths within one (item 2); full sets are tm_u_pred()'s
    nf = nf + tm_no("P1  beta F3 F1 (b2 predicted by b1)", tm_j(tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr(C0, 0), ("beta F3 F1 free"))), efl,
                    tm_pp("F3", "b2", "F1", "b1", "F2"))
    nf = nf + tm_no("P2  beta F2 F3 (b1 predicted by b2)", tm_j(tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr(C0, 0), ("beta F2 F3 free"))), efl,
                    tm_pp("F2", "b1", "F3", "b2", "F4"))
    nf = nf + tm_no("P3  beta F4 G (an outside factor into b2)", tm_j(tm_blocks(0, fl5, Y15, Y6, Yb, tm_cr(C0, 0), (G0, "beta F4 G free"))), efl,
                    tm_po("G", "F4", "b2", "F3"))
    nf = nf + tm_no("P4  beta F2 F1 (a path within b1)", tm_j(tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr(C0, 0), ("beta F2 F1 free"))), efl,
                    tm_pw("F2", "F1", "b1"))
    // the path refusal comes before (h) (item 2 before item 3)
    L = tm_rep(tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr(C0, 0), ("beta F3 F1 free")), "lambda F1 y2 free", "lambda F1 y2 fixed .5")
    nf = nf + tm_no("P5  a path and a constrained loading: the path text", tm_j(L), efl, tm_pp("F3", "b2", "F1", "b1", "F2"))

    // (h) (item 3): cross-block covariance, loading in the second block, variance, marker
    L = tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr(C0, 0), ("psi F1 F3 fixed .3"))
    nf = nf + tm_no2("H1  cross covariance fixed .3, upper spelling", tm_j(L), efl,
                     tm_h("the covariance of F1 and F3"), tm_h("the covariance of F3 and F1"))
    L = tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr(C0, 0), ("psi F3 F1 fixed .3"))
    nf = nf + tm_no2("H2  cross covariance fixed .3, lower spelling", tm_j(L), efl,
                     tm_h("the covariance of F1 and F3"), tm_h("the covariance of F3 and F1"))
    L = tm_rep(tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr(CF, 0), N0), "lambda F3 y8 free", "lambda F3 y8 fixed .5")
    nf = nf + tm_no("H3  loading of y8 on F3 fixed .5 (second block)", tm_j(L), efl, tm_h("the loading of y8 on F3"))
    L = tm_rep(tm_del(tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr(CF, 0), N0), "lambda F3 y7 free"), "metric unitvariance F3", "metric marker F3 y7")
    nf = nf + tm_no("H4  metric marker F3 y7 (second block)", tm_j(L), efl, tm_h("the loading of y7 on F3"))
    L = tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr(CF, 0), ("psi F3 F3 free"))
    nf = nf + tm_no("H5  psi F3 F3 free (a variance, second block)", tm_j(L), efl, tm_h("the variance of F3"))
    // (h) before (g) (item 3 before item 4): a constrained loading in b2 and a partial item in b1
    L = tm_rep(tm_del(tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr(CF, 0), N0), "lambda F2 y6 free"), "lambda F3 y8 free", "lambda F3 y8 fixed .5")
    nf = nf + tm_no("H6  constrained loading in b2 and a partial item in b1: (h)", tm_j(L), efl, tm_h("the loading of y8 on F3"))
    // (h) before the partial cross covariance (item 3 before item 7)
    L = tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr((1, 0 \ 0, 0), 0), ("psi F4 F2 fixed .3"))
    nf = nf + tm_no2("H7  cross covariance fixed .3 beside a partial set: (h)", tm_j(L), efl,
                     tm_h("the covariance of F2 and F4"), tm_h("the covariance of F4 and F2"))

    // (g) (item 4), in the second block, either direction, fixed 0 counting as no loading
    nf = nf + tm_no("G1  y12 on F3 only (second block)", tm_j(tm_del(tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr(CF, 0), N0), "lambda F4 y12 free")), efl,
                    tm_mg("y12", "F3", "F4"))
    nf = nf + tm_no("G2  y7 on F4 only (second block)", tm_j(tm_del(tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr(CF, 0), N0), "lambda F3 y7 free")), efl,
                    tm_mg("y7", "F4", "F3"))
    nf = nf + tm_no("G3  fixed 0 counts as no loading (second block)",
                    tm_j(tm_rep(tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr(CF, 0), N0), "lambda F4 y12 free", "lambda F4 y12 fixed 0")), efl,
                    tm_mg("y12", "F3", "F4"))
    nf = nf + tm_no("G4  y6 on F1 only (first block)", tm_j(tm_del(tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr(CF, 0), N0), "lambda F2 y6 free")), efl,
                    tm_mg("y6", "F1", "F2"))
    // (g) before the partial cross covariance (item 4 before item 7)
    L = tm_del(tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr((1, 1 \ 1, 0), 0), N0), "lambda F4 y12 free")
    nf = nf + tm_no("G5  partial item in b2 and a partial cross set: (g)", tm_j(L), efl, tm_mg("y12", "F3", "F4"))

    // (b), (d), (e) per block per outside factor (item 5), the partial one in the SECOND block
    L = tm_blocks(0, fl5, Y15, Y6, Yb, tm_cr(C0, 0), (G0, "beta G F1 free", "beta G F2 free", "beta G F3 free"))
    nf = nf + tm_no("B1  G predicted by all of b1 and by F3 only", tm_j(L), efl, tm_mb("G", "F3", "F4"))
    L = tm_blocks(0, fl5, Y15, Y6, Yb, tm_cr(C0, 0), (G0, "beta G F4 free"))
    nf = nf + tm_no("B2  G predicted by F4 only (Fin F4, Fout F3)", tm_j(L), efl, tm_mb("G", "F4", "F3"))
    L = tm_blocks(0, fl5, Y15, Y6, Yb, tm_cr(C0, 0), (G0, "psi G F1 free", "psi G F2 free", "psi G F3 free"))
    nf = nf + tm_no("D1  G covaries with all of b1 and with F3 only", tm_j(L), efl, tm_md("G", "F3", "F4"))
    L = tm_blocks(0, fl5, Y15, Y6, Yb, tm_cr(C0, 0), (G0, "psi G F4 free"))
    nf = nf + tm_no("D2  G covaries with F4 only", tm_j(L), efl, tm_md("G", "F4", "F3"))
    L = tm_blocks(0, fl5, Y15, Y6, Yb, tm_cr(C0, 0), (G0, "beta G F3 free", "beta G F4 free", "psi G F3 free", "psi G F4 free"))
    nf = nf + tm_no("E1  (e) in the second block", tm_j(L), efl, tm_me("G"))
    // (b) before (d): the same factor, both partial, in the second block
    L = tm_blocks(0, fl5, Y15, Y6, Yb, tm_cr(C0, 0), (G0, "beta G F3 free", "psi G F3 free"))
    nf = nf + tm_no("B3  partial paths and partial covariances in b2: (b)", tm_j(L), efl, tm_mb("G", "F3", "F4"))
    // (d) before the within-block psi count (item 5 before item 6)
    L = tm_del(tm_blocks(0, fl5, Y15, Y6, Yb, tm_cr(C0, 0), (G0, "psi G F3 free")), "psi F4 F3 free")
    nf = nf + tm_no("D3  partial covariance and a missing within-block psi in b2: (d)", tm_j(L), efl, tm_md("G", "F3", "F4"))

    // within-block psi count (item 6), in the second block
    nf = nf + tm_no("W1  psi F4 F3 missing", tm_j(tm_del(tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr(CF, 0), N0), "psi F4 F3 free")), efl, tm_cov())
    nf = nf + tm_no("W2  psi F4 F3 fixed .3", tm_j(tm_rep(tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr(CF, 0), N0), "psi F4 F3 free", "psi F4 F3 fixed .3")), efl, tm_cov())
    // the within-block count comes before the partial cross set (item 6 before item 7)
    L = tm_del(tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr((1, 1 \ 1, 0), 0), N0), "psi F4 F3 free")
    nf = nf + tm_no("W3  missing within-block psi beside a partial cross set: the within-block text", tm_j(L), efl, tm_cov())

    // the partial cross covariance (item 7): the row reading, scanning a of b1 then d of b2
    nf = nf + tm_no("X1  F2~F4 absent", tm_j(tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr((1, 1 \ 1, 0), 0), N0)), efl,
                    tm_x("F2", "b1", "F3", "b2", "F4"))
    nf = nf + tm_no("X2  F1~F3 absent (the first row, first column)", tm_j(tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr((0, 1 \ 1, 1), 0), N0)), efl,
                    tm_x("F1", "b1", "F4", "b2", "F3"))
    nf = nf + tm_no("X3  only F1~F3 free: row F1 has a free entry, a = F1", tm_j(tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr((1, 0 \ 0, 0), 0), N0)), efl,
                    tm_x("F1", "b1", "F3", "b2", "F4"))
    nf = nf + tm_no("X4  only F2~F4 free: row F1 is all absent, so a = F2", tm_j(tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr((0, 0 \ 0, 1), 0), N0)), efl,
                    tm_x("F2", "b1", "F4", "b2", "F3"))
    nf = nf + tm_no("X5  F2~F4 fixed 0 is absent", tm_j(tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr((1, 1 \ 1, 2), 0), N0)), efl,
                    tm_x("F2", "b1", "F3", "b2", "F4"))
    nf = nf + tm_no("X6  the reversed block list: F2~F4 absent, a of b1 is F4, c of b2 is F1",
                    tm_j(tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr((1, 1 \ 1, 0), 0), N0)), "F3 F4 | F1 F2",
                    tm_x("F4", "b1", "F1", "b2", "F2"))
    // the transposed reading: every row all free or all absent, a column mixed
    nf = nf + tm_no("T1  row F1 free, row F2 absent", tm_j(tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr((1, 1 \ 0, 0), 0), N0)), efl,
                    tm_x("F3", "b2", "F1", "b1", "F2"))
    nf = nf + tm_no("T2  row F1 absent, row F2 free (c is F2, the first free)", tm_j(tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr((0, 0 \ 1, 1), 0), N0)), efl,
                    tm_x("F3", "b2", "F2", "b1", "F1"))
    nf = nf + tm_no("T3  row F1 absent as fixed 0, row F2 free", tm_j(tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr((2, 2 \ 1, 1), 0), N0)), efl,
                    tm_x("F3", "b2", "F2", "b1", "F1"))
    // three blocks: the pairs are scanned in the order (b1,b2), (b1,b3), (b2,b3)
    nf = nf + tm_no("Y1  three blocks, F6~F2 absent (b1 with b3)", tm_j(tm_three(0, tm_del(tm_cr3(), "psi F6 F2 free"))), "F1 F2 | F3 F4 | F5 F6 F7",
                    tm_x("F2", "b1", "F5", "b3", "F6"))
    nf = nf + tm_no("Y2  three blocks, F7~F4 absent (b2 with b3)", tm_j(tm_three(0, tm_del(tm_cr3(), "psi F7 F4 free"))), "F1 F2 | F3 F4 | F5 F6 F7",
                    tm_x("F4", "b2", "F5", "b3", "F7"))
    nf = nf + tm_no("Y3  both: the (b1,b3) pair first", tm_j(tm_three(0, tm_del(tm_del(tm_cr3(), "psi F7 F4 free"), "psi F6 F2 free"))), "F1 F2 | F3 F4 | F5 F6 F7",
                    tm_x("F2", "b1", "F5", "b3", "F6"))
    // the order where two apply: a partial cross set and a refusal of an earlier item
    nf = nf + tm_no("Z1  path into b2 and a partial cross set: the path text",
                    tm_j(tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr((1, 1 \ 1, 0), 0), ("beta F3 F1 free"))), efl, tm_pp("F3", "b2", "F1", "b1", "F2"))
    nf = nf + tm_no("Z2  names and a partial cross set: the names text",
                    tm_j(tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr((1, 1 \ 1, 0), 0), N0)), "F1 F2 | F2 F3", tm_named("F2", "b1", "b2"))
    return(nf)
}

// ---- S2b: predicted blocks (D13a) ----

real scalar tm_u_pred()
{
    string rowvector Y6, Yb, Y12, Y15, N0, G0, P, Q, R, V, L, M, D
    real matrix CF, C0
    string scalar efl, fl4, fl5, x0
    real scalar nf

    nf  = 0
    Y6  = tm_ys(1, 6)
    Yb  = tm_ys(7, 12)
    Y12 = tm_ys(1, 12)
    Y15 = tm_ys(1, 15)
    N0  = J(1, 0, "")
    CF  = (1, 1 \ 1, 1)
    C0  = (0, 0 \ 0, 0)
    efl = "F1 F2 | F3 F4"
    fl4 = "factor F1 F2 F3 F4"
    fl5 = "factor F1 F2 F3 F4 G"
    G0  = tm_gl()
    P   = ("beta F3 F1 free", "beta F3 F2 free", "beta F4 F1 free", "beta F4 F2 free")   // b1 -> b2
    Q   = ("beta F1 G free", "beta F2 G free")                                          // G -> b1
    R   = ("beta F3 G free", "beta F4 G free")                                          // G -> b2
    V   = ("beta G F1 free", "beta G F2 free")                                          // b1 -> G
    D   = ("psi F3 G free", "psi F4 G free")                                            // G's disturbance with b2's

    // admitted: the echelon text, Psi_kk = I on the disturbance, every other line copied
    nf = nf + tm_ok("Q1  b1 -> b2", tm_j(tm_blocks(0, fl4, Y12, Y6, Yb, N0, P)), efl,
                    tm_j(tm_blocks(1, fl4, Y12, Y6, Yb, N0, P)), "1")
    nf = nf + tm_ok("Q2  b1 -> b2, the block list reversed", tm_j(tm_blocks(0, fl4, Y12, Y6, Yb, N0, P)), "F3 F4 | F1 F2",
                    tm_j(tm_blocks(1, fl4, Y12, Y6, Yb, N0, P)), "1")
    nf = nf + tm_ok("Q3  G -> b1 -> b2", tm_j(tm_blocks(0, fl5, Y15, Y6, Yb, N0, (G0, Q, P))), efl,
                    tm_j(tm_blocks(1, fl5, Y15, Y6, Yb, N0, (G0, Q, P))), "1")
    nf = nf + tm_ok("Q4  b1 -> G -> b2", tm_j(tm_blocks(0, fl5, Y15, Y6, Yb, N0, (G0, V, R))), efl,
                    tm_j(tm_blocks(1, fl5, Y15, Y6, Yb, N0, (G0, V, R))), "1")
    nf = nf + tm_ok("Q5  G -> b1, G -> b2, disturbance covariances between them, no path",
                    tm_j(tm_blocks(0, fl5, Y15, Y6, Yb, tm_cr(CF, 0), (G0, Q, R))), efl,
                    tm_j(tm_blocks(1, fl5, Y15, Y6, Yb, tm_cr(CF, 0), (G0, Q, R))), "1")
    nf = nf + tm_ok("Q6  b1 -> G, b1 -> b2, G's disturbance covaries with both of b2's",
                    tm_j(tm_blocks(0, fl5, Y15, Y6, Yb, N0, (G0, V, P, D))), efl,
                    tm_j(tm_blocks(1, fl5, Y15, Y6, Yb, N0, (G0, V, P, D))), "1")
    // owner, 2026-12-17: a path G -> b2 beside the covariance of their disturbances stays admitted
    nf = nf + tm_ok("Q7  b1 -> G -> b2 and G's disturbance covaries with b2's",
                    tm_j(tm_blocks(0, fl5, Y15, Y6, Yb, N0, (G0, V, R, D))), efl,
                    tm_j(tm_blocks(1, fl5, Y15, Y6, Yb, N0, (G0, V, R, D))), "1")
    nf = nf + tm_ok("Q8  one efa() block predicted by G", tm_j(tm_blocks(0, fl5, Y15, Y6, Yb, N0, (G0, Q))), "F1 F2",
                    tm_j((tm_rep(tm_rep(tm_blocks(0, fl5, Y15, Y6, Yb, N0, (G0, Q)), "lambda F2 y1 free", "lambda F2 y1 fixed 0"),
                          "psi F2 F1 free", "psi F2 F1 fixed 0"))), "1")
    // an item of an exogenous block shared with G, and an item of both blocks, stay admitted
    nf = nf + tm_ok("Q9  a shared item in the exogenous block b1", tm_j(tm_blocks(0, fl5, Y15, Y6, Yb, N0, (G0, P, "lambda G y3 free"))), efl,
                    tm_j(tm_blocks(1, fl5, Y15, Y6, Yb, N0, (G0, P, "lambda G y3 free"))), "1")
    nf = nf + tm_ok("Q10 an item of both blocks, b2 predicted", tm_j(tm_blocks(0, fl4, Y12, Y6, ("y4", Yb), N0, P)), efl,
                    tm_j(tm_blocks(1, fl4, Y12, Y6, ("y4", Yb), N0, P)), "1")
    // four paths fixed at 0 are no path: b2 is exogenous, its cross covariances are read as before
    M  = ("beta F3 F1 fixed 0", "beta F3 F2 fixed 0", "beta F4 F1 fixed 0", "beta F4 F2 fixed 0")
    nf = nf + tm_ok("Q11 paths fixed 0 beside full cross covariances: no (e)-pair", tm_j(tm_blocks(0, fl4, Y12, Y6, Yb, tm_cr(CF, 0), M)), efl,
                    tm_j(tm_blocks(1, fl4, Y12, Y6, Yb, tm_cr(CF, 0), M)), "1")

    // partial paths between blocks
    x0 = "V"
    nf = nf + tm_no(x0 + "1  F4 <- F2 absent (F3's row is full)", tm_j(tm_blocks(0, fl4, Y12, Y6, Yb, N0, tm_del(P, "beta F4 F2 free"))), efl,
                    tm_pp("F4", "b2", "F1", "b1", "F2"))
    nf = nf + tm_no(x0 + "2  F3 <- F1 fixed 0 is absent", tm_j(tm_blocks(0, fl4, Y12, Y6, Yb, N0, tm_rep(P, "beta F3 F1 free", "beta F3 F1 fixed 0"))), efl,
                    tm_pp("F3", "b2", "F2", "b1", "F1"))
    nf = nf + tm_no(x0 + "3  F3 predicted by all of b1, F4 by none", tm_j(tm_blocks(0, fl4, Y12, Y6, Yb, N0, P[(1, 2)])), efl,
                    tm_pq("F1", "b1", "F3", "b2", "F4"))
    nf = nf + tm_no(x0 + "4  F4 predicted by all of b1, F3 by none", tm_j(tm_blocks(0, fl4, Y12, Y6, Yb, N0, P[(3, 4)])), efl,
                    tm_pq("F1", "b1", "F4", "b2", "F3"))
    nf = nf + tm_no(x0 + "5  the list reversed: the predicted block is b1", tm_j(tm_blocks(0, fl4, Y12, Y6, Yb, N0, P[(1, 2)])), "F3 F4 | F1 F2",
                    tm_pq("F1", "b2", "F3", "b1", "F4"))
    nf = nf + tm_no(x0 + "6  F3 <- F1 fixed .5, the rest free: present, so (h)",
                    tm_j(tm_blocks(0, fl4, Y12, Y6, Yb, N0, tm_rep(P, "beta F3 F1 free", "beta F3 F1 fixed .5"))), efl, tm_h("the path F3 <- F1"))
    nf = nf + tm_no(x0 + "7  F1 <- G fixed .5, F2 <- G free: (h) on a path from an outside factor",
                    tm_j(tm_blocks(0, fl5, Y15, Y6, Yb, N0, (G0, "beta F1 G fixed .5", "beta F2 G free"))), efl, tm_h("the path F1 <- G"))
    // an outside factor predicting part of a block; the second block is read too
    nf = nf + tm_no(x0 + "8  G predicts all of b1 and F3 only", tm_j(tm_blocks(0, fl5, Y15, Y6, Yb, N0, (G0, Q, "beta F3 G free"))), efl,
                    tm_po("G", "F3", "b2", "F4"))
    // a path within a block, also a predicted one, before a partial set
    nf = nf + tm_no(x0 + "9  F4 <- F3 beside a full set", tm_j(tm_blocks(0, fl4, Y12, Y6, Yb, N0, (P, "beta F4 F3 free"))), efl,
                    tm_pw("F4", "F3", "b2"))
    nf = nf + tm_no(x0 + "10 F4 <- F3 fixed .5 is a path within the block", tm_j(tm_blocks(0, fl4, Y12, Y6, Yb, N0, ("beta F4 F3 fixed .5"))), efl,
                    tm_pw("F4", "F3", "b2"))
    nf = nf + tm_no(x0 + "11 within a block before a partial set", tm_j(tm_blocks(0, fl4, Y12, Y6, Yb, N0, (P[1], "beta F2 F1 free"))), efl,
                    tm_pw("F2", "F1", "b1"))

    // a fixed or missing disturbance covariance within a predicted block; the exogenous block keeps its text
    L  = tm_blocks(0, fl4, Y12, Y6, Yb, N0, P)
    nf = nf + tm_no("U1  psi F4 F3 missing", tm_j(tm_del(L, "psi F4 F3 free")), efl, tm_dc("F3", "F4", "b2"))
    nf = nf + tm_no("U2  psi F4 F3 fixed 0", tm_j(tm_rep(L, "psi F4 F3 free", "psi F4 F3 fixed 0")), efl, tm_dc("F3", "F4", "b2"))
    nf = nf + tm_no("U3  psi F4 F3 fixed .3", tm_j(tm_rep(L, "psi F4 F3 free", "psi F4 F3 fixed .3")), efl, tm_dc("F3", "F4", "b2"))
    nf = nf + tm_no("U4  psi F2 F1 missing, b1 exogenous", tm_j(tm_del(L, "psi F2 F1 free")), efl, tm_cov())
    nf = nf + tm_no("U5  psi F2 F1 fixed .3, b1 exogenous", tm_j(tm_rep(L, "psi F2 F1 free", "psi F2 F1 fixed .3")), efl, tm_cov())
    // m = 3: the missing pair is named, not the first one
    M  = tm_three(0, ("beta F5 F1 free", "beta F5 F2 free", "beta F6 F1 free", "beta F6 F2 free", "beta F7 F1 free", "beta F7 F2 free"))
    nf = nf + tm_no("U6  b3 predicted, psi F7 F6 missing", tm_j(tm_del(M, "psi F7 F6 free")), "F1 F2 | F3 F4 | F5 F6 F7", tm_dc("F6", "F7", "b3"))

    // a predictor block after the second (D15b): b3 predicts F1 in part
    nf = nf + tm_no("P6  F1 <- F5 only, b3 the predictor", tm_j(tm_three(0, ("beta F1 F5 free", "beta F2 F5 free", "beta F2 F6 free", "beta F2 F7 free"))),
                    "F1 F2 | F3 F4 | F5 F6 F7", tm_pp("F1", "b1", "F5", "b3", "F6"))
    // the (e)-pair between b2 and b3
    nf = nf + tm_no("E9  the (e)-pair between b2 and b3", tm_j(tm_three(0, ("beta F5 F3 free", "beta F5 F4 free", "beta F6 F3 free", "beta F6 F4 free", "beta F7 F3 free", "beta F7 F4 free",
                    "psi F5 F3 free", "psi F6 F3 free", "psi F7 F3 free", "psi F5 F4 free", "psi F6 F4 free", "psi F7 F4 free"))),
                    "F1 F2 | F3 F4 | F5 F6 F7", tm_ep("b3", "b2"))

    // a shared item in a predicted block: a free loading, a fixed nonzero one, the outside factor's marker
    L  = tm_blocks(0, fl5, Y15, Y6, Yb, N0, (G0, P))
    nf = nf + tm_no("I1  y7 on G and on the predicted block b2", tm_j((L, "lambda G y7 free")), efl, tm_sh("y7", "G", "b2"))
    nf = nf + tm_no("I2  y9 on G fixed .5", tm_j((L, "lambda G y9 fixed .5")), efl, tm_sh("y9", "G", "b2"))
    nf = nf + tm_no("I3  y7 is G's marker", tm_j((tm_del(L, "metric unitvariance G"), "metric marker G y7")), efl, tm_sh("y7", "G", "b2"))
    nf = nf + tm_no("I5  the predicted block is b1, the exogenous one b2 (D15b)", tm_j((L, "lambda G y7 free")), "F3 F4 | F1 F2", tm_sh("y7", "G", "b1"))
    nf = nf + tm_ok("I4  y7 on G fixed 0 is no loading", tm_j((L, "lambda G y7 fixed 0")), efl,
                    tm_j((tm_blocks(1, fl5, Y15, Y6, Yb, N0, (G0, P)), "lambda G y7 fixed 0")), "1")

    // covariances between the disturbances of two predicted blocks: a partial set, then the (e)-pair
    nf = nf + tm_no("E2  partial disturbance covariances, no path", tm_j(tm_blocks(0, fl5, Y15, Y6, Yb, tm_cr((1, 1 \ 1, 0), 0), (G0, Q, R))), efl,
                    tm_x("F2", "b1", "F3", "b2", "F4"))
    nf = nf + tm_no("E3  the (e)-pair, G -> b1 -> b2", tm_j(tm_blocks(0, fl5, Y15, Y6, Yb, tm_cr(CF, 0), (G0, Q, P))), efl, tm_ep("b2", "b1"))
    nf = nf + tm_no("E4  the (e)-pair, the list reversed", tm_j(tm_blocks(0, fl5, Y15, Y6, Yb, tm_cr(CF, 0), (G0, Q, P))), "F3 F4 | F1 F2", tm_ep("b1", "b2"))
    nf = nf + tm_no("E5  a partial covariance set beside full paths: the partial text",
                    tm_j(tm_blocks(0, fl5, Y15, Y6, Yb, tm_cr((1, 0 \ 0, 0), 0), (G0, Q, P))), efl, tm_x("F1", "b1", "F3", "b2", "F4"))
    // with an outside factor: partial covariance (d); path from the block and covariance (e)
    nf = nf + tm_no("E6  G's disturbance covaries with F3's only", tm_j(tm_blocks(0, fl5, Y15, Y6, Yb, N0, (G0, V, P, D[1]))), efl, tm_md("G", "F3", "F4"))
    nf = nf + tm_no("E7  b2 -> G and a covariance of their disturbances",
                    tm_j(tm_blocks(0, fl5, Y15, Y6, Yb, N0, (G0, P, "beta G F3 free", "beta G F4 free", D))), efl, tm_me("G"))
    nf = nf + tm_no("E8  a disturbance covariance between blocks fixed .3: (h)",
                    tm_j(tm_blocks(0, fl5, Y15, Y6, Yb, N0, (G0, Q, R, "psi F3 F1 fixed .3"))), efl, tm_h("the covariance of F3 and F1"))
    return(nf)
}

end

* ---- S1. echelon text ----------------------------------------------------------------------------
display as text "S1. the echelon text of several blocks, exact"
local n 0
capture noisily mata: st_local("n", strofreal(tm_u_ok()))
if _rc {
    display as error "  S1. tm_u_ok() aborted, rc " _rc
    global TM_NFAIL = ${TM_NFAIL} + 1
}
global TM_NFAIL = ${TM_NFAIL} + `n'

* ---- S2. refusals, exact texts ---------------------------------------------------------------------
display as text "S2. refusals, exact texts, in the specified order of checks"
local n 0
capture noisily mata: st_local("n", strofreal(tm_u_no()))
if _rc {
    display as error "  S2. tm_u_no() aborted, rc " _rc
    global TM_NFAIL = ${TM_NFAIL} + 1
}
global TM_NFAIL = ${TM_NFAIL} + `n'

* ---- S2b. predicted blocks, on canonical texts (D13a) -------------------------------------------------
display as text "S2b. predicted blocks: echelon texts and refusals, exact"
local n 0
capture noisily mata: st_local("n", strofreal(tm_u_pred()))
if _rc {
    display as error "  S2b. tm_u_pred() aborted, rc " _rc
    global TM_NFAIL = ${TM_NFAIL} + 1
}
global TM_NFAIL = ${TM_NFAIL} + `n'

* ---- S3. the surface through dwlsmv on esem_mb_mbf.csv ---------------------------------------------------
display as text "S3. surface, rc 198 with the message in the log"
tm_load

local pb12 "(F1 F2 -> y1-y6) (F3 F4 -> y7-y12)"
local pb6  "(F1 F2 -> y1-y6)"

mata: st_local("mx12", tm_x("F1", "b1", "F3", "b2", "F4"))
mata: st_local("mx21", tm_x("F4", "b1", "F2", "b2", "F1"))
mata: st_local("mm2",  tm_pq("F1", "b1", "F3", "b2", "F4"))
mata: st_local("mnm",  tm_named("F2", "b1", "b2"))
mata: st_local("mht",  tm_ht())
local mrot "rotation() must be geomin; it is the only rotation in this version."
local mnee "rotation() needs efa(); it sets the rotation of the efa() blocks."
local meps "epsilon() must be a positive number."

* (i) two exogenous blocks are fitted (D12b, 2026-12-19; until then an interim refusal, rc 198). The posted
* results are test_esem_mb_post.do's; here the surface: each option reaches its own block
tm_fit "S3i   two blocks are fitted" dwlsmv `pb12', efa(F1 F2) efa(F3 F4)
tm_note "S3i   e(n_efa) 2, the blocks in the order of the options" `=(e(n_efa) == 2 & "`e(efa_b1)'" == "F1 F2" & "`e(efa_b2)'" == "F3 F4")'
tm_fit "S3i2  suboptions and top-level options" ///
    dwlsmv `pb12', efa(F1 F2, rotation(geomin) epsilon(.001)) efa(F3 F4) rotation(geomin) epsilon(.01) rstarts(12)
matrix C2 = e(crit)
matrix R2 = e(rot)
tm_note "S3i2  e(crit): the block's epsilon .001, then the top-level .01" `=(rowsof(C2) == 2 & reldif(C2[1, 1], .001) < 1e-12 & reldif(C2[2, 1], .01) < 1e-12)'
tm_note "S3i2  rstarts(12) is each block's start count" `=(R2[1, colnumb(R2, "starts")] == 12 & R2[2, colnumb(R2, "starts")] == 12)'
tm_fit "S3i3  all cross covariances fixed at 0" dwlsmv `pb12', cov(F1*F3@0 F1*F4@0 F2*F3@0 F2*F4@0) efa(F1 F2) efa(F3 F4)
tm_note "S3i3  e(b) has no between-block covariance" `=(colnumb(e(b), "/cov(F1,F3)") >= . & colnumb(e(b), "/cov(F1,F2)") < .)'
tm_fit "S3i4  the blocks swapped" dwlsmv `pb12', efa(F3 F4) efa(F1 F2)
tm_note "S3i4  b1 is F3 F4" `=("`e(efa_b1)'" == "F3 F4" & "`e(efa_b2)'" == "F1 F2")'

* (ii) block order: b1 is the first efa() option
tm_ref "S3ii  cov(F1*F4@0), blocks F1 F2 then F3 F4" 198 1 "`mx12'" dwlsmv `pb12', cov(F1*F4@0) efa(F1 F2) efa(F3 F4)
tm_note "S3ii  refused before fitting: nothing is posted" `=("`e(cmd)'" == "")'
tm_ref "S3ii2 cov(F1*F4@0), blocks swapped: F3 F4 is b1" 198 1 "`mx21'" dwlsmv `pb12', cov(F1*F4@0) efa(F3 F4) efa(F1 F2)
tm_has "`mx12'"
local ok = !r(found)
tm_note "S3ii2 the first reading's text is absent after the swap" `ok'
tm_ref "S3ii3 some paths between the blocks" 198 1 "`mm2'" dwlsmv `pb12' (F3 <- F1 F2), efa(F1 F2) efa(F3 F4)
tm_note "S3ii3 refused before fitting: nothing is posted" `=("`e(cmd)'" == "")'
tm_ref "S3ii4 a cross covariance fixed at .3 (h)" 198 1 "`mht'" dwlsmv `pb12', cov(F1*F3@.3) efa(F1 F2) efa(F3 F4)
tm_has "efa(): the covariance of"
local ok = r(found)
tm_note "S3ii4 the (h) text names a covariance" `ok'

* (iii) a misspelled option beside two blocks: sem refuses it
tm_misspell "S3iii   rotatoin(geomin) after two blocks" dwlsmv `pb12', efa(F1 F2) efa(F3 F4) rotatoin(geomin)
tm_misspell "S3iii2  epsilonn(.001) after two blocks" dwlsmv `pb12', efa(F1 F2) efa(F3 F4) epsilonn(.001)
tm_misspell "S3iii3  rotatoin(geomin) before two blocks" dwlsmv `pb12', rotatoin(geomin) efa(F1 F2) efa(F3 F4)
tm_misspell "S3iii4  a misspelled suboption of a block" dwlsmv `pb12', efa(F1 F2) efa(F3 F4, epsilonn(.001))

* (iv) the same beside one block
tm_misspell "S3iv   rotatoin(geomin) beside one block" dwlsmv `pb6', efa(F1 F2) rotatoin(geomin)
tm_misspell "S3iv2  epsilonn(.001) beside one block" dwlsmv `pb6', efa(F1 F2) epsilonn(.001)

* (v) rotation()
tm_ref "S3v    rotation(varimax) at top level" 198 0 "`mrot'" dwlsmv `pb6', efa(F1 F2) rotation(varimax)
tm_ref "S3v2   rotation(varimax) as a block suboption" 198 0 "`mrot'" dwlsmv `pb6', efa(F1 F2, rotation(varimax))
tm_ref "S3v3   rotation(varimax) in the second block" 198 0 "`mrot'" dwlsmv `pb12', efa(F1 F2) efa(F3 F4, rotation(varimax))
tm_ref "S3v4   rotation(geomin) without efa()" 198 0 "`mnee'" dwlsmv `pb6', rotation(geomin)

* (viii) epsilon not positive
tm_ref "S3viii   efa(F1 F2, epsilon(-1))" 198 0 "`meps'" dwlsmv `pb6', efa(F1 F2, epsilon(-1))
tm_ref "S3viii2  epsilon(-1) in the second block" 198 0 "`meps'" dwlsmv `pb12', efa(F1 F2) efa(F3 F4, epsilon(-1))
tm_ref "S3viii3  epsilon(0) in a block" 198 0 "`meps'" dwlsmv `pb6', efa(F1 F2, epsilon(0))
tm_ref "S3viii4  epsilon(-1) at top level with efa()" 198 0 "`meps'" dwlsmv `pb6', efa(F1 F2) epsilon(-1)

* (ix) suboptions without names: syntax's rc 100 is refused at 198 by the ado (main session,
*      2026-12-18, probed: rc 100 before the ado mapped it)
local mnam "efa() needs the block's factor names, as in efa(F1 F2)."
tm_ref "S3ix    efa(, epsilon(.001))" 198 0 "`mnam'" dwlsmv `pb6', efa(, epsilon(.001))
tm_ref "S3ix2   a second block with suboptions only" 198 0 "`mnam'" dwlsmv `pb12', efa(F1 F2) efa(, epsilon(.001))

* (vi) one block, y1-y6: the new spellings are the plain fit. A fit that does not run is a failure, and
* the comparisons that need it are skipped (they would only stop the file)
tempname bP bR1 bR2 bA bR bT
tm_fit "S3vi    plain efa(F1 F2)" dwlsmv `pb6', efa(F1 F2)
local fok = $TM_LASTOK
if `fok' {
    matrix `bP' = e(b)
    local nmP : colfullnames `bP'
    local epP = el(e(crit), 1, colnumb(e(crit), "epsilon"))
    tm_fit "S3vi2   efa(F1 F2, rotation(geomin))" dwlsmv `pb6', efa(F1 F2, rotation(geomin))
    if $TM_LASTOK {
        matrix `bR1' = e(b)
        local nmR1 : colfullnames `bR1'
        local d1 = mreldif(`bP', `bR1')
        local ok = ("`nmR1'" == "`nmP'") & !missing(`d1') & (`d1' < 1e-12) & !missing(`epP') & (reldif(el(e(crit), 1, colnumb(e(crit), "epsilon")), `epP') < 1e-12)
        display as text "    mreldif of e(b) against the plain fit: " %9.2e `d1' " (1e-12)"
        tm_note "S3vi2  e(b) and e(crit)[b1,epsilon] equal the plain fit's" `ok'
    }
    tm_fit "S3vi3   rotation(geomin) efa(F1 F2)" dwlsmv `pb6', rotation(geomin) efa(F1 F2)
    if $TM_LASTOK {
        matrix `bR2' = e(b)
        local nmR2 : colfullnames `bR2'
        local d2 = mreldif(`bP', `bR2')
        local ok = ("`nmR2'" == "`nmP'") & !missing(`d2') & (`d2' < 1e-12) & !missing(`epP') & (reldif(el(e(crit), 1, colnumb(e(crit), "epsilon")), `epP') < 1e-12)
        display as text "    mreldif of e(b) against the plain fit: " %9.2e `d2' " (1e-12)"
        tm_note "S3vi3  e(b) and e(crit)[b1,epsilon] equal the plain fit's" `ok'
    }
}

* (vii) a block's epsilon overrides the top-level one
tm_fit "S3vii   efa(F1 F2, epsilon(.001)) epsilon(.01)" dwlsmv `pb6', efa(F1 F2, epsilon(.001)) epsilon(.01)
local okA = $TM_LASTOK
if `okA' {
    matrix `bA' = e(b)
    local nmA : colfullnames `bA'
    local eA = el(e(crit), 1, colnumb(e(crit), "epsilon"))
}
tm_fit "S3vii2  efa(F1 F2) epsilon(.001)" dwlsmv `pb6', efa(F1 F2) epsilon(.001)
local okR = $TM_LASTOK
if `okR' {
    matrix `bR' = e(b)
    local nmR : colfullnames `bR'
    local eR = el(e(crit), 1, colnumb(e(crit), "epsilon"))
}
tm_fit "S3vii3  efa(F1 F2) epsilon(.01)" dwlsmv `pb6', efa(F1 F2) epsilon(.01)
local okT = $TM_LASTOK
if `okT' {
    matrix `bT' = e(b)
    local eT = el(e(crit), 1, colnumb(e(crit), "epsilon"))
}
if `okA' & `okR' {
    local d3 = mreldif(`bA', `bR')
    local ok = ("`nmA'" == "`nmR'") & !missing(`d3') & (`d3' < 1e-12) & (reldif(`eA', .001) < 1e-12) & (reldif(`eR', .001) < 1e-12)
    display as text "    block epsilon(.001) with top-level epsilon(.01): e(crit)[b1,epsilon] " %9.3g `eA' ", mreldif of e(b) against epsilon(.001) alone " %9.2e `d3' " (1e-12)"
    tm_note "S3vii  the block's epsilon wins: e(crit)[b1,epsilon] .001 and e(b) of the .001 fit" `ok'
}
if `okT' & `okR' {
    local d4 = mreldif(`bT', `bR')
    local ok = (reldif(`eT', .01) < 1e-12) & (reldif(`eT', `eR') > 1e-3) & !missing(`d4') & (`d4' > 0)
    display as text "    non-vacuity: e(crit)[b1,epsilon] " %9.3g `eT' " vs " %9.3g `eR' ", mreldif of the two e(b) " %9.2e `d4' " (must be > 0)"
    tm_note "S3vii  non-vacuity: epsilon(.01) alone gives another e(crit)[b1,epsilon] and another e(b)" `ok'
}

* ---- S4. predicted blocks through the command (D13a), on esem_mb_mbo.csv (y1-y15) ----------------------
display as text "S4. predicted blocks: O1 and the refusals at the surface"
import delimited using "fixtures/data/esem_mb_mbo.csv", clear varnames(1) delimiters(",")
local ef  "efa(F1 F2) efa(F3 F4)"
local bp  "`pb12' (F3 F4 <- F1 F2)"
local bo  "`pb12' (G -> y13-y15) (F1 F2 <- G) (F3 F4 <- F1 F2)"
local bt  "`pb12' (G -> y13-y15) (F1 F2 F3 F4 <- G)"

* O1: the translation of a model under some user options; canon and what was freed go to the caller
capture program drop tm_tr
program tm_tr
    args label model opts blocks
    capture noisily _dwlsmv_translate , paths(`model') semopts(`opts') metric(unitvariance) efa(`blocks')
    local rc = _rc
    tm_note "`label': translated" `=(`rc' == 0)'
    c_local canon ""
    c_local freed ""
    if !`rc' {
        c_local canon `"`r(canon)'"'
        c_local freed `"`r(efacov)'"'
    }
end
local bb "F1 F2 | F3 F4"
tm_tr "S4o   plain" "`bp'" "" "`bb'"
local c0 `"`canon'"'
tm_note "S4o   the one pair of the predicted block is freed, none of the exogenous block" `=("`freed'" == "cov(e.F3*e.F4)")'
tm_note "S4o   the free line is in the text" `=(strpos(`"`c0'"', "psi F4 F3 free") > 0)'
local i 0
foreach u in "cov(e.F3*e.F4)" "cov(e.F4*e.F3)" "covstructure(e.F3 e.F4, unstructured)" {
    local ++i
    tm_tr "S4o`i'  the user's own `u'" "`bp'" "`u'" "`bb'"
    tm_note "S4o`i'  changes nothing" `=(`"`canon'"' == `"`c0'"' & `"`c0'"' != "")'
}
tm_tr "S4o4  chain G -> b1 -> b2" "`bo'" "" "`bb'"
tm_note "S4o4  both blocks' pairs are freed, no pair across blocks" `=("`freed'" == "cov(e.F1*e.F2) cov(e.F3*e.F4)")'
tm_tr "S4o5  two exogenous blocks" "`pb12'" "" "`bb'"
tm_note "S4o5  nothing is freed" `=("`freed'" == "")'
tm_tr "S4o6  m = 3 predicted by G" "(F1 F2 F3 -> y1-y12) (G -> y13-y15) (F1 F2 F3 <- G)" "" "F1 F2 F3"
tm_note "S4o6  the three pairs are freed" `=("`freed'" == "cov(e.F1*e.F2) cov(e.F1*e.F3) cov(e.F2*e.F3)")'
tm_tr "S4o8  three predicted blocks, b3 included (D15b)" "(F1 F2 -> y1-y4) (F3 F4 -> y5-y8) (F5 F6 -> y9-y12) (G -> y13-y15) (F1 F2 F3 F4 F5 F6 <- G)" "" "F1 F2 | F3 F4 | F5 F6"
tm_note "S4o8  the pairs of all three are freed" `=("`freed'" == "cov(e.F1*e.F2) cov(e.F3*e.F4) cov(e.F5*e.F6)")'
tm_tr "S4o7  a one-factor block predicted by b1" "`pb6' (F3 -> y7-y12) (F3 <- F1 F2)" "" "F1 F2 | F3"
tm_note "S4o7  it has no pair" `=("`freed'" == "")'

* the user fixes the pair: refused, however it is written
mata: st_local("mdc", tm_dc("F3", "F4", "b2"))
local i 0
foreach u in "cov(e.F3*e.F4@0)" "cov(e.F4*e.F3@0)" "cov(e.F3*e.F4@.3)" "covstructure(e.F3 e.F4, diagonal)" {
    local ++i
    tm_ref "S4z`i'  `u'" 198 1 "`mdc'" dwlsmv `bp', `u' `ef'
    tm_note "S4z`i'  nothing is posted" `=("`e(cmd)'" == "")'
}
mata: st_local("mdc1", tm_dc("F1", "F2", "b1"))
tm_ref "S4z5  one block predicted by G, cov(e.F1*e.F2@0)" 198 1 "`mdc1'" dwlsmv `pb6' (G -> y13-y15) (F1 F2 <- G), cov(e.F1*e.F2@0) efa(F1 F2)

* the refusals, rc 198 exactly
mata: st_local("m1", tm_pp("F3", "b2", "F1", "b1", "F2"))
tm_ref "S4r1  partial paths: F3 <- F1, F4 <- F1 F2" 198 1 "`m1'" dwlsmv `pb12' (F3 <- F1) (F4 <- F1 F2), `ef'
mata: st_local("m2", tm_pq("F1", "b1", "F3", "b2", "F4"))
tm_ref "S4r2  F3 <- F1 F2 only" 198 1 "`m2'" dwlsmv `pb12' (F3 <- F1 F2), `ef'
tm_ref "S4r3  a path fixed at 0 is no path: F3 <- F1 F2@0, F4 <- F1 F2" 198 1 "`m1'" dwlsmv `pb12' (F3 <- F1 F2@0) (F4 <- F1 F2), `ef'
mata: st_local("m4", tm_po("G", "F1", "b1", "F2"))
tm_ref "S4r4  G predicts F1 only" 198 1 "`m4'" dwlsmv `pb12' (G -> y13-y15) (F1 <- G), `ef'
mata: st_local("m5", tm_pw("F2", "F1", "b1"))
tm_ref "S4r5  a path within b1" 198 1 "`m5'" dwlsmv `pb12' (F2 <- F1), `ef'
mata: st_local("m5b", tm_pw("F4", "F3", "b2"))
tm_ref "S4r5b a path within the predicted block" 198 1 "`m5b'" dwlsmv `bp' (F4 <- F3), `ef'
mata: st_local("m6", tm_ep("b2", "b1"))
tm_ref "S4r6  the (e)-pair between two predicted blocks" 198 1 "`m6'" dwlsmv `bo', cov(e.F1*e.F3 e.F1*e.F4 e.F2*e.F3 e.F2*e.F4) `ef'
tm_ref "S4r7  the (e)-pair with an exogenous block: sem's rc 498" 498 0 "errors (e.varname) may not be correlated with other variables" ///
    dwlsmv `bp', cov(F1*e.F3 F1*e.F4 F2*e.F3 F2*e.F4) `ef'
tm_has "efa():"
tm_note "S4r7  and none of our texts" `=(r(found) == 0)'
mata: st_local("m8", tm_sh("y7", "G", "b2"))
tm_ref "S4r8  a shared item in the predicted block, G at unit variance" 198 1 "`m8'" ///
    dwlsmv `bp' (G -> y7 y13-y15), metric(unitvariance) `ef'
tm_ref "S4r9  the shared item is G's marker (metric(marker))" 198 1 "`m8'" dwlsmv `bp' (G -> y7@1 y13-y15), `ef'
mata: st_local("m10", tm_x("F1", "b1", "F3", "b2", "F4"))
tm_ref "S4r10 partial covariances between two predicted blocks" 198 1 "`m10'" dwlsmv `bt', cov(e.F1*e.F3) `ef'
* the (h) text is checked in full at the Mata level; a line this long wraps in the log
tm_ref "S4r11 a path into the block fixed at .5" 198 1 "efa(): the path F3 <- F1 is constrained. `mht'" dwlsmv `pb12' (F3 <- F1@.5 F2) (F4 <- F1 F2), `ef'
tm_ref "S4r12 a tie between two disturbance covariances" 198 1 "efa(): the covariance of F1 and F2 is constrained. `mht'" ///
    dwlsmv `bt', cov(e.F1*e.F2@a e.F3*e.F4@a) `ef'

* every admitted predicted model is fitted, with the role of each block (D13c, 2026-12-21; until then an interim
* refusal, rc 198). The posted results are test_esem_mb_pred_post.do's; here only the surface is checked
capture program drop tm_roles
program tm_roles
    args label want
    if !$TM_LASTOK exit
    local got
    forvalues k = 1/`=e(n_efa)' {
        local got `got' `e(efa_role_b`k')'
    }
    tm_note "`label': the roles are `want' (`got')" `=("`got'" == "`want'")'
end
tm_fit "S4n1  b1 -> b2" dwlsmv `bp', `ef'
tm_roles "S4n1" "exogenous predicted"
tm_fit "S4n2  b1 -> b2, the options swapped" dwlsmv `bp', efa(F3 F4) efa(F1 F2)
tm_roles "S4n2" "predicted exogenous"
tm_fit "S4n3  G -> b1 -> b2" dwlsmv `bo', `ef'
tm_roles "S4n3" "predicted predicted"
tm_fit "S4n4  one block predicted by G" dwlsmv `pb6' (G -> y13-y15) (F1 F2 <- G), efa(F1 F2)
tm_roles "S4n4" "predicted"
tm_fit "S4n5  two predicted blocks, all covariances of their disturbances" ///
    dwlsmv `bt', cov(e.F1*e.F3 e.F1*e.F4 e.F2*e.F3 e.F2*e.F4) `ef'
tm_roles "S4n5" "predicted predicted"
* on esem_mb_mbg.csv, whose data have this structure (changed after a run, 2026-12-21: on mbo's data, generated
* with G -> b1 -> b2, the fit does not converge)
preserve
import delimited using "fixtures/data/esem_mb_mbg.csv", clear varnames(1) delimiters(",")
tm_fit "S4n6  b1 -> G -> b2 and cov(e.G*e.F3 e.G*e.F4), admitted (owner, 2026-12-17)" ///
    dwlsmv (F1 F2 -> y1-y6) (G -> y7-y9) (F3 F4 -> y10-y15) (G <- F1 F2) (F3 F4 <- G), cov(e.G*e.F3 e.G*e.F4) `ef'
tm_roles "S4n6" "exogenous predicted"
restore
* every path fixed at 0: no path in the text, but sem names the block's parameters as disturbances
tm_fit "S4n7  (F3 F4 <- F1@0 F2@0)" dwlsmv `pb12' (F3 F4 <- F1@0 F2@0), `ef'
tm_roles "S4n7" "exogenous predicted"
* a loop through two blocks passes the surface and is Module 3's refusal, rc 3498 (D13a)
tm_ref "S4n8  a feedback loop b1 -> b2 -> b1" 3498 0 "cyclic beta paths are not supported" ///
    dwlsmv `bp' (F1 F2 <- F3 F4), `ef'

adopath - "`here'/src/ado"
adopath - "`here'/build"

mata: st_local("nm", strofreal(TM_N))
local nchk = ${TM_NCHK}
local nfail = ${TM_NFAIL}
global TM_NFAIL
global TM_NCHK
global TM_LASTOK

if `nfail' {
    display as error _n "test_esem_mb_surface: `nfail' failure(s); Stata-level checks `nchk', Mata-level checks `nm'"
    exit 9
}
display as result "test_esem_mb_surface: the echelon text of several blocks is exact, every refusal has its own text in the specified order, the surface numbers the blocks by the order of the efa() options, a misspelled option is refused by sem at rc 198, rotation() and epsilon() resolve block over top level, and one block with rotation(geomin) is the plain fit (Stata-level checks `nchk', Mata-level checks `nm')"
exit 0
