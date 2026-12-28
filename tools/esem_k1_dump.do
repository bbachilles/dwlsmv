*! dwlsmv -- K = 1 bit-identity gate for the ESEM/EFA rotation path (release D, sessions D11a, D11b)
*!
*! A diagnostic, not a pass/fail test. Fits 16 single-block models (case_E/F/G, esem_i to iv, sh, rc;
*! epsilon()/rstarts() and standardized variants; an m = 1 block; an unconverged and an inadmissible
*! efa() fit, which post no e(V); a plain CFA; since 2026-12-20, D15a, a block of every factor with a
*! residual covariance, fit16) through dwlsmv and writes EVERY e() result that
*! st_dir() lists (macros, numeric scalars, matrices with their stripes) to a text file, one value per
*! line, numbers in %21x. Line: fit <TAB> kind <TAB> e(name) <TAB> key <TAB> value. A matrix gives a
*! dim, a rows and a cols line, then one line per element keyed by its row and column stripes
*! (eq:name|eq:name), not by position, so that a column moved or dropped is compared by name.
*!
*! D11a (2026-12-18) compared two files of the earlier, fixed-list version byte for byte (cmp). D11b
*! renames e() results, so its gate compares the files through an explicit old-to-new map:
*! tools/esem_k1_compare.do.
*!
*! Run from a scratch folder (Stata names the log after the do-file, in the working directory):
*!     StataMP-64.exe /e do <repo>/tools/esem_k1_dump.do <repo> <scratch>/out.txt
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek
args repo out
version 16
clear all
set more off
cd "`repo'"
quietly do tools/build_mlib.do
local here `c(pwd)'
adopath ++ "`here'/build"
adopath ++ "`here'/src/ado"
mata: mata mlib index

mata:
string scalar kd_stripe(string matrix st)
{
    return(invtokens((st[., 1] :+ ":" :+ st[., 2])'))
}

void kd_line(real scalar fh, string scalar tag, string scalar kind, string scalar nm,
    string scalar key, string scalar val)
{
    fput(fh, tag + char(9) + kind + char(9) + nm + char(9) + key + char(9) + val)
}

void kd_dump(string scalar tag, real scalar fh)
{
    string colvector nm
    string matrix rs, cs
    string scalar en
    real matrix X
    real scalar i, j, k

    nm = sort(st_dir("e()", "macro", "*"), 1)
    for (k = 1; k <= rows(nm); k++) {
        en = "e(" + nm[k] + ")"
        kd_line(fh, tag, "macro", en, "-", st_global(en))
    }
    nm = sort(st_dir("e()", "numscalar", "*"), 1)
    for (k = 1; k <= rows(nm); k++) {
        en = "e(" + nm[k] + ")"
        kd_line(fh, tag, "scalar", en, "-", sprintf("%21x", st_numscalar(en)))
    }
    nm = sort(st_dir("e()", "matrix", "*"), 1)
    for (k = 1; k <= rows(nm); k++) {
        en = "e(" + nm[k] + ")"
        X = st_matrix(en)
        kd_line(fh, tag, "matrix", en, "dim", strofreal(rows(X)) + "x" + strofreal(cols(X)))
        if (rows(X) == 0 | cols(X) == 0) {
            continue
        }
        rs = st_matrixrowstripe(en)
        cs = st_matrixcolstripe(en)
        kd_line(fh, tag, "matrix", en, "rows", kd_stripe(rs))
        kd_line(fh, tag, "matrix", en, "cols", kd_stripe(cs))
        for (i = 1; i <= rows(X); i++) {
            for (j = 1; j <= cols(X); j++) {
                kd_line(fh, tag, "matrix", en,
                    rs[i, 1] + ":" + rs[i, 2] + "|" + cs[j, 1] + ":" + cs[j, 2],
                    sprintf("%21x", X[i, j]))
            }
        }
    }
}
end

mata: KD_FH = fopen("`out'", "w")

local n 0
foreach spec in ///
    "case_E|(F1 F2 -> y1-y6)|efa(F1 F2)" ///
    "case_F|(F1 F2 F3 -> y1-y9)|efa(F1 F2 F3)" ///
    "case_G|(F1 F2 -> y1-y6)|efa(F2 F1)" ///
    "case_E|(F1 F2 -> y1-y6)|efa(F1 F2) epsilon(.001) rstarts(40)" ///
    "case_E|(F1 -> y1-y6)|efa(F1)" ///
    "esem_i|(F1 F2 -> y1-y6) (G -> y7-y9) (G <- F1 F2)|efa(F1 F2) metric(unitvariance)" ///
    "esem_ii|(F1 F2 F3 -> y1-y9) (G1 -> y10-y12) (G2 -> y13-y15) (G1 <- F1 F2 F3) (G2 <- F1 F2 F3 G1)|efa(F1 F2 F3) metric(unitvariance)" ///
    "esem_iii|(F1 F2 -> y1-y6) (G -> y7-y9)|efa(F1 F2) metric(unitvariance)" ///
    "esem_iv|(F1 F2 -> y1-y6) (G -> y7-y9) (G <- F1 F2)|efa(F1 F2) metric(unitvariance)" ///
    "esem_sh|(F1 F2 -> y1-y6) (G -> y7 y8 y9 y4) (G <- F1 F2)|efa(F1 F2) metric(unitvariance)" ///
    "esem_rc|(F1 F2 -> y1-y6) (G -> y7-y9), cov(e.y2*e.y5 e.y3*e.y8)|efa(F1 F2) metric(unitvariance)" ///
    "esem_i|(F1 F2 -> y1-y6) (G -> y7-y9) (G <- F1 F2)|efa(F1 F2) standardized" ///
    "case_F|(F1 F2 F3 F4 -> y1-y9)|efa(F1 F2 F3 F4)" ///
    "mg_P|(F1 F2 -> y1-y5)|efa(F1 F2)" ///
    "case_E|(F1 -> y1-y3) (F2 -> y4-y6)|metric(unitvariance)" ///
    "esem_i|(F1 F2 -> y1-y6), cov(e.y1*e.y2)|efa(F1 F2)" {
    local ++n
    gettoken f rest : spec, parse("|")
    gettoken bar rest : rest, parse("|")
    gettoken mdl rest : rest, parse("|")
    gettoken bar opts : rest, parse("|")
    quietly import delimited using "fixtures/data/`f'.csv", clear varnames(1) delimiters(",")
    ereturn clear
    if strpos(`"`mdl'"', ",") {
        capture noisily quietly dwlsmv `mdl' `opts'
    }
    else {
        capture noisily quietly dwlsmv `mdl', `opts'
    }
    local rc = _rc
    mata: kd_line(KD_FH, "fit`n'", "fit", "`f'", "rc", "`rc'")
    if `rc' == 0 {
        mata: kd_dump("fit`n'", KD_FH)
    }
    display "fit `n' `f' rc `rc'"
}
mata: fclose(KD_FH)
display "kdump done `n'"
