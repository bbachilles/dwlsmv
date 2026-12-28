*! dwlsmv -- bit-identity gate for several EXOGENOUS efa() blocks (release D, session D13b, 2026-12-21)
*!
*! A diagnostic, not a pass/fail test. The K > 1 companion of tools/esem_k1_dump.do (its dump code, its file
*! format, every number in %21x): ten fits of several exogenous blocks through dwlsmv, on the esem_mb data. Run it
*! at two commits and compare the two files byte for byte (cmp).
*!
*! Run from a scratch folder, through a wrapper do-file (a path argument renames Stata's batch log):
*!     do <repo>/tools/esem_mb_exog_dump.do <repo> <scratch>/out.txt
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

local two "(F1 F2 -> y1-y6) (F3 F4 -> y7-y12)"
local n 0
foreach spec in ///
    "mbf|`two'|efa(F1 F2) efa(F3 F4)" ///
    "mbz|`two', cov(F1*F3@0 F1*F4@0 F2*F3@0 F2*F4@0)|efa(F1 F2) efa(F3 F4)" ///
    "mbi|(F1 F2 -> y1-y6) (F3 F4 -> y4 y7-y12)|efa(F1 F2) efa(F3 F4)" ///
    "mbr|`two', cov(e.y2*e.y8)|efa(F1 F2) efa(F3 F4)" ///
    "mbf|`two'|efa(F4 F3, epsilon(.002)) efa(F2 F1)" ///
    "mbf|(F1 -> y1-y6) (F3 F4 -> y7-y12)|efa(F1) efa(F3 F4)" ///
    "mbc|`two' (F5 F6 F7 -> y13-y21)|efa(F1 F2) efa(F3 F4) efa(F5 F6 F7)" ///
    "mbg|(F1 F2 -> y1-y6) (G -> y7-y9) (F3 F4 -> y10-y15) (G <- F1 F2 F3 F4)|efa(F1 F2) efa(F3 F4) metric(unitvariance)" ///
    "mbo|`two' (G -> y13-y15)|efa(F1 F2) efa(F3 F4) metric(unitvariance)" ///
    "mbo|`two' (G -> y13-y15)|efa(F2 F1) efa(F3 F4) metric(unitvariance) standardized" {
    local ++n
    gettoken f rest : spec, parse("|")
    gettoken bar rest : rest, parse("|")
    gettoken mdl rest : rest, parse("|")
    gettoken bar opts : rest, parse("|")
    quietly import delimited using "fixtures/data/esem_mb_`f'.csv", clear varnames(1) delimiters(",")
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
