*! The correlations itemscreen's network starts from, for the seven data cases of gen_itemscreen.R: r(R), or
*! r(R_smooth) where the matrix was smoothed. Input of fixtures/generate/gen_itemscreen_eganet.R.
*!     do tools/export_itemscreen_r.do outfile       (repository root; use a file outside the repository)
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek
args out
version 16
clear all
set more off
quietly do tools/build_mlib.do
adopath ++ "`c(pwd)'/build"
adopath ++ "`c(pwd)'/src/ado"
mata: mata mlib index
tempname fh S
file open `fh' using "`out'", write text replace
file write `fh' "case,N,p,smoothed,row,col,value" _n
foreach cs in clean pair cluster smooth unlinked none three {
    quietly import delimited using "fixtures/data/itemscreen_`cs'.csv", clear delimiters(",") varnames(1)
    quietly itemscreen *
    local N = r(N)
    local p = r(p)
    local sm = r(smoothed)
    if `sm' matrix `S' = r(R_smooth)
    else    matrix `S' = r(R)
    forvalues j = 1/`p' {
        forvalues i = `=`j' + 1'/`p' {
            file write `fh' "`cs',`N',`p',`sm',`i',`j'," %21.17g (`S'[`i', `j']) _n
        }
    }
}
file close `fh'
display as result "wrote `out'"
