*! Executed under StataMP 18 on 2026-12-30 (results: spec Module 12, Clustered data). Stata 16.1, the same day: the same answers (E-090)
*! Probe, not a test: what Stata does with the pieces vce(cluster) needs (spec Module 12, "First, before any of this").
*!   P1 one df per row in Stata's coefficient table      P2 a fractional e(df_r) in test and lincom
*!   P3 test with a singular e(V)                        P4 jackknife and nojackknife in one syntax call
*!   P5 does the data signature notice two persons who swap clusters, and a new sort order
*!   P6 fractional df in Mata's t and F functions        P7 string cluster ids in marksample/markout and the signature
*! From any directory: do <repo>/tools/probe_cluster_host.do ; then grep -a "^P[0-9]" in the log.
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek
version 16
clear all
set more off
set linesize 200
display "P0|Stata `c(stata_version)', `c(processors)' processors"

program post1, eclass
    args dfr
    tempname b V
    matrix `b' = (1, .5, 2)
    matrix `V' = (.25, .05, 0 \ .05, .04, 0 \ 0, 0, 1)
    matrix colnames `b' = a b c
    matrix colnames `V' = a b c
    matrix rownames `V' = a b c
    ereturn post `b' `V'
    ereturn scalar df_r = `dfr'
end

* ---- P1
post1 7.3
matrix B = e(b)
matrix W = e(V)
matrix D = (2.5, 7.3, 40)
matrix colnames D = a b c
foreach o in "dfmatrix(D)" "dfmatrix(D) dfci" "dfmatrix(D) nodfpvalue" {
    capture noisily _coef_table, bmatrix(B) vmatrix(W) `o'
    display "P1|`o'|rc " _rc
    if !_rc {
        matrix T = r(table)
        matrix list T
        display "P1|`o'|df " T[7,1] " " T[7,2] " " T[7,3] "|p1 " %12.0g T[4,1] " want " %12.0g 2*ttail(2.5, 2) "|ll1 " %12.0g T[5,1] " want " %12.0g 1 - invttail(2.5, .025)*.5
    }
}
ereturn display

* ---- P2
test a
display "P2|test one|F " r(F) " df_r " r(df_r) " p " %12.0g r(p) " want " %12.0g Ftail(1, 7.3, 4)
test a b
display "P2|test two|F " r(F) " df_r " r(df_r) " p " %12.0g r(p) " want " %12.0g Ftail(2, 7.3, r(F))
lincom a - b
display "P2|lincom|df " r(df) " p " %12.0g r(p) " want " %12.0g 2*ttail(7.3, abs(r(estimate)/r(se))) "|ub " %12.0g r(ub) " want " %12.0g r(estimate) + invttail(7.3, .025)*r(se)
capture noisily nlcom _b[a]*_b[b]
display "P2|nlcom rc " _rc

* ---- P3: rank 2 of 3
program post2, eclass
    tempname b V
    matrix `b' = (1, .5, 2)
    matrix `V' = (1, 0, 1 \ 0, 1, 1 \ 1, 1, 2)
    matrix colnames `b' = a b c
    matrix colnames `V' = a b c
    matrix rownames `V' = a b c
    ereturn post `b' `V'
    ereturn scalar df_r = 7.3
end
post2
capture noisily test a b c
display "P3|rc " _rc "|df " r(df) "|drop " r(drop) "|F " r(F) "|p " r(p)

* ---- P4
program syn1
    syntax varname [, JACKknife NOJACKknife *]
    display "P4|both declared|[`0']|jackknife=`jackknife'|nojackknife=`nojackknife'|rest=`options'"
end
program syn2
    syntax varname [, NOJACKknife *]
    local nj `nojackknife'
    local 0 , `options'
    syntax [, JACKknife]
    display "P4|no first|nojackknife=`nj'|jackknife=`jackknife'"
end
sysuse auto, clear
foreach o in "jackknife" "nojackknife" "jackknife nojackknife" "nojackknife jackknife" "nojack" "jack" "" {
    capture noisily syn1 rep78, `o'
    display "P4|syn1 [`o']|rc " _rc
    capture noisily syn2 rep78, `o'
    display "P4|syn2 [`o']|rc " _rc
}

* ---- P5, P7
clear
set seed 1
set obs 60
generate id = 1 + mod(_n, 6)
generate y1 = runiform() > .5
generate y2 = runiform() > .4
generate long order = _n
generate str3 sid = "s" + string(id)
replace y1 = 0 in 1
replace y1 = 1 in 2
quietly _datasignature y1 y2 id
local s0 `r(datasignature)'
quietly _datasignature y1 y2 id if _n > 5
display "P5|with if|" ("`s0'" != "`r(datasignature)'")
preserve
local a = id[1]
local b = id[2]
replace id = `b' in 1
replace id = `a' in 2
quietly _datasignature y1 y2 id
display "P5|swap of two persons noticed|" ("`s0'" != "`r(datasignature)'") "|`s0'|`r(datasignature)'"
restore
preserve
gsort -order
quietly _datasignature y1 y2 id
display "P5|new sort order changes it|" ("`s0'" != "`r(datasignature)'")
restore
capture noisily _datasignature y1 y2 sid
display "P7|string id in the signature|rc " _rc
replace sid = "" in 7
generate byte touse = 1
capture noisily markout touse sid
display "P7|markout with a string|rc " _rc "|touse[7] " touse[7]
replace touse = 1
capture noisily markout touse sid, strok
display "P7|markout strok|rc " _rc "|touse[7] " touse[7] "|sum " 

* ---- P6
mata:
void p6()
{
    printf("P6|invttail %21.0g|ttail %21.0g|Ftail %21.0g|small df %21.0g\n", invttail(2.5, .025), ttail(2.5, 2), Ftail(1.7, 3.4, 2), invttail(.9, .025))
}
p6()
end
display "P6|ado side|" %21.0g invttail(2.5, .025) "|" %21.0g ttail(2.5, 2) "|" %21.0g Ftail(1.7, 3.4, 2)
display "P9|done"
