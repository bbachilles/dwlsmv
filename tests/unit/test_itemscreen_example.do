*! The itemscreen help example, build/dwlsmv_example_anxiety.dta (tools/build_example.do): what the help says about it.
*!
*!   1  the dataset is fixtures/data/itemscreen_example.csv, value for value in file order; every item has its wording and value labels
*!   2  itemscreen lists the two built-in pairs and no other: worry2 - worry5 first, about equal; tense3 - tense6 second, tense3 named
*!   3  without worry5 and tense6 no pair is listed
*!   4  efacompare: with all items T3 rejects two and three factors at .05 and does not reject four; without the two items it does not reject two
*!   5  the four-factor solution has a factor of worry2 and worry5 and one of tense3 and tense6: their largest loadings, and nobody else's
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16
clear all
set more off
set linesize 120

quietly do tools/build_mlib.do
adopath ++ "`c(pwd)'/build"
adopath ++ "`c(pwd)'/src/ado"
mata: mata mlib index
quietly do tools/build_example.do

global ISE_NF 0
program ise_ck
    gettoken ok what : 0
    if `ok' == 1 display as text `"ok:`what'"'
    else {
        display as error `"FAIL:`what'"'
        global ISE_NF = $ISE_NF + 1
    }
end

mata:
// for each row the column with the largest value, columns numbered in the order in which they come; missing if a value is
real rowvector ise_group(real matrix L)
{
    real scalar j, k, n
    real rowvector g, id
    real matrix w
    real colvector i
    g  = J(1, rows(L), .)
    id = J(1, cols(L), .)
    n  = 0
    if (missing(L)) return(g)
    for (j = 1; j <= rows(L); j++) {
        i = w = .
        maxindex(L[j, .], 1, i, w)
        k = i[1]
        if (id[k] == .) id[k] = ++n
        g[j] = id[k]
    }
    return(g)
}
end

* ---- 1 -----------------------------------------------------------------------
tempname A B P T L
quietly import delimited using "fixtures/data/itemscreen_example.csv", clear varnames(1) delimiters(",") stringcols(_all)
quietly destring _all, replace
mkmat _all, matrix(`A')
quietly use "build/dwlsmv_example_anxiety.dta", clear
mkmat worry1-tense8, matrix(`B')
local same = rowsof(`A') == 1000 & rowsof(`B') == 1000 & colsof(`A') == 16 & colsof(`B') == 16
if `same' local same = mreldif(`A', `B') == 0
ise_ck `same' the data are the fixture's
local lab 1
foreach v of varlist worry1-tense8 {
    local w : variable label `v'
    local q : value label `v'
    if `"`w'"' == "" | "`q'" != "freq" local lab 0
}
ise_ck `lab' every item has its wording and value labels

* ---- 2 -----------------------------------------------------------------------
local all worry1-tense8
local kept worry1-worry4 worry6-tense5 tense7 tense8
quietly itemscreen `all'
local n = r(n_high) + r(n_moderate) + r(n_some)
local high = r(n_high)
ise_ck `=`n' == 2 & `high' == 2' two pairs listed, both at .30 or more
if `n' == 2 {
    matrix `P' = r(pairs)
    matrix list `P'
    ise_ck `=`P'[1, 1] == 2 & `P'[1, 2] == 5 & `P'[1, 7] == 0' first worry2 - worry5, about equal
    ise_ck `=`P'[2, 1] == 11 & `P'[2, 2] == 14 & `P'[2, 7] == 11' second tense3 - tense6, tense3 named
}

* ---- 3 -----------------------------------------------------------------------
quietly itemscreen `kept'
ise_ck `=r(p) == 14 & r(n_high) + r(n_moderate) + r(n_some) == 0' without worry5 and tense6 no pair is listed

* ---- 4 -----------------------------------------------------------------------
* columns of r(table): m df status conv T3 p ...
efacompare `all', maxfactors(4)
matrix `T' = r(table)
ise_ck `=`T'[2, 3] == 1 & `T'[3, 3] == 1 & `T'[4, 3] == 1' two, three and four factors are fitted
ise_ck `=`T'[2, 6] < .05 & `T'[3, 6] < .05' two and three factors are rejected
ise_ck `=`T'[4, 6] > .05 & `T'[4, 6] < .' four factors are not
efacompare `kept', maxfactors(3)
matrix `T' = r(table)
ise_ck `=`T'[1, 3] == 1 & `T'[1, 6] < .05' without the two items: one factor is rejected
ise_ck `=`T'[2, 3] == 1 & `T'[2, 6] > .05 & `T'[2, 6] < .' without the two items: two factors are not

* ---- 5 -----------------------------------------------------------------------
quietly dwlsmv (F1 F2 F3 F4 -> `all'), efa(F1 F2 F3 F4)
matrix `L' = J(16, 4, .)
local j 0
foreach v of varlist `all' {
    local ++j
    forvalues f = 1/4 {
        matrix `L'[`j', `f'] = abs(_b[`v':F`f'])
    }
}
matrix list `L', format(%6.3f)
mata: st_matrix("ise_g", ise_group(st_matrix("`L'")))
local g
forvalues j = 1/16 {
    local g `g' `=ise_g[1, `j']'
}
display as text "factor with the largest loading, numbered as they come: `g'"
ise_ck `="`g'" == "1 2 1 1 2 1 1 1 3 3 4 3 3 4 3 3"' the two pairs are two of the four factors

if $ISE_NF {
    display as error "test_itemscreen_example: $ISE_NF check(s) failed"
    exit 9
}
display as result "test_itemscreen_example: all checks passed"
exit 0
