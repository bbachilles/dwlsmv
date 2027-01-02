*! itemscreen against EGAnet 2.5.0's UVA(), from the same correlations (spec Module 12, Item screening, Checks, last row).
*!
*! Reference: fixtures/expected/itemscreen_eganet.csv (gen_itemscreen_eganet.R). For each data case:
*!   1  the matrix the network starts from is the one EGAnet was given, within 1e-10: far below the 1e-4 of the
*!      scores, and above what another processor count or Stata version can change in Stage 1
*!   2  the same level and gamma
*!   3  the scores within 1e-4 (the spec's bound, chosen after measuring: the design note's check agreed to 3e-5)
*! The links are printed, not asserted: the spec asks for the level and the scores.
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

global TIE_NF 0
program tie_ck
    gettoken ok what : 0
    if `ok' == 1 display as text `"ok:`what'"'
    else {
        display as error `"FAIL:`what'"'
        global TIE_NF = $TIE_NF + 1
    }
end

mata:
real scalar tie_ref(string scalar cs, string scalar what)
{
    external string matrix TIE_D
    real colvector at
    at = selectindex((TIE_D[., 1] :== cs) :& (TIE_D[., 2] :== what))
    if (length(at) != 1) _error("reference value not found")
    return(strtoreal(TIE_D[at[1], 5]))
}
// largest absolute difference below the diagonal; missing if a value is
real scalar tie_dist(real matrix M, string scalar cs, string scalar what)
{
    external string matrix TIE_D
    real colvector at, d
    real scalar q, p
    p = rows(M)
    at = selectindex((TIE_D[., 1] :== cs) :& (TIE_D[., 2] :== what))
    if (length(at) != p * (p - 1) / 2) _error("reference matrix not found")
    d = J(length(at), 1, .)
    for (q = 1; q <= length(at); q++) {
        d[q] = M[strtoreal(TIE_D[at[q], 3]), strtoreal(TIE_D[at[q], 4])] - strtoreal(TIE_D[at[q], 5])
    }
    if (missing(d)) return(.)
    return(max(abs(d)))
}
end

capture confirm file "fixtures/expected/itemscreen_eganet.csv"
if _rc {
    display as error "test_itemscreen_eganet: the reference has not been generated (gen_itemscreen_eganet.R)"
    exit 8
}
quietly import delimited using "fixtures/expected/itemscreen_eganet.csv", clear stringcols(_all) delimiters(",") varnames(1)
mata: TIE_D = st_sdata(., .)

foreach cs in clean pair cluster smooth unlinked none three {
    quietly import delimited using "fixtures/data/itemscreen_`cs'.csv", clear delimiters(",") varnames(1)
    quietly itemscreen *
    local lev = r(level)
    local gam = r(gamma)
    local sm = r(smoothed)
    if `sm' matrix T_S = r(R_smooth)
    else    matrix T_S = r(R)
    matrix T_O = r(overlap)
    matrix T_A = r(links)
    mata: st_local("a", strofreal(tie_ref("`cs'", "smoothed") == `sm'))
    tie_ck `a' `cs': smoothed `sm'
    mata: st_local("a", strofreal(tie_dist(st_matrix("T_S"), "`cs'", "input"), "%9.1e"))
    tie_ck `=`a' <= 1e-10' `cs': EGAnet was given this matrix, difference `a'
    mata: st_local("a", strofreal(tie_ref("`cs'", "level") == `lev' & abs(tie_ref("`cs'", "gamma") - `gam') < 1e-12))
    tie_ck `a' `cs': level `lev', gamma `gam'
    mata: st_local("a", strofreal(tie_dist(st_matrix("T_O"), "`cs'", "overlap"), "%9.1e"))
    tie_ck `=`a' <= 1e-4' `cs': scores, largest difference `a'
    mata: st_local("a", strofreal(tie_dist(st_matrix("T_A"), "`cs'", "link"), "%9.1e"))
    display as text "    `cs': links, largest difference `a' (not a check)"
}

if $TIE_NF {
    display as error "test_itemscreen_eganet: $TIE_NF check(s) failed"
    exit 9
}
display as result "test_itemscreen_eganet: all checks passed"
exit 0
