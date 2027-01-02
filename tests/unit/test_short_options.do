*! First run: StataMP 18, 2026-12-31, 54 ok lines, no failure. Extended after the review the same day: 64 ok lines, no failure.
*!
*! Short forms of option names and values (0.11.0; spec Module 11, Short forms): dwlsmv, efacompare, itemscreen and
*! estat reliability. metric()'s own forms are in test_dwlsmv.do 3b and test_dwlsmv_gaps.do G17b.
*!
*! Every comparison is exact: the output of the short form, line by line as text, equals that of the full names. Before
*! that, where the option changes the output, the output with it is shown to differ from the output without it, so an
*! option that is accepted and then lost cannot pass.
*!
*!   1  dwlsmv, at estimation: stand, thr, nothr, mind, minc(), keep, rst(), eps(), rot(), vce(cl id, jack|nojack)
*!   2  dwlsmv, on replay: stand, thr, mind, minc()
*!   3  gr(), inv() and its four levels: the output, e(invariance) and e(b)
*!   4  efacompare rst(), keep, gr(); itemscreen gr; the graph is there
*!   5  estat rel
*!   6  one letter fewer is not accepted, nor a longer or misspelled value; minc() keeps minchi2()'s refusals
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16
clear all
set more off
set linesize 120

quietly do tools/build_mlib.do
local here `c(pwd)'
adopath ++ "`here'/build"
adopath ++ "`here'/src/ado"
mata: mata mlib index

global SHO_NF 0

capture program drop sho_ok
program sho_ok
    gettoken cond label : 0
    if !(`cond') {
        display as error "test_short_options: FAILED `label'"
        global SHO_NF = $SHO_NF + 1
    }
    else display as text "  ok   `label'"
end

* runs a command and keeps its output in the Mata vector sho_<what>; r(rc)
capture program drop sho_run
program sho_run, rclass
    gettoken what 0 : 0
    tempfile lg
    capture quietly log close sholog
    quietly log using "`lg'", text replace name(sholog)
    capture noisily `0'
    local rc = _rc
    quietly log close sholog
    mata: sho_`what' = sho_lines(st_local("lg"))
    return scalar rc = `rc'
end

mata:
// a log without the lines about the log itself
string colvector sho_lines(string scalar f)
{
    string colvector L, R
    real scalar i

    L = cat(f)
    R = J(0, 1, "")
    for (i = 1; i <= rows(L); i++) {
        if (regexm(L[i], "^ *(name|log|log type|opened on|closed on): ")) {
            continue
        }
        R = R \ L[i]
    }
    return(R)
}
end

* sho_same label | without | full | short: rc 0 for the last two, the same output, and not the output of "without" (if given)
capture program drop sho_same
program sho_same
    gettoken label 0 : 0, parse("|")
    gettoken bar 0 : 0, parse("|")
    gettoken base 0 : 0, parse("|")
    if `"`base'"' == "|" local base ""
    else gettoken bar 0 : 0, parse("|")
    gettoken full 0 : 0, parse("|")
    gettoken bar short : 0, parse("|")
    local differs 1
    if strtrim(`"`base'"') != "" sho_run base `base'
    sho_run full `full'
    local rcf = r(rc)
    sho_run short `short'
    local rcs = r(rc)
    if strtrim(`"`base'"') != "" mata: st_local("differs", strofreal(sho_base != sho_full))
    mata: st_local("same", strofreal(sho_full == sho_short & rows(sho_full) > 0))
    sho_ok `=`rcf' == 0 & `rcs' == 0 & `differs' & `same'' `label' rc `rcf' and `rcs', option has an effect `differs', same output `same'
end

* sho_not label | rc | phrase | command: refused at that rc, with the phrase in the output
capture program drop sho_not
program sho_not
    gettoken label 0 : 0, parse("|")
    gettoken bar 0 : 0, parse("|")
    gettoken want 0 : 0, parse("|")
    gettoken bar 0 : 0, parse("|")
    gettoken phrase 0 : 0, parse("|")
    gettoken bar cmd : 0, parse("|")
    local phrase = strtrim(`"`phrase'"')
    sho_run short `cmd'
    local rc = r(rc)
    mata: st_local("has", strofreal(any(strpos(sho_short, st_local("phrase")) :> 0)))
    sho_ok `=`rc' == `want' & `has'' `label' rc `rc', message `has'
end

import delimited using "fixtures/data/case_E.csv", clear varnames(1) delimiters(",") stringcols(_all)
quietly destring y*, replace
quietly keep in 1/1200
local m  "(F1 -> y1 y2 y3) (F2 -> y4 y5 y6)"
local x  "(F1 F2 -> y1-y6)"
quietly generate dup = y1
quietly generate c40 = mod(_n, 40) + 1
quietly generate c12 = mod(_n, 12) + 1
quietly generate grp = 1 + (_n > 600)

* ---- 1. at estimation ----------------------------------------------------------------
sho_same 1: stand | dwlsmv `m' | dwlsmv `m', standardized | dwlsmv `m', stand
sho_same 1: thr | dwlsmv `m' | dwlsmv `m', thresholds | dwlsmv `m', thr
sho_same 1: mind | dwlsmv `m' | dwlsmv `m', mindices | dwlsmv `m', mind
sho_same 1: mind minc(1e6) | dwlsmv `m', mindices | dwlsmv `m', mindices minchi2(1e6) | dwlsmv `m', mind minc(1e6)
sho_same 1: minch() | dwlsmv `m', mindices | dwlsmv `m', mindices minchi2(0) | dwlsmv `m', mindi minch(0)
sho_same 1: minchi() | dwlsmv `m', mindices | dwlsmv `m', mindices minchi2(0) | dwlsmv `m', mindi minchi(0)
sho_same 1: eps() | dwlsmv `x', efa(F1 F2) | dwlsmv `x', efa(F1 F2) epsilon(.05) | dwlsmv `x', efa(F1 F2) eps(.05) rot(geomin)
sho_same 1: eps() within efa() | dwlsmv `x', efa(F1 F2) | dwlsmv `x', efa(F1 F2, epsilon(.05)) | dwlsmv `x', efa(F1 F2, eps(.05) rot(geomin))
sho_same 1: keep | dwlsmv `m' (F1 -> dup) | dwlsmv `m' (F1 -> dup), keepbound | dwlsmv `m' (F1 -> dup), keep
sho_ok `="`e(keepbound)'" == "keepbound"' 1: e(keepbound) has the full name
sho_same 1: vce(cl id, jack) | dwlsmv `m', vce(cluster c40) | dwlsmv `m', vce(cluster c40, jackknife) | dwlsmv `m', vce(cl c40, jack)
sho_same 1: vce(cl id, nojack) | dwlsmv `m', vce(cluster c12) | dwlsmv `m', vce(cluster c12, nojackknife) | dwlsmv `m', vce(cl c12, nojack)
tempname r1 r2
quietly dwlsmv `x', efa(F1 F2) rstarts(7)
matrix `r1' = e(rot)
quietly dwlsmv `x', efa(F1 F2) rst(7)
matrix `r2' = e(rot)
sho_ok `=`r2'[1, colnumb(`r2', "starts")] == 7 & mreldif(`r1', `r2') == 0' 1: rst(7) is rstarts(7)

* ---- 2. on replay ---------------------------------------------------------------------
quietly dwlsmv `m', mindices
sho_same 2: stand | dwlsmv | dwlsmv, standardized | dwlsmv, stand
sho_same 2: thr | dwlsmv | dwlsmv, thresholds | dwlsmv, thr
sho_same 2: mind minc(1e6) | dwlsmv | dwlsmv, mindices minchi2(1e6) | dwlsmv, mind minc(1e6)

* ---- 3. groups and levels ---------------------------------------------------------------
local g "dwlsmv (F1 -> y1-y6)"
local short_configural conf
local short_thresholds thr
local short_metric     met
local short_scalar     scal
local before "configural"
tempname b1 b2
foreach lev in thresholds metric scalar configural {
    local s `short_`lev''
    sho_same 3: gr() inv(`s') | `g', group(grp) invariance(`before') metric(unitvariance) | `g', group(grp) invariance(`lev') metric(unitvariance) | `g', gr(grp) inv(`s') met(unit)
    local il "`e(invariance)'"
    matrix `b2' = e(b)
    quietly `g', group(grp) invariance(`lev') metric(unitvariance)
    matrix `b1' = e(b)
    sho_ok `="`il'" == "`lev'" & mreldif(`b1', `b2') == 0' 3: inv(`s'): e(invariance) is `lev', the same e(b)
    local before `lev'
}
local t "group(grp) invariance(thresholds) metric(unitvariance)"
sho_same 3: nothr | `g', `t' | `g', `t' nothresholds | `g', `t' nothr
sho_same 3: nothr on replay | dwlsmv | dwlsmv, nothresholds | dwlsmv, nothr

* ---- 4. efacompare and itemscreen ---------------------------------------------------------
sho_same 4: efacompare keep | efacompare y1-y6 dup, maxfactors(1) | efacompare y1-y6 dup, maxfactors(1) keepbound | efacompare y1-y6 dup, max(1) keep
sho_not 4: efacompare rst() is read | 198 | rstarts() must be | efacompare y1-y6, max(2) rst(0)
sho_same 4: efacompare rst() | | efacompare y1-y6, maxfactors(2) rstarts(7) | efacompare y1-y6, max(2) rst(7)
capture graph drop sho_g
sho_same 4: efacompare gr() | | efacompare y1-y6, maxfactors(2) graph(2) name(sho_f, replace) | efacompare y1-y6, max(2) gr(2) name(sho_g, replace)
capture graph describe sho_g
sho_ok `=_rc == 0' 4: efacompare gr() draws the graph

import delimited using "fixtures/data/itemscreen_pair.csv", clear varnames(1) delimiters(",")
unab q : q*
capture graph drop sho_h
sho_same 4: itemscreen gr | | itemscreen `q', graph name(sho_f, replace) | itemscreen `q', gr name(sho_h, replace)
capture graph describe sho_h
sho_ok `=_rc == 0' 4: itemscreen gr draws the graph

* ---- 5. estat rel ---------------------------------------------------------------------------
import delimited using "fixtures/data/case_E.csv", clear varnames(1) delimiters(",") stringcols(_all)
quietly destring y*, replace
quietly keep in 1/1200
quietly generate grp = 1 + (_n > 600)
quietly dwlsmv `m'
sho_same 5: estat rel | | estat reliability, total | estat rel, tot
tempname t1
quietly estat reliability
matrix `t1' = r(table)
quietly estat rel
sho_ok `=mreldif(`t1', r(table)) == 0' 5: estat rel returns r(table)

* ---- 6. too short, too long, misspelled ----------------------------------------------------------
local L "invariance() must be configural"
local gi "`g', group(grp) metric(unitvariance)"
foreach v in con th me sca metrics scalars etric unit {
    sho_not 6: inv(`v') | 198 | `L' | `gi' inv(`v')
}
foreach o in kee min rs(7) {
    sho_not 6: `o' | 198 | not allowed | dwlsmv `m', `o'
}
sho_not 6: th | 198 | not allowed | dwlsmv `m', th
sho_not 6: min(3) | 198 | not allowed | dwlsmv `m', mindices min(3)
sho_not 6: minc(3) without mindices | 198 | minchi2() needs | dwlsmv `m', minc(3)
sho_not 6: minch() without mindices | 198 | minchi2() needs | dwlsmv `m', minch(3)
sho_not 6: minc() empty | 198 | minchi2() must | dwlsmv `m', mind minc()
sho_not 6: minchi (abc) | 198 | minchi2() must | dwlsmv `m', mind minchi (abc)
quietly dwlsmv `m'
sho_not 6: minc(3) on replay without e(MI) | 198 | Refit the model | dwlsmv, minc(3)
sho_not 6: minch(3) on replay without e(MI) | 198 | Refit the model | dwlsmv, minch(3)
sho_not 6: min on replay | 198 | not allowed | dwlsmv, min
sho_not 6: min(3) on replay | 198 | not allowed | dwlsmv, min(3)
sho_not 6: mind on replay without e(MI) | 198 | Refit the model | dwlsmv, mind
sho_not 6: efacompare g(2) | 198 | not allowed | efacompare y1-y6, g(2)
sho_not 6: efacompare rs(7) | 198 | not allowed | efacompare y1-y6, rs(7)
sho_not 6: efacompare kee | 198 | not allowed | efacompare y1-y6, kee
sho_not 6: itemscreen g | 198 | not allowed | itemscreen y1-y6, g
quietly dwlsmv `m'
foreach w in re lia reliabilityx {
    sho_run short estat `w'
    local rc = r(rc)
    mata: st_local("has", strofreal(any(strpos(strlower(sho_short), "omega") :> 0)))
    sho_ok `=`rc' == 321 & `has' == 0' 6: estat `w' is not estat reliability: rc `rc'
}

capture graph drop _all
adopath - "`here'/src/ado"
adopath - "`here'/build"
if $SHO_NF {
    display as error _n "test_short_options: $SHO_NF failure(s)"
    exit 9
}
display as result _n "test_short_options: all checks passed"
exit 0
