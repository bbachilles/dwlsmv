*! itemscreen, the command: sample, refusals, returned results, table and notes (spec Module 12, Item screening).
*!
*! Through build/ldwlsmv.mlib and src/ado. The calculation itself is tested in test_itemscreen_net.do, the graph
*! in test_itemscreen_graph.do.
*!   1  the seven data cases: level, gamma, penalty and the counts per level as the R reference; the scores and
*!      correlations within 1e-6 of it (chosen before the first run; the reference's polychorics are its own)
*!   2  r(R) equal to Stage 1's s exactly, a repaired pair included; within 1e-14 of efacompare's r(R)
*!   3  every returned result: names, stripes, symmetry, what is absent when it does not apply
*!   4  pairs at the bound: a duplicate and a reversed one, ordinal and binary; a repaired pair at the bound;
*!      listed first, once, whatever the score; the sentence on keepbound follows the pair
*!   5  a pair without a usable estimate: rc 3498, both such pairs named (stub for the pair fits)
*!   6  refusals, exact return codes, before anything is estimated
*!   7  e(), the data, their sort order and the random-number state are unchanged, on success and on each error
*!   8  if, in, missing values; reversed items; gaps in the codes
*!   9  the output: the layout of the spec, width, long names, each note only when it applies
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16
clear all
set more off
set linesize 80

quietly do tools/build_mlib.do
local here `c(pwd)'
adopath ++ "`here'/build"
adopath ++ "`here'/src/ado"
mata: mata mlib index

global TIS_NF 0
tempfile lg
global TIS_LG "`lg'"

program tis_ck
    gettoken ok what : 0
    if `ok' == 1 display as text `"ok:`what'"'
    else {
        display as error `"FAIL:`what'"'
        global TIS_NF = $TIS_NF + 1
    }
end

* run a command with its output in a log; tis_has then looks for a phrase in it, spaces and line breaks removed
program tis_log
    capture log close tis
    quietly log using "$TIS_LG", replace text name(tis)
    capture noisily `0'
    local rc = _rc
    quietly log close tis
    global TIS_RC `rc'
    mata: tis_read()
end

mata:
void tis_read()
{
    external string colvector TIS_L
    TIS_L = cat(st_global("TIS_LG"))
}
string scalar tis_squash(string scalar s)
{
    return(subinstr(s, " ", ""))
}
real scalar tis_has(string scalar what)
{
    external string colvector TIS_L
    string scalar all
    real scalar i
    all = ""
    // a wrapped line of a log starts with "> "
    for (i = 1; i <= rows(TIS_L); i++) {
        all = all + (substr(TIS_L[i], 1, 2) == "> " ? substr(TIS_L[i], 3, .) : TIS_L[i])
    }
    return(strpos(tis_squash(all), tis_squash(what)) > 0)
}
real scalar tis_line(string scalar what)
{
    external string colvector TIS_L
    return(sum(TIS_L :== what))
}
real scalar tis_width()
{
    external string colvector TIS_L
    return(max(udstrlen(TIS_L)))
}
end
program tis_in
    gettoken want rest : 0
    gettoken what : rest
    mata: st_local("got", strofreal(tis_has(st_local("what"))))
    tis_ck `=`got' == `want'' `=cond(`want', "says", "does not say")': `what'
end

* a stamp of what must not change
program tis_stamp
    args g
    quietly datasignature
    local sig `r(datasignature)'
    local srt : sortedby
    tempname b
    local e none
    if "`e(cmd)'" != "" {
        matrix `b' = e(b)
        mata: st_local("e", invtokens(strofreal(st_matrix("`b'"), "%21x")))
    }
    global `g' "`sig'|`srt'|`e(cmd)'|`e'|`c(rng)'|`c(rngstate)'|`c(N)'|`c(k)'"
end

mata:
// the reference: scalar, or p x p matrix
real scalar tis_ref(string scalar cs, string scalar what)
{
    external string matrix TIS_D
    real colvector at
    at = selectindex((TIS_D[., 1] :== cs) :& (TIS_D[., 2] :== what))
    if (length(at) != 1) _error("reference value not found")
    return(strtoreal(TIS_D[at[1], 5]))
}
real matrix tis_refm(string scalar cs, string scalar what, real scalar p, real scalar dg)
{
    external string matrix TIS_D
    real matrix M
    real colvector at
    real scalar q, i, j
    at = selectindex((TIS_D[., 1] :== cs) :& (TIS_D[., 2] :== what))
    if (length(at) != p * (p - 1) / 2) _error("reference matrix not found")
    M = I(p) * dg
    for (q = 1; q <= length(at); q++) {
        i = strtoreal(TIS_D[at[q], 3])
        j = strtoreal(TIS_D[at[q], 4])
        M[i, j] = M[j, i] = strtoreal(TIS_D[at[q], 5])
    }
    return(M)
}
real scalar tis_dist(real matrix A, real matrix B)
{
    if (rows(A) != rows(B) | cols(A) != cols(B)) return(.)
    if (missing(A) | missing(B)) return(.)
    return(max(abs(A - B)))
}
real scalar tis_count(real matrix O, real scalar lo, real scalar hi)
{
    return(sum((O :>= lo) :& (O :< hi)) / 2)
}
// Stage 1's correlations from dwls_sample_stats(), on the listwise sample, categories recoded
real matrix tis_stage1(string scalar items)
{
    struct dwlsmv_stage1 scalar st
    real matrix X, R
    real colvector K, u
    real scalar j, h, k
    X = st_data(., tokens(items))
    X = select(X, rowmissing(X) :== 0)
    K = J(cols(X), 1, .)
    for (j = 1; j <= cols(X); j++) {
        u = uniqrows(X[., j])
        for (h = 1; h <= rows(u); h++) X[., j] = X[., j] :* (X[., j] :!= u[h]) + (h - 1000) * (X[., j] :== u[h])
        X[., j] = X[., j] :+ 999
        K[j] = rows(u)
    }
    st = dwls_sample_stats(X, K)
    R = I(cols(X))
    for (k = 1; k <= st.map.P; k++) {
        R[st.map.var_i[st.map.T + k], st.map.var_j[st.map.T + k]] = st.s[st.map.T + k]
        R[st.map.var_j[st.map.T + k], st.map.var_i[st.map.T + k]] = st.s[st.map.T + k]
    }
    return(R)
}
end

quietly import delimited using "fixtures/expected/itemscreen_ref.csv", clear stringcols(_all) delimiters(",") varnames(1)
mata: TIS_D = st_sdata(., .)

* ---- 1 and 3 -----------------------------------------------------------------
foreach cs in clean pair cluster smooth unlinked none three {
    quietly import delimited using "fixtures/data/itemscreen_`cs'.csv", clear delimiters(",") varnames(1)
    quietly ds
    local items `r(varlist)'
    local p : word count `items'
    itemscreen `items'
    foreach r in N p N_missing n_high n_moderate n_some n_bound lambda level gamma ebic delta eigmin smoothed smooth_steps {
        local v_`r' = r(`r')
        if r(`r') >= . tis_ck 0 `cs': r(`r') is missing
    }
    local mats : r(matrices)
    local un `r(unlinked)'
    tis_ck `="`r(items)'" == "`items'"' `cs': r(items)
    foreach m in R Rstatus links overlap {
        matrix M_`m' = r(`m')
        local rn : rownames M_`m'
        local cn : colnames M_`m'
        tis_ck `=("`rn'" == "`items'") & ("`cn'" == "`items'") & issymmetric(M_`m')' `cs': r(`m') named and symmetric
    }
    mata: st_local("a", strofreal(tis_ref("`cs'", "level")))
    tis_ck `=`v_level' == `a'' `cs': level `v_level'
    mata: st_local("a", strofreal(tis_ref("`cs'", "gamma")))
    tis_ck `=`v_gamma' == `a'' `cs': gamma `v_gamma'
    * a wrong N in the EBIC would move it by several units
    mata: st_local("a", strofreal(abs(tis_ref("`cs'", "ebic") - `v_ebic') <= .01))
    tis_ck `a' `cs': r(ebic) `v_ebic'
    mata: st_local("a", strofreal(tis_dist(st_matrix("M_R"), tis_refm("`cs'", "r", `p', 1))))
    tis_ck `=`a' <= 1e-6' `cs': correlations, largest difference `a'
    mata: st_local("a", strofreal(tis_dist(st_matrix("M_overlap"), tis_refm("`cs'", "overlap", `p', 0))))
    tis_ck `=`a' <= 1e-6' `cs': scores, largest difference `a'
    mata: st_local("a", strofreal(tis_dist(st_matrix("M_links"), tis_refm("`cs'", "link", `p', 0))))
    tis_ck `=`a' <= 1e-6' `cs': links, largest difference `a'
    mata: O = tis_refm("`cs'", "overlap", `p', 0); st_local("a", strofreal(tis_count(O, .3, 1) == `v_n_high' & tis_count(O, .25, .3) == `v_n_moderate' & tis_count(O, .2, .25) == `v_n_some'))
    tis_ck `a' `cs': pairs per level `v_n_high' `v_n_moderate' `v_n_some'
    tis_ck `=(`v_N' == _N) & (`v_p' == `p') & (`v_N_missing' == 0) & (`v_n_bound' == 0)' `cs': counts
    local has : list posof "R_smooth" in mats
    tis_ck `=(`has' > 0) == ("`cs'" == "smooth")' `cs': r(R_smooth) only when smoothed
    tis_ck `=(`v_smoothed' == ("`cs'" == "smooth")) & ((`v_smooth_steps' > 0) == ("`cs'" == "smooth"))' `cs': smoothed `v_smoothed', `v_smooth_steps' steps
    local has : list posof "pairs" in mats
    tis_ck `=(`has' > 0) == ("`cs'" != "none")' `cs': r(pairs) only when a pair is listed
    tis_ck `="`un'" == cond("`cs'" == "unlinked", "q9", "")' `cs': r(unlinked) `un'
}

* the smoothed matrix, and what it is used for
quietly import delimited using "fixtures/data/itemscreen_smooth.csv", clear delimiters(",") varnames(1)
quietly itemscreen q1-q10
matrix M_T = r(R_smooth)
matrix M_R = r(R)
matrix M_P = r(pairs)
mata: st_local("a", strofreal(min(symeigenvalues(st_matrix("M_T"))) > 0 & tis_dist(st_matrix("M_T"), tis_refm("smooth", "smooth", 10, 1)) <= 1e-6))
tis_ck `a' smooth: r(R_smooth) is positive definite and as the reference
tis_ck `=el(M_P, 1, 4) == el(M_R, el(M_P, 1, 1), el(M_P, 1, 2))' smooth: r(pairs) has the original correlation, not the smoothed one
local cn : colnames M_P
tis_ck `="`cn'" == "item1 item2 overlap corr level bound tied"' r(pairs): columns

* ---- 2 -----------------------------------------------------------------------
quietly import delimited using "fixtures/data/itemscreen_pair.csv", clear delimiters(",") varnames(1)
quietly itemscreen q1-q10
matrix M_R = r(R)
mata: st_local("a", strofreal(st_matrix("M_R") == tis_stage1("q1 q2 q3 q4 q5 q6 q7 q8 q9 q10")))
tis_ck `a' r(R) is Stage 1's s, exactly
quietly efacompare q1-q10, maxfactors(2)
matrix M_E = r(R)
mata: st_local("a", strofreal(tis_dist(st_matrix("M_R"), st_matrix("M_E")) <= 1e-14))
tis_ck `a' r(R) within 1e-14 of efacompare's
quietly import delimited using "fixtures/data/emptycell.csv", clear delimiters(",") varnames(1)
quietly ds
local items `r(varlist)'
quietly itemscreen `items'
matrix M_R = r(R)
matrix M_S = r(Rstatus)
mata: st_local("a", strofreal(st_matrix("M_R") == tis_stage1("`items'")))
tis_ck `a' r(R) is Stage 1's s with a repaired pair, exactly
mata: st_local("a", strofreal(sum(st_matrix("M_S") :== 1) >= 2 & max(st_matrix("M_S")) == 1))
tis_ck `a' the repaired pair has status 1
tis_log itemscreen `items'
tis_in 1 ".5 was added to it"

* ---- 4 -----------------------------------------------------------------------
quietly import delimited using "fixtures/data/itemscreen_clean.csv", clear delimiters(",") varnames(1)
generate byte d3 = q3
generate byte r5 = 4 - q5
tis_log itemscreen q1-q12 d3 r5
quietly itemscreen q1-q12 d3 r5
matrix M_P = r(pairs)
matrix M_S = r(Rstatus)
matrix M_R = r(R)
tis_ck `=r(n_bound) == 2' two pairs at the bound
mata: P = st_matrix("M_P"); st_local("a", strofreal(P[(1, 2), (1, 2, 4, 6)] == (3, 13, .999, 1 \ 5, 14, -.999, 1) & sum(P[., 6]) == 2))
tis_ck `a' a duplicate and a reversed duplicate enter at .999 and -.999 and are listed first
mata: st_local("a", strofreal(rows(uniqrows(P[., (1, 2)])) == rows(P)))
tis_ck `a' no pair is listed twice
tis_ck `=el(M_S, 3, 13) == 2 & el(M_S, 14, 5) == 2 & el(M_R, 14, 5) == -.999' status 2 in r(Rstatus)
tis_ck `=r(n_high) + r(n_moderate) + r(n_some) + r(n_bound) == rowsof(M_P)' a pair at the bound counts in no level
tis_in 1 "At the bound (correlation at or beyond"
tis_in 1 "A model with both items will be refused, or needs keepbound."
tis_in 1 "Such a pair can hide weaker ones"

* binary: agreement throughout is not admitted by keepbound
quietly import delimited using "fixtures/data/itemscreen_smooth.csv", clear delimiters(",") varnames(1)
generate byte d1 = q1
generate byte r2 = 1 - q2
tis_log itemscreen q1-q5 d1 r2
quietly itemscreen q1-q5 d1 r2
matrix M_P = r(pairs)
mata: P = st_matrix("M_P"); st_local("a", strofreal(P[(1, 2), (1, 2, 4, 6)] == (1, 6, .999, 1 \ 2, 7, -.999, 1)))
tis_ck `a' binary items that agree, or disagree, throughout: .999 and -.999
tis_in 1 "A model with both items will be refused. Such a pair"
tis_in 0 "keepbound"
* and it is right about both: what a fit says
capture quietly dwlsmv (F -> q1-q5 d1), keepbound
tis_ck `=_rc == 3498' a fit with keepbound refuses the binary pair

* one of each kind: keepbound helps only the ordinal pair; a small positive eigenvalue is not smoothed
quietly import delimited using "fixtures/data/itemscreen_clean.csv", clear delimiters(",") varnames(1)
generate byte d1 = q1
generate byte b1 = q3 > 1
generate byte b2 = b1
tis_log itemscreen q1 q2 q4-q12 d1 b1 b2
quietly itemscreen q1 q2 q4-q12 d1 b1 b2
tis_ck `=r(n_bound) == 2' an ordinal and a binary pair at the bound
tis_in 1 "A model with both items will be refused; only for q1 - d1 does keepbound admit it."
tis_ck `=(r(smoothed) == 0) & (r(eigmin) > 0) & (r(eigmin) < .002)' smallest eigenvalue `=r(eigmin)': positive, so not smoothed

* a pair at the bound and no other pair at .20
quietly import delimited using "fixtures/data/itemscreen_none.csv", clear delimiters(",") varnames(1)
generate byte d1 = q1
tis_log itemscreen q1-q8 d1
quietly itemscreen q1-q8 d1
tis_ck `=(r(n_bound) == 1) & (r(n_high) + r(n_moderate) + r(n_some) == 0)' a pair at the bound is the only one listed
tis_in 1 "No other pair has a score of .20 or more. The highest is "

* one empty cell, repaired, and still at the bound: (5000, 0 \ 1, 5000)
clear
quietly set obs 10001
generate byte a = _n > 5000
generate byte b = _n > 5001
generate byte c = mod(_n, 3) > 0
generate byte d = mod(_n, 4) + (_n > 7000)
tis_log itemscreen a b c d
quietly itemscreen a b c d
matrix M_S = r(Rstatus)
matrix M_R = r(R)
tis_ck `=(el(M_S, 1, 2) == 2) & (el(M_R, 1, 2) == .999) & (r(n_bound) == 1)' a repaired pair that reaches the bound, status `=el(M_S, 1, 2)', `=el(M_R, 1, 2)'
tis_in 0 "keepbound"
tis_in 0 ".5 was added"

* ---- 6 and 7 -----------------------------------------------------------------
quietly import delimited using "fixtures/data/itemscreen_clean.csv", clear delimiters(",") varnames(1)
generate str1 s = "a"
generate byte one = 1
generate byte part = q1
gsort -q2 q3
* after the sort, so that it is constant in 1/300
quietly replace part = 0 in 1/300
quietly regress q1 q2
set seed 8127
tis_stamp TIS_A
itemscreen q1-q12
tis_stamp TIS_B
tis_ck `=`"$TIS_A"' == `"$TIS_B"'' nothing of the caller's changed
itemscreen q1-q12, graph name(tis_g, replace)
tis_stamp TIS_B
tis_ck `=`"$TIS_A"' == `"$TIS_B"'' nor with graph
graph drop tis_g
* another generator: its kind and state come back too
local kind `c(rng)'
set rng kiss32
set seed 8127
tis_stamp TIS_A
itemscreen q1-q12, graph name(tis_g, replace)
tis_stamp TIS_B
tis_ck `=`"$TIS_A"' == `"$TIS_B"'' nor under kiss32
graph drop tis_g
set rng `kind'
tis_stamp TIS_A

program tis_rc
    gettoken want cmd : 0
    capture itemscreen `cmd'
    local rc = _rc
    tis_ck `=`rc' == `want'' rc `rc': itemscreen `cmd'
    tis_stamp TIS_B
    if `"$TIS_A"' != `"$TIS_B"' tis_ck 0 something of the caller's changed: `cmd'
end
tis_rc 198 q1 q2
tis_rc 198 q1 q2 q3 q1
tis_rc 198 q1 q2 s
tis_rc 198 q1-q4 one
tis_rc 198 q1-q4 part in 1/300
tis_rc 0   q1-q4 part
tis_rc 2000 q1-q4 if q1 > 99
tis_rc 198 q1-q4, labels(a b c d)
tis_rc 198 q1-q4, labsize(9)
tis_rc 198 q1-q4, note("x")
tis_rc 198 q1-q4, name(x)
tis_rc 198 q1-q4, saving(x)
tis_rc 198 q1-q4, graph labels(a b c)
tis_rc 198 q1-q4, graph labels(a b c d e)
tis_rc 198 q1-q4, graph labsize(0)
tis_rc 198 q1-q4, graph labsize(big)
tis_rc 198 q1-q4, keepbound
tis_rc 101 q1-q4 [fw = q1]
capture graph describe x
tis_ck `=_rc != 0' a refused call draws nothing
tis_log itemscreen q1-q4 one
tis_in 1 "only one category is observed in the sample for: one."
tis_log itemscreen q1 q2 q3 q1
tis_in 1 "item q1 is listed twice."

* ---- 8 -----------------------------------------------------------------------
quietly import delimited using "fixtures/data/itemscreen_pair.csv", clear delimiters(",") varnames(1)
quietly itemscreen q1-q10 if _n > 100
matrix M_A = r(overlap)
quietly itemscreen q1-q10 in 101/600
matrix M_B = r(overlap)
tis_ck `=(r(N) == 500) & (mreldif(M_A, M_B) == 0)' if and in
quietly replace q4 = . in 1/40
quietly replace q7 = .a in 31/100
tis_log itemscreen q1-q10
tis_in 1 "100 observations were left out because of missing values."
quietly itemscreen q1-q10
matrix M_B = r(overlap)
tis_ck `=(r(N) == 500) & (r(N_missing) == 100) & (mreldif(M_A, M_B) == 0)' listwise: the same as the complete rows alone
quietly itemscreen q1-q10 in 40/140
tis_ck `=(r(N) == 40) & (r(N_missing) == 61)' only the observations in if and in count as dropped
* codes with gaps, and items reversed: q2 q5 q9
foreach v in q1 q6 {
    quietly replace `v' = 10*`v'^2 - 3
}
quietly itemscreen q1-q10
matrix M_C = r(overlap)
tis_ck `=mreldif(M_C, M_B) == 0' gaps in the codes change nothing
matrix M_L = r(links)
foreach v in q2 q5 q9 {
    quietly replace `v' = 4 - `v'
}
quietly itemscreen q1-q10
matrix M_D = r(overlap)
matrix M_M = r(links)
* 1e-6: as in 1; a reversed item's pair is a new root search
mata: st_local("a", strofreal(tis_dist(st_matrix("M_D"), st_matrix("M_B"))))
tis_ck `=`a' <= 1e-6' reversed items: the scores, largest difference `a'
tis_ck `=el(M_L, 1, 2) > .1 & abs(el(M_M, 1, 2) + el(M_L, 1, 2)) <= 1e-6' reversed items: the link changes sign

* ---- 9 -----------------------------------------------------------------------
quietly import delimited using "fixtures/data/itemscreen_pair.csv", clear delimiters(",") varnames(1)
tis_log itemscreen q1-q10
mata: st_local("a", strofreal(tis_line("Item screening: overlap between pairs of items         Number of obs   =   600")))
tis_ck `a' the header, observations
mata: st_local("a", strofreal(tis_line("                                                       Number of items =    10")))
tis_ck `a' the header, items
mata: st_local("a", strofreal(tis_line("Pair                         Overlap score   Correlation  tied to the rest")))
tis_ck `a' the column heads
mata: st_local("a", strofreal(tis_line("High overlap (.30 or more)") == 1 & tis_line("Some overlap (.20 up to .25)") == 1 & tis_line("Moderate overlap (.25 up to .30)") == 0))
tis_ck `a' a level's heading once, and only when it has a pair
quietly itemscreen q1-q10
matrix M_P = r(pairs)
local o = subinstr(string(el(M_P, 1, 3), "%5.3f"), "0.", ".", 1)
local r = subinstr(string(el(M_P, 1, 4), "%5.3f"), "0.", ".", 1)
mata: st_local("a", strofreal(sum(strpos(TIS_L, "  q1 - q2" + 29*" " + "`o'" + 10*" " + "`r'" + "  ") :== 1)))
tis_ck `a' the row of the built-in pair: `o' `r'
tis_in 1 "The scores cannot tell these apart, so read the items before deciding."
tis_in 1 "chosen by EBIC with gamma = .5 and N = 600."
foreach w in "At the bound" "not positive definite" "no links in the network" ".5 was added" "left out because" {
    tis_in 0 "`w'"
}
mata: st_local("a", strofreal(tis_width()))
tis_ck `=`a' <= 80' no line wider than 80 columns: `a'
* the log wraps a line that is too wide, so the width alone cannot show it
mata: st_local("a", strofreal(sum(substr(TIS_L, 1, 2) :== "> ") == 0))
tis_ck `a' no line of the output is wrapped
* long names: abbreviated to 24, the numbers on their own line
rename q1 a_very_long_item_name_number_001
rename q2 b_very_long_item_name_number_002
tis_log itemscreen a_very* b_very* q3-q10
tis_in 1 "`=abbrev("a_very_long_item_name_number_001", 24)' - `=abbrev("b_very_long_item_name_number_002", 24)'"
mata: st_local("a", strofreal(tis_width()))
tis_ck `=`a' <= 80' long names: no line wider than 80 columns: `a'
mata: st_local("a", strofreal(sum(strpos(TIS_L, 38*" " + "`o'" + 10*" " + "`r'" + "  ") :== 1)))
tis_ck `a' long names: the numbers under their heads

quietly import delimited using "fixtures/data/itemscreen_none.csv", clear delimiters(",") varnames(1)
tis_log itemscreen q1-q8
tis_in 1 "No pair has a score of .20 or more. The highest is .118 ("
quietly import delimited using "fixtures/data/itemscreen_smooth.csv", clear delimiters(",") varnames(1)
tis_log itemscreen q1-q10
tis_in 1 "The correlation matrix is not positive definite (smallest eigenvalue -.101). It was smoothed for this screening."
quietly import delimited using "fixtures/data/itemscreen_unlinked.csv", clear delimiters(",") varnames(1)
tis_log itemscreen q1-q9
tis_in 1 "Warning: q9 has no links in the network. Its overlap scores are all 0."
tis_in 0 "removed from the graph"
tis_in 0 "Graph:"

* every correlation 0: a full factorial of three items
clear
quietly set obs 80
generate byte a = mod(_n, 2)
generate byte b = mod(floor(_n/2), 2)
generate byte c = mod(floor(_n/4), 2)
tis_log itemscreen a b c
quietly itemscreen a b c
tis_ck `=(r(level) >= .) & (r(lambda) >= .) & (r(gamma) >= .) & (r(ebic) >= .) & (r(delta) >= .) & ("`r(unlinked)'" == "a b c")' every correlation 0: no network, missing results
tis_in 1 "all scores are 0"
tis_in 1 "These items have no links in the network: a, b, c."

* ---- a network that is not solved: the command stops and names the level -------
quietly import delimited using "fixtures/data/itemscreen_clean.csv", clear delimiters(",") varnames(1)
capture mata: mata drop dwlsmv_glasso()
mata:
real scalar dwlsmv_glasso(real matrix R, real scalar lam, real matrix K, real scalar tol,
                          real scalar cap, real scalar sweeps)
{
    external real scalar TIS_LEV
    TIS_LEV = TIS_LEV + 1
    sweeps = cap
    K = I(rows(R))
    return(TIS_LEV < 3 ? tol : .)
}
TIS_LEV = 0
end
quietly regress q1 q2
tis_stamp TIS_A
tis_log itemscreen q1-q12
tis_ck `=$TIS_RC == 3498' a level that is not solved: rc $TIS_RC
tis_in 1 "the network at penalty 3 of 100"
tis_in 1 "This is a numerical failure. No result is given."
tis_stamp TIS_B
tis_ck `=`"$TIS_A"' == `"$TIS_B"'' and nothing of the caller's changed after it
mata: mata drop dwlsmv_glasso()

* ---- 5, last: it replaces the pair fits --------------------------------------
quietly import delimited using "fixtures/data/itemscreen_clean.csv", clear delimiters(",") varnames(1)
capture mata: mata drop dwlsmv_ss_pairs()
mata:
struct dwlsmv_pairfit colvector dwlsmv_ss_pairs(real matrix Y,
    struct dwlsmv_statmap scalar map, real colvector s, real scalar kb,
    real colvector cls, real colvector ecell, real colvector rep,
    pointer(real matrix) colvector tabs)
{
    struct dwlsmv_pairfit colvector pairs
    real scalar k
    pairs = dwlsmv_pairfit(map.P, 1)
    cls   = ecell = rep = J(map.P, 1, 0)
    tabs  = J(map.P, 1, &(J(3, 3, 5)))
    for (k = 1; k <= map.P; k++) {
        pairs[k].i = map.var_i[map.T + k]
        pairs[k].j = map.var_j[map.T + k]
        pairs[k].rho = .3
        pairs[k].status = 1
        pairs[k].iterations = 9
    }
    cls[1] = cls[3] = 2
    pairs[1].status = 4
    pairs[3].status = 7
    return(pairs)
}
end
quietly regress q1 q2
tis_stamp TIS_A
tis_log itemscreen q1-q4
tis_ck `=$TIS_RC == 3498' a pair without a usable estimate: rc $TIS_RC
tis_in 1 "q1, q2 (gap in the usable region)"
tis_in 1 "q1, q4 (evaluation cap)"
tis_in 0 "q1, q3"
tis_stamp TIS_B
tis_ck `=`"$TIS_A"' == `"$TIS_B"'' and nothing of the caller's changed

if $TIS_NF {
    display as error "test_itemscreen: $TIS_NF check(s) failed"
    exit 9
}
display as result "test_itemscreen: all checks passed"
exit 0
