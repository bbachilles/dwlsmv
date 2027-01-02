*! itemscreen's column "More strongly tied to the rest" (spec Module 12, step 6; derivation SC12).
*!
*! Reference: fixtures/expected/itemscreen_tied.csv (gen_itemscreen_tied.R): the study's own R routine, every pair of 15 cases.
*!   1  the rule from the reference's own inputs: atanh R of the two items and z within the recorded bound, which was set
*!      before the comparison; then the same item named. Cases on each side of 1.5 and of .25, a companion at the
*!      bound, an empty rest, reversed items, two identical items in the rest
*!   2  the Pearson correlations from the data, within the 1e-14 that the bound assumes; symmetric, unit diagonal
*!   3  who is named, by hand: at exactly 1.5, a value missing, one or both correlations equal to 1
*!   4  the command: r(pairs) names the reference's item for every listed pair of the seven data cases; the printed
*!      column says the same; the order of the variables and reversed items change nothing
*!   5  no listed pair: neither the column nor its paragraph
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16
clear all
set more off
set linesize 80

quietly do tools/build_mlib.do
adopath ++ "`c(pwd)'/build"
adopath ++ "`c(pwd)'/src/ado"
mata: mata mlib index

global TID_NF 0
tempfile lg
program tid_ck
    gettoken ok what : 0
    if `ok' == 1 display as text `"ok:`what'"'
    else {
        display as error `"FAIL:`what'"'
        global TID_NF = $TID_NF + 1
    }
end

mata:
void tid_note(real scalar ok, string scalar what)
{
    if (ok == 1) printf("ok: %s\n", what)
    else {
        errprintf("FAIL: %s\n", what)
        st_global("TID_NF", strofreal(strtoreal(st_global("TID_NF")) + 1))
    }
}
real scalar tid_get(string scalar cs, string scalar what)
{
    external string matrix TID_D
    real colvector at
    at = selectindex((TID_D[., 1] :== cs) :& (TID_D[., 2] :== what))
    if (length(at) != 1) _error("reference value not found")
    return(strtoreal(TID_D[at[1], 5]))
}
// one row per pair: item, item, value ("" is missing)
real matrix tid_pairs(string scalar cs, string scalar what)
{
    external string matrix TID_D
    real colvector at
    at = selectindex((TID_D[., 1] :== cs) :& (TID_D[., 2] :== what))
    if (length(at) == 0) _error("reference pairs not found")
    return(strtoreal(TID_D[at, (3, 4, 5)]))
}
real matrix tid_mat(string scalar cs, string scalar what, real scalar dg)
{
    real matrix L, M
    real scalar q
    L = tid_pairs(cs, what)
    if (missing(L)) _error("reference matrix has a missing value")
    M = I(tid_get(cs, "p")) * dg
    for (q = 1; q <= rows(L); q++) M[L[q, 1], L[q, 2]] = M[L[q, 2], L[q, 1]] = L[q, 3]
    return(M)
}
void tid_rule()
{
    external string matrix TID_D
    string colvector cs
    real matrix P, G, za, zb, nm, bd
    real scalar c, N, q, most, bad, none
    cs = uniqrows(TID_D[., 1])
    tid_note(rows(cs) == 15, "the reference has its 15 cases")
    for (c = 1; c <= rows(cs); c++) {
        N  = tid_get(cs[c], "N")
        za = tid_pairs(cs[c], "za")
        zb = tid_pairs(cs[c], "zb")
        nm = tid_pairs(cs[c], "named")
        bd = tid_pairs(cs[c], "bound")
        P  = za[., (1, 2)]
        G  = dwlsmv_scr_tied(P, tid_mat(cs[c], "pearson", 1), tid_mat(cs[c], "overlap", 0), tid_mat(cs[c], "status", 0), N)
        bad = none = most = 0
        for (q = 1; q <= rows(P); q++) {
            if (missing(bd[q, 3])) {
                // no rest: nothing is computed
                none = none + 1
                bad  = bad + (missing(G[q, (1, 2, 3)]) != 3)
            }
            else {
                // the bound is on the sum of the two errors, so it holds for each alone
                bad = bad + (missing(G[q, .]) > 0)
                if (missing(G[q, .]) == 0) {
                    bad  = bad + (sqrt(N) * abs(atanh(G[q, 1]) - za[q, 3]) > bd[q, 3])
                    bad  = bad + (sqrt(N) * abs(atanh(G[q, 2]) - zb[q, 3]) > bd[q, 3])
                    bad  = bad + (abs(G[q, 3] - sqrt(N) * (za[q, 3] - zb[q, 3])) > bd[q, 3])
                    most = max((most, abs(G[q, 3] - sqrt(N) * (za[q, 3] - zb[q, 3])) / bd[q, 3]))
                }
            }
        }
        tid_note(bad == 0, cs[c] + ": z within its bound for " + strofreal(rows(P) - none) + " pairs, at most " + strofreal(most, "%5.3f") + " of it; without a rest " + strofreal(none))
        tid_note(G[., 4] == nm[., 3], cs[c] + ": the same item named, " + strofreal(sum(nm[., 3] :> 0)) + " of " + strofreal(rows(P)) + " pairs")
    }
}
void tid_hand()
{
    real scalar z, r, w, h, k, n, hit, bad
    real matrix C, P
    z = .
    // N = 4: z = 2 (atanh Ra - atanh Rb)
    r = tanh(.75)
    // each call stands alone, so that z is read after it was filled
    w = dwlsmv_scr_named(.9, .1, 4, z)
    tid_note(w == 1 & abs(z - 2 * (atanh(.9) - atanh(.1))) <= 1e-14, "the first is named")
    w = dwlsmv_scr_named(.1, .9, 4, z)
    tid_note(w == 2 & z < 0, "the second is named")
    w = dwlsmv_scr_named(r, 0, (1.5 / atanh(r))^2 * (1 - 1e-12), z)
    tid_note(w == 0 & abs(z - 1.5) < 1e-10, "just below 1.5: about equal")
    tid_note(dwlsmv_scr_named(r, 0, (1.5 / atanh(r))^2 * (1 + 1e-12), z) == 1 & dwlsmv_scr_named(0, r, (1.5 / atanh(r))^2 * (1 + 1e-12), z) == 2, "just above 1.5 on either side: named")
    // exactly 1.5, on either side: N is moved by single roundings until z is 1.5 to the last bit
    // (with atanh R between .75 and 1 the products lie closer together than numbers near 1.5, so one of them is 1.5)
    hit = bad = 0
    h = atanh(.7)
    for (k = -20; k <= 20; k++) {
        n = (1.5 / h)^2 * (1 + k * epsilon(1))
        if (sqrt(n) * h == 1.5) {
            hit = hit + 1
            bad = bad + (dwlsmv_scr_named(.7, 0, n, z) != 0) + (dwlsmv_scr_named(0, .7, n, z) != 0)
        }
    }
    tid_note(hit > 0 & bad == 0, "at exactly 1.5: about equal, on either side (" + strofreal(hit) + " values of N)")
    w = dwlsmv_scr_named(., .5, 100, z)
    tid_note(w == 0 & z == ., "the first correlation missing: about equal")
    w = dwlsmv_scr_named(.5, ., 100, z)
    tid_note(w == 0 & z == ., "the second correlation missing: about equal")
    // no Cholesky factor although each entry is a correlation: smoothed, so not missing
    C = (1, .5, .5 \ .5, 1, 1 \ .5, 1, 1)
    w = dwlsmv_scr_multiple(C)
    tid_note(abs(w - .5) <= 1e-6, "two identical items in the rest count once: R = .5")
    tid_note(dwlsmv_scr_named(1, .5, 100, z) == 1 & dwlsmv_scr_named(.5, 1, 100, z) == 2 & dwlsmv_scr_named(1, 1, 100, z) == 0, "a correlation of 1 is named, two are about equal")
    C = I(4)
    C[1, 3] = C[3, 1] = .
    P = dwlsmv_scr_tied((1, 2), C, J(4, 4, 0), J(4, 4, 0), 100)
    tid_note(P[1, 4] == 0 & P[1, 3] == ., "a missing input correlation: about equal")
}
// the listed pairs of the command against the reference: 1 if all agree
real scalar tid_listed(string scalar cs, real matrix P)
{
    real matrix nm
    real scalar q, k, ok
    nm = tid_pairs(cs, "named")
    ok = 1
    for (q = 1; q <= rows(P); q++) {
        k  = selectindex((nm[., 1] :== P[q, 1]) :& (nm[., 2] :== P[q, 2]))
        ok = ok & (nm[k, 3] == P[q, 7])
    }
    return(ok)
}
// lines of the log that are exactly this text
real scalar tid_line(string scalar what)
{
    string colvector L
    L = cat(st_global("TID_LG"))
    return(sum(strrtrim(L) :== what))
}
// rows whose names are on a line of their own that begins with this text, and whose last column says this
real scalar tid_says(string scalar names, string scalar what)
{
    string colvector L
    L = cat(st_global("TID_LG"))
    return(sum((substr(L[|1 \ rows(L) - 1|], 1, strlen(names)) :== names) :& (substr(L[|2 \ rows(L)|], 59, .) :== what)))
}
real scalar tid_wrapped()
{
    return(sum(substr(cat(st_global("TID_LG")), 1, 2) :== "> "))
}
end
global TID_LG "`lg'"
program tid_log
    capture log close tid
    quietly log using "$TID_LG", replace text name(tid)
    capture noisily `0'
    local rc = _rc
    quietly log close tid
    tid_ck `=`rc' == 0' rc `rc': `0'
end

quietly import delimited using "fixtures/expected/itemscreen_tied.csv", clear stringcols(_all) delimiters(",") varnames(1)
mata: TID_D = st_sdata(., .)

* ---- 1 and 3 -----------------------------------------------------------------
capture noisily mata: tid_rule()
tid_ck `=_rc == 0' the rule ran on every case, rc `=_rc'
capture noisily mata: tid_hand()
tid_ck `=_rc == 0' the cases by hand ran, rc `=_rc'

* ---- 2 and 4 -----------------------------------------------------------------
foreach cs in clean pair cluster smooth unlinked none three {
    quietly import delimited using "fixtures/data/itemscreen_`cs'.csv", clear delimiters(",") varnames(1)
    mata: C = dwlsmv_scr_pearson(st_data(., .)); M = tid_mat("`cs'", "pearson", 1)
    mata: st_local("a", strofreal(max(abs(C - M)) <= 1e-14 & C == C' & diagonal(C) == J(rows(C), 1, 1)))
    tid_ck `a' `cs': Pearson correlations
    quietly itemscreen *
    capture matrix drop TID_P
    capture matrix TID_P = r(pairs)
    if "`cs'" == "none" continue
    mata: P = st_matrix("TID_P"); st_local("a", strofreal(cols(P) == 7 & tid_listed("`cs'", P))); st_local("n", strofreal(rows(P)))
    tid_ck `a' `cs': the command names the same item in its `n' listed pairs
}

mata:
void tid_order()
{
    real matrix A, B
    real rowvector to
    real scalar q
    A  = st_matrix("TID_A")
    B  = st_matrix("TID_B")
    to = (12, 3, 4, 2, 11, 1, 5, 6, 7, 8, 9, 10)
    for (q = 1; q <= rows(B); q++) {
        B[q, (1, 2)] = (min(to[B[q, (1, 2)]]), max(to[B[q, (1, 2)]]))
        if (B[q, 7]) B[q, 7] = to[B[q, 7]]
    }
    A = sort(A[., (1, 2, 7)], (1, 2))
    B = sort(B[., (1, 2, 7)], (1, 2))
    st_local("a", strofreal(A == B))
}
end
local named = 0
foreach cs in cluster clean {
    quietly import delimited using "fixtures/data/itemscreen_`cs'.csv", clear delimiters(",") varnames(1)
    quietly ds
    local items `r(varlist)'
    tid_log itemscreen `items'
    quietly itemscreen `items'
    matrix TID_P = r(pairs)
    local cn : colnames TID_P
    tid_ck `="`cn'" == "item1 item2 overlap corr level bound tied"' `cs': the columns of r(pairs)
    mata: st_local("b", strofreal(sum(st_matrix("TID_P")[., 7] :> 0)))
    local named = `named' + `b'
    mata: st_local("a", strofreal(tid_line(58 * " " + "More strongly") == 1 & tid_line("Pair                         Overlap score   Correlation  tied to the rest") == 1))
    tid_ck `a' `cs': the column heads
    forvalues r = 1/`=rowsof(TID_P)' {
        local n1 : word `=el(TID_P, `r', 1)' of `items'
        local n2 : word `=el(TID_P, `r', 2)' of `items'
        local k = el(TID_P, `r', 7)
        local t "(about equal)"
        if `k' > 0 local t : word `k' of `items'
        local s1 = subinstr(string(el(TID_P, `r', 3), "%5.3f"), "0.", ".", 1)
        local s2 = subinstr(string(el(TID_P, `r', 4), "%5.3f"), "0.", ".", 1)
        local pr "  `n1' - `n2'"
        mata: st_local("a", strofreal(tid_line(st_local("pr") + (38 - strlen(st_local("pr"))) * " " + "`s1'" + 10 * " " + "`s2'" + "  `t'") == 1))
        tid_ck `a' `cs': printed: `n1' - `n2' `s1' `s2' `t'
    }
    mata: st_local("a", strofreal(tid_wrapped() == 0 & sum(strpos(cat("$TID_LG"), "Last column: the item that the other items predict better.")) == 1))
    tid_ck `a' `cs': the paragraph on the column, and no wrapped line
    mata: st_local("a", strofreal(tid_line("invalid syntax") == 0))
    tid_ck `a' `cs': no error message in the output

    * the same items in another order, some reversed
    matrix TID_A = TID_P
    generate byte n4 = 4 - q4
    generate byte n1 = 4 - q1
    quietly itemscreen q12 q3 n4 q2 q11 n1 q5-q10
    matrix TID_B = r(pairs)
    mata: tid_order()
    tid_ck `a' `cs': another order and reversed items: the same pairs and the same items named
}
tid_ck `=`named' > 0' not vacuous: an item is named in `named' printed pairs

* long names: this column has room for 20
quietly import delimited using "fixtures/data/itemscreen_clean.csv", clear delimiters(",") varnames(1)
rename q1 a_very_long_item_name_number_001
rename q2 b_very_long_item_name_number_002
rename q3 c_very_long_item_name_number_003
tid_log itemscreen a_very* b_very* c_very* q4-q12
mata: st_local("a", strofreal(tid_wrapped() == 0))
tid_ck `a' long names: no wrapped line
local w = abbrev("a_very_long_item_name_number_001", 24)
mata: st_local("a", strofreal(sum(strpos(cat("$TID_LG"), "  `w' - ") :== 1) > 0))
tid_ck `a' long names: the pair is abbreviated to 24
* q3 is named in the pair q1 - q3
local w = abbrev("c_very_long_item_name_number_003", 20)
mata: st_local("a", strofreal(sum(substr(cat("$TID_LG"), 59, .) :== "`w'") > 0))
tid_ck `a' long names: the item named is abbreviated to 20

* two long names with the same short form: the column says which of the two
* (abbrev() keeps the names of variables in the data apart where it can; with these four, which differ at the 12th and
* the 21st character, 20 characters are too few)
quietly import delimited using "fixtures/data/itemscreen_clean.csv", clear delimiters(",") varnames(1)
rename (q1 q3 q7 q8) (satisfy_at_w_quality1_this_month satisfy_at_w_quality2_this_month satisfy_at_h_quality1_this_month satisfy_at_h_quality2_this_month)
tid_ck `=abbrev("satisfy_at_w_quality1_this_month", 20) == abbrev("satisfy_at_w_quality2_this_month", 20) & abbrev("satisfy_at_h_quality1_this_month", 20) == abbrev("satisfy_at_h_quality2_this_month", 20)' same short form: the names meet the case
tid_log itemscreen satisfy_at_w_quality1_this_month q2 satisfy_at_w_quality2_this_month q4-q6 satisfy_at_h_quality1_this_month satisfy_at_h_quality2_this_month q9-q12
mata: st_local("a", strofreal(tid_says("  satisfy_at_w_", "(the second)") == 1 & sum(substr(cat("$TID_LG"), 59, .) :== "(the second)") == 1))
tid_ck `a' same short form: the second of its pair is named, once
mata: st_local("a", strofreal(tid_says("  satisfy_at_h_", "(the first)") == 1 & sum(substr(cat("$TID_LG"), 59, .) :== "(the first)") == 1))
tid_ck `a' same short form: the first of its pair is named, once

* a pair at the bound: its row has the column too, and two identical items are about equal
quietly import delimited using "fixtures/data/itemscreen_clean.csv", clear delimiters(",") varnames(1)
generate byte d1 = q1
tid_log itemscreen *
quietly itemscreen *
matrix TID_P = r(pairs)
tid_ck `=el(TID_P, 1, 6) == 1 & el(TID_P, 1, 1) == 1 & el(TID_P, 1, 2) == 13 & el(TID_P, 1, 7) == 0' at the bound: a copy is about equal
mata: st_local("a", strofreal(sum((substr(cat("$TID_LG"), 1, 9) :== "  q1 - d1") :& (substr(cat("$TID_LG"), 59, .) :== "(about equal)")) == 1))
tid_ck `a' at the bound: the row has the column

* ---- 5 -----------------------------------------------------------------------
quietly import delimited using "fixtures/data/itemscreen_none.csv", clear delimiters(",") varnames(1)
tid_log itemscreen *
mata: st_local("a", strofreal(sum(strpos(cat("$TID_LG"), "strongly")) == 0 & sum(strpos(cat("$TID_LG"), "Last column")) == 0))
tid_ck `a' no listed pair: neither the column nor its paragraph

if $TID_NF {
    display as error "test_itemscreen_tied: $TID_NF check(s) failed"
    exit 9
}
display as result "test_itemscreen_tied: all checks passed"
exit 0
