*! First version: 99 checks, all passed on the first run, StataMP 18, 2026-12-30. Extended the same day after the review
*! (check 3's standard errors, one-factor block and data; checks that an order changes; lists of correlations).
*!
*! Option sort of efa() (0.11.0; spec Module 12, Sorted loadings): dwlsmv_loadorder.mata and the display of dwlsmv.ado.
*! Every comparison is exact: an order against an order written by hand or found here by repeated search for the largest
*! loading left (srt_want, srt_list: not the routine's sort by keys), and printed rows against the printed rows of the
*! unsorted output, as text. No tolerance is used.
*!
*!   1  the four Mata routines on hand-written input: negative loadings, an exact tie between factors (listed once) and between
*!      items, a factor that is no item's largest, one factor, values that differ beyond the printed digits
*!   2  one block (Case F, items in a mixed order): the loadings, se, ci side by side and ci as lists: the order, and each row
*!      equal to the unsorted row of that name; estimation prints what replay prints; e() unchanged; no sort, no change
*!   3  two blocks that share an item, and a predicted block: each block by its own loadings
*!   4  standardized with an outside factor: each section in order, rows as in the unsorted table; r(table) identical
*!   5  a fit that did not converge is sorted too
*!   6  refusals: without efa() rc 198, at estimation (nothing fitted: e() is as before) and on replay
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

global SRT_NF 0
tempfile lg
global SRT_LG "`lg'"

* runs a command, its output in $SRT_LG
capture program drop srt_run
program srt_run, rclass
    capture quietly log close srtlog
    quietly log using "$SRT_LG", text replace name(srtlog)
    capture noisily `0'
    local rc = _rc
    quietly log close srtlog
    return scalar rc = `rc'
end

capture program drop srt_ok
program srt_ok
    args cond label
    if !(`cond') {
        display as error "test_efa_sort: FAILED `label'"
        global SRT_NF = $SRT_NF + 1
    }
    else display as text "  ok   `label'"
end

mata:
void srt_eq(string scalar label, transmorphic matrix a, transmorphic matrix b)
{
    if (a == b) {
        printf("{txt}  ok   %s\n", label)
    }
    else {
        errprintf("test_efa_sort: FAILED %s\n", label)
        a
        b
        st_global("SRT_NF", strofreal(strtoreal(st_global("SRT_NF")) + 1))
    }
}

real scalar srt_has(string scalar s)
{
    return(any(strpos(cat(st_global("SRT_LG")), s) :> 0))
}

// the printed rows of the table that starts at the nth line containing head (then the lines with a name left of the
// bar and something right of it, up to the first line without a bar after one of them): (name, the line)
string matrix srt_rows(string scalar head, | real scalar nth)
{
    string colvector L
    string matrix R
    string scalar nm, rest
    real scalar i, p, hit, n

    n   = (args() < 2 ? 1 : nth)
    L   = cat(st_global("SRT_LG"))
    R   = J(0, 2, "")
    hit = 0
    for (i = 1; i <= rows(L); i++) {
        if (hit < n) {
            if (strpos(L[i], head) > 0) {
                hit++
            }
            continue
        }
        p = strpos(L[i], "|")
        if (p == 0) {
            if (rows(R) > 0) {
                return(R)
            }
            continue
        }
        nm   = strtrim(substr(L[i], 1, p - 1))
        rest = strtrim(substr(L[i], p + 1, .))
        if (nm != "" & rest == "") {
            return(R)
        }
        if (nm != "") {
            R = R \ (nm, strtrim(L[i]))
        }
    }
    return(R)
}

// the rows of U in the order of the names w
string matrix srt_pick(string matrix U, string colvector w)
{
    string matrix R
    real scalar i, j

    R = J(0, 2, "")
    for (i = 1; i <= rows(w); i++) {
        for (j = 1; j <= rows(U); j++) {
            if (U[j, 1] == w[i]) {
                R = R \ U[j, .]
            }
        }
    }
    return(R)
}

// one factor's names, the largest absolute loading left each time, the first on a tie
string colvector srt_list(real colvector l, string colvector nm)
{
    real colvector left
    string colvector w
    real scalar i, best

    left = J(rows(l), 1, 1)
    w    = J(0, 1, "")
    while (sum(left) > 0) {
        best = 0
        for (i = 1; i <= rows(l); i++) {
            if (left[i]) {
                if (best == 0) {
                    best = i
                }
                else if (abs(l[i]) > abs(l[best])) {
                    best = i
                }
            }
        }
        left[best] = 0
        w = w \ nm[best]
    }
    return(w)
}

// the names of a loading matrix in the order the spec states, factor by factor
string colvector srt_want(string scalar mn)
{
    real matrix A
    string colvector nm, w
    real colvector mine
    real scalar i, k

    A  = abs(st_matrix(mn))
    nm = st_matrixrowstripe(mn)[., 2]
    w  = J(0, 1, "")
    for (k = 1; k <= cols(A); k++) {
        mine = J(rows(A), 1, 0)
        for (i = 1; i <= rows(A); i++) {
            mine[i] = (A[i, k] == max(A[i, .]))
            if (k > 1) {
                if (max(A[i, (1..(k - 1))]) == A[i, k]) {
                    mine[i] = 0
                }
            }
        }
        if (sum(mine) > 0) {
            w = w \ srt_list(select(A[., k], mine), select(nm, mine))
        }
    }
    return(w)
}

// ---- 1  hand-written input ----
void srt_hand()
{
    real matrix P
    real colvector o

    srt_eq("1: groups, size, sign, a tie between factors, a tie between items",
        dwlsmv_loadorder((.3, -.8 \ .7, .1 \ -.9, .2 \ .5, -.5 \ .1, .8 \ .7, 0)), (3 \ 2 \ 6 \ 4 \ 1 \ 5))
    srt_eq("1: a factor that is no item's largest",
        dwlsmv_loadorder((.1, .2, .9 \ .8, .3, .1 \ .2, .1, -.95)), (2 \ 3 \ 1))
    srt_eq("1: one factor", dwlsmv_loadorder((-.2 \ .6 \ -.7 \ .6)), (3 \ 2 \ 4 \ 1))
    srt_eq("1: one item", dwlsmv_loadorder((.1, .2)), 1)
    srt_eq("1: compared unrounded", dwlsmv_loadorder((.7004 \ .7004001)), (2 \ 1))
    srt_eq("1: one list, a sign and a tie", dwlsmv_listorder((.1 \ -.9 \ .9 \ 0)), (2 \ 3 \ 1 \ 4))

    // a plan: two blocks of loadings with a block that is not one between them
    P = J(7, 11, 0)
    P[., 3]  = (.2 \ -.9 \ .5 \ 1 \ 3 \ 0 \ -.4)
    P[., 9]  = (1 \ 1 \ 1 \ 2 \ 2 \ 3 \ 3)
    P[., 11] = (1 \ 1 \ 1 \ 2 \ 2 \ 1 \ 1)
    o = dwlsmv_ct_sortrows(P)
    srt_eq("1: only blocks of loadings are ordered, each in its place", o, (2 \ 3 \ 1 \ 4 \ 5 \ 7 \ 6))
    P[., 3] = J(7, 1, .5)
    srt_eq("1: equal loadings keep the plan's order", dwlsmv_ct_sortrows(P), (1::7))
    srt_eq("1: an empty plan", dwlsmv_ct_sortrows(J(0, 11, .)), J(0, 1, .))
}

// the table headed h in the current log: order w, every row that of U
void srt_cmp(string scalar label, string scalar h, string matrix U, string colvector w)
{
    string matrix R

    R = srt_rows(h)
    srt_eq(label + ": every item once", (rows(R), rows(U)), (rows(w), rows(w)))
    srt_eq(label + ": order", R[., 1], w)
    srt_eq(label + ": each row is the item's own", R, srt_pick(U, w))
}
end

mata: srt_hand()
matrix SRL = (.1, .8 \ .6, .2 \ -.7, .1)
matrix rownames SRL = a b c
matrix colnames SRL = F1 F2
matrix SRS = (1, 2 \ 3, 4 \ 5, 6)
matrix rownames SRS = a b c
matrix colnames SRS = F1 F2
mata: dwlsmv_loadsort("SRL", "SRS")
mata: srt_eq("1: matrix sorted", st_matrix("SRL"), (-.7, .1 \ .6, .2 \ .1, .8))
mata: srt_eq("1: its standard errors follow", st_matrix("SRS"), (5, 6 \ 3, 4 \ 1, 2))
mata: srt_eq("1: names follow", (st_matrixrowstripe("SRL")[., 2], st_matrixrowstripe("SRS")[., 2]), (("c" \ "b" \ "a"), ("c" \ "b" \ "a")))
mata: srt_eq("1: columns stay", (st_matrixcolstripe("SRL")[., 2]', st_matrixcolstripe("SRS")[., 2]'), ("F1", "F2", "F1", "F2"))

* ---- 2  one block ----
import delimited using "fixtures/data/case_F.csv", clear varnames(1) delimiters(",")
order y2 y5 y1 y8 y4 y3 y7 y6 y9
local mF "(F1 F2 F3 -> y2 y5 y1 y8 y4 y3 y7 y6 y9), efa(F1 F2 F3)"
srt_run dwlsmv `mF' se
srt_ok "r(rc) == 0" "2: fit rc"
matrix b0 = e(b)
matrix V0 = e(V)
matrix L0 = e(Lambda_b1)
local ind0 "`e(indicators)'"
mata: w = srt_want("L0")
mata: srt_eq("2: the items are not in sorted order already", w == st_matrixrowstripe("L0")[., 2], 0)
mata: srt_eq("2: without sort, the items' own order", srt_rows("Rotated loadings")[., 1], st_matrixrowstripe("L0")[., 2])
mata: srt_eq("2: without sort, no title says sorted", srt_has("sorted"), 0)
mata: UL = srt_rows("Rotated loadings")
mata: US = srt_rows("Standard errors of the rotated loadings")

srt_run dwlsmv, sort se
srt_ok "r(rc) == 0" "2: replay sort se rc"
mata: srt_cmp("2: loadings", "Rotated loadings, sorted", UL, w)
mata: srt_cmp("2: standard errors", "Standard errors of the rotated loadings, sorted", US, w)
mata: RP = srt_rows("Rotated loadings, sorted")
mata: RQ = srt_rows("Standard errors of the rotated loadings, sorted")
local same = mreldif(b0, e(b)) == 0 & mreldif(V0, e(V)) == 0 & mreldif(L0, e(Lambda_b1)) == 0 & "`ind0'" == "`e(indicators)'"
srt_ok "`same'" "2: e() is unchanged"
mata: srt_eq("2: e(Lambda_b1)'s names are unchanged", st_matrixrowstripe("e(Lambda_b1)"), st_matrixrowstripe("L0"))

srt_run dwlsmv `mF' sort se
srt_ok "r(rc) == 0" "2: estimation with sort rc"
mata: srt_eq("2: estimation prints what replay prints", (srt_rows("Rotated loadings, sorted") \ srt_rows("Standard errors of the rotated loadings, sorted")), (RP \ RQ))
mata: srt_eq("2: the names of e(b) are unchanged", st_matrixcolstripe("e(b)"), st_matrixcolstripe("b0"))

srt_run dwlsmv, ci
mata: UL = srt_rows("Rotated loadings")
srt_run dwlsmv, sort ci
srt_ok "r(rc) == 0" "2: replay sort ci rc"
mata: srt_cmp("2: ci side by side", "Rotated loadings, sorted", UL, w)
set linesize 78
srt_run dwlsmv, ci
mata: U1 = srt_rows("Loadings on F1")
mata: U2 = srt_rows("Loadings on F2")
mata: U3 = srt_rows("Loadings on F3")
mata: C1 = srt_rows("Correlations with F1")
mata: C2 = srt_rows("Correlations with F2")
srt_run dwlsmv, sort ci se
set linesize 120
srt_ok "r(rc) == 0" "2: replay sort ci se rc, narrow"
mata: L0 = st_matrix("L0")
mata: n0 = st_matrixrowstripe("L0")[., 2]
mata: srt_cmp("2: ci list, F1", "Loadings on F1", U1, srt_list(L0[., 1], n0))
mata: srt_cmp("2: ci list, F2", "Loadings on F2", U2, srt_list(L0[., 2], n0))
mata: srt_cmp("2: ci list, F3", "Loadings on F3", U3, srt_list(L0[., 3], n0))
* (the matrix of correlations cannot show this: each row's largest entry is its 1, so sorting it would change nothing)
mata: srt_eq("2: ci lists, both lists of correlations found", (rows(C1), rows(C2)), (2, 1))
mata: srt_eq("2: ci lists, correlations are not sorted", (srt_rows("Correlations with F1") \ srt_rows("Correlations with F2")), (C1 \ C2))
mata: srt_eq("2: ci lists, a list changes order", (srt_rows("Loadings on F1") == U1) & (srt_rows("Loadings on F2") == U2), 0)
mata: srt_eq("2: ci and se together, the matrix keeps the grouped order", srt_rows("Standard errors of the rotated loadings, sorted")[., 1], w)

* ---- 3  several blocks ----
local m1 "(F1 F2 -> y1-y6) (F3 F4 -> y4 y7-y12), efa(F1 F2) efa(F3 F4)"
local m2 "(F1 F2 -> y1-y6) (F3 F4 -> y7-y12) (F3 F4 <- F1 F2), efa(F1 F2) efa(F3 F4)"
local m3 "(F1 F2 -> y1-y6) (F3 -> y7-y12), efa(F1 F2) efa(F3)"
local n1 "a shared item"
local n2 "a predicted block"
local n3 "a block with one factor"
local d1 mbi
local d2 mbp
local d3 mbp
local h3 "Loadings, block b2"
local s3 "Standard errors of the loadings, block b2"
forvalues i = 1/3 {
    local hb "Rotated loadings, block b2"
    local sb "Standard errors of the rotated loadings, block b2"
    if `i' == 3 {
        local hb "`h3'"
        local sb "`s3'"
    }
    import delimited using "fixtures/data/esem_mb_`d`i''.csv", clear varnames(1) delimiters(",")
    srt_run dwlsmv `m`i'' se
    srt_ok "r(rc) == 0 & e(n_efa) == 2 & e(converged) == 1" "3: `n`i'': fit"
    matrix LA = e(Lambda_b1)
    matrix LB = e(Lambda_b2)
    mata: UA = srt_rows("Rotated loadings, block b1")
    mata: UB = srt_rows("`hb'")
    mata: VA = srt_rows("Standard errors of the rotated loadings, block b1")
    mata: VB = srt_rows("`sb'")
    srt_run dwlsmv, sort se
    srt_ok "r(rc) == 0" "3: `n`i'': replay sort rc"
    mata: srt_cmp("3: `n`i'', b1", "Rotated loadings, block b1, sorted", UA, srt_want("LA"))
    mata: srt_cmp("3: `n`i'', b2", "`hb', sorted", UB, srt_want("LB"))
    mata: srt_cmp("3: `n`i'', b1, standard errors", "Standard errors of the rotated loadings, block b1, sorted", VA, srt_want("LA"))
    mata: srt_cmp("3: `n`i'', b2, standard errors", "`sb', sorted", VB, srt_want("LB"))
    mata: srt_eq("3: `n`i'': block b2 changes order", srt_want("LB") == UB[., 1], 0)
    if `i' == 1 mata: srt_eq("3: the shared item is in both blocks", (anyof(UA[., 1], "y4"), anyof(UB[., 1], "y4")), (1, 1))
}

* ---- 4  standardized ----
import delimited using "fixtures/data/esem_i.csv", clear varnames(1) delimiters(",")
quietly dwlsmv (F1 F2 -> y1-y6) (G -> y7-y9) (G <- F1 F2), efa(F1 F2)
quietly dwlsmv, standardized
matrix T0 = r(table)
quietly dwlsmv, standardized sort
matrix T1 = r(table)
mata: srt_eq("4: r(table) is identical, names included", (st_matrix("T1"), st_matrix("T0")), (st_matrix("T0"), st_matrix("T1")))
mata: srt_eq("4: r(table)'s columns", st_matrixcolstripe("T1"), st_matrixcolstripe("T0"))
srt_run dwlsmv, standardized
mata: srt_eq("4: without sort, no line says so", srt_has("Loadings are sorted"), 0)
mata: U1 = srt_rows("Loadings on F1")
mata: U2 = srt_rows("Loadings on F2")
mata: U3 = srt_rows("Loadings on G")
mata: X0 = srt_rows("Structural"), srt_rows("Structural")
mata: Y0 = srt_rows("Variances")
srt_run dwlsmv, standardized sort
srt_ok "r(rc) == 0" "4: standardized sort rc"
mata: srt_eq("4: the line that says so", srt_has("Loadings are sorted by absolute size within each factor."), 1)
* the standardized loadings by name from r(table), one column per factor; absent is missing, so it would show
mata:
real colvector srt_std(string scalar f, string colvector nm)
{
    string matrix s
    real matrix T
    real colvector l
    real scalar i, j

    s = st_matrixcolstripe("T0")
    T = st_matrix("T0")
    l = J(rows(nm), 1, .)
    for (i = 1; i <= rows(nm); i++) {
        for (j = 1; j <= rows(s); j++) {
            if (s[j, 1] == nm[i] & s[j, 2] == f) {
                l[i] = T[1, j]
            }
        }
    }
    return(l)
}
end
mata: srt_eq("4: six, six and three loadings, all found", (rows(U1), rows(U2), rows(U3), missing(srt_std("F1", U1[., 1])), missing(srt_std("F2", U2[., 1])), missing(srt_std("G", U3[., 1]))), (6, 6, 3, 0, 0, 0))
mata: srt_cmp("4: section F1", "Loadings on F1", U1, srt_list(srt_std("F1", U1[., 1]), U1[., 1]))
mata: srt_cmp("4: section F2", "Loadings on F2", U2, srt_list(srt_std("F2", U2[., 1]), U2[., 1]))
mata: srt_cmp("4: section G, outside the block", "Loadings on G", U3, srt_list(srt_std("G", U3[., 1]), U3[., 1]))
mata: srt_eq("4: the sections change order", (srt_rows("Loadings on F1") == U1) + (srt_rows("Loadings on G") == U3), 0)
mata: srt_eq("4: the other sections do not", ((srt_rows("Structural"), srt_rows("Structural")) == X0) & (srt_rows("Variances") == Y0) & rows(X0) == 2 & rows(Y0) > 0, 1)
srt_run dwlsmv (F1 F2 -> y1-y6) (G -> y7-y9) (G <- F1 F2), efa(F1 F2) standardized sort
srt_ok "r(rc) == 0" "4: at estimation, rc"
mata: srt_cmp("4: at estimation, section F1", "Loadings on F1", U1, srt_list(srt_std("F1", U1[., 1]), U1[., 1]))

* ---- 5  a fit that did not converge (Case E at three factors, as test_efa_surface.do 8b) ----
import delimited using "fixtures/data/case_E.csv", clear varnames(1) delimiters(",")
srt_run dwlsmv (F1 F2 F3 -> y1-y6), efa(F1 F2 F3)
srt_ok "r(rc) == 0 & e(converged) == 0" "5: did not converge"
matrix L5 = e(Lambda_b1)
mata: UL = srt_rows("Rotated loadings")
srt_run dwlsmv, sort se ci
srt_ok "r(rc) == 0" "5: replay sort rc"
mata: srt_eq("5: the order changes", srt_want("L5") == UL[., 1], 0)
mata: srt_cmp("5: the last iterate", "Rotated loadings, sorted", UL, srt_want("L5"))

* ---- 6  refusals ----
local cl0 `"`e(cmdline)'"'
srt_run dwlsmv (F -> y1-y3), sort
srt_ok "r(rc) == 198" "6: without efa(), rc 198"
mata: srt_eq("6: the message", srt_has("option sort belongs to efa()"), 1)
local same = `"`e(cmdline)'"' == `"`cl0'"' & e(n_efa) == 1
srt_ok "`same'" "6: nothing was fitted"
quietly dwlsmv (F -> y1-y3)
foreach o in "sort" "standardized sort" {
    srt_run dwlsmv, `o'
    srt_ok "r(rc) == 198" "6: replay of a CFA with `o', rc 198"
    mata: srt_eq("6: the message, `o'", srt_has("option sort belongs to efa()"), 1)
}

adopath - "`here'/src/ado"
adopath - "`here'/build"
if $SRT_NF {
    display as error _n "test_efa_sort: $SRT_NF failure(s)"
    exit 9
}
display as result "test_efa_sort: the order, se, ci, several blocks, standardized, a last iterate and the refusals hold"
exit 0
