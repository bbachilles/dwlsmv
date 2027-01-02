*! estat reliability (0.11.0): the reliability of a sum score, categorical omega.
*! Spec Module 12, "Reliability of a sum score"; derivation spec/derivations/reliability.qmd.
*!
*!   1  the coefficient at population parameters against fixtures/expected/rel_ref.csv (integration over the
*!      factors, no bivariate normal probability), bound 1e-9; the arcsine closed form, 1e-12
*!   2  each status for a missing value at its boundary, with a valid control; the item it names
*!   3  the items that run against the others (RL8): a single one, an even split, an unlinked item
*!   4  the interval: its formula, the floor at 0, the limits below 1
*!   5  the command on one factor: value, standard error against central differences of the whole
*!      command in e(b), item codes, reverse(), metric, stored results, results without the data
*!   6  two factors, a residual covariance, a path, a cross-loading, items(), total; the standard error of each
*!   7  efa(): one score per block, the same under another order of the factors; a second-order factor;
*!      a block with outside factors
*!   8  several groups: value and standard error per group, codes that differ between groups
*!   9  refusals by exact return code, and inadmissible estimates put into e(b), with a valid set beside them
*!  10  what estat did before is unchanged; e(b) and e(V) are not touched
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

global RL_NF 0
global RL_N 0
capture program drop rl_ok
program rl_ok
    args cond label
    global RL_N = $RL_N + 1
    if !(`cond') {
        display as error "test_reliability: `label'"
        global RL_NF = $RL_NF + 1
    }
end

* put a value into one column of e(b), leaving everything else
capture program drop rl_put
program rl_put, eclass
    args col val
    tempname b
    matrix `b' = e(b)
    matrix `b'[1, `col'] = `val'
    ereturn repost b = `b'
end

* 1 in r(found) if the output of estat reliability, line breaks removed, contains a text
capture program drop rl_note
program rl_note, rclass
    args txt opts
    tempfile f
    quietly log using `"`f'"', text name(rl_note) replace
    noisily estat reliability, `opts'
    quietly log close rl_note
    mata: st_local("all", invtokens(strtrim(cat(st_local("f"))')))
    return scalar found = (strpos(stritrim(`"`all'"'), `"`txt'"') > 0)
end

* the fit in e() without its e(V)
capture program drop rl_nov
program rl_nov, eclass
    tempname b C
    matrix `b' = e(b)
    matrix `C' = e(codes)
    local ind `"`e(indicators)'"'
    local n = e(N)
    ereturn post `b', obs(`n')
    ereturn matrix codes = `C'
    ereturn scalar converged = 1
    ereturn local indicators "`ind'"
    ereturn local estat_cmd "dwlsmv_estat"
    ereturn local cmd "dwlsmv"
end

capture program drop rl_num
program rl_num, rclass
    * central differences, extrapolated once, of every omega in r(table) by every free column of e(b);
    * returns the largest relative difference between the reported standard error and sqrt(g V g')
    syntax [, OPTs(string)]
    tempname b0 V T g x d1 d2 s worst
    matrix `b0' = e(b)
    matrix `V' = e(V)
    quietly estat reliability, `opts'
    matrix `T' = r(table)
    local q = colsof(`b0')
    local n = rowsof(`T')
    matrix `g' = J(`n', `q', 0)
    forvalues i = 1/`q' {
        if `V'[`i', `i'] == 0 continue
        scalar `x' = `b0'[1, `i']
        foreach k in 1 2 {
            rl_put `i' `x'+`k'*1e-3
            quietly estat reliability, `opts'
            matrix `d`k'' = r(table)
            rl_put `i' `x'-`k'*1e-3
            quietly estat reliability, `opts'
            matrix `d`k'' = (`d`k'' - r(table)) / (2 * `k' * 1e-3)
        }
        rl_put `i' `x'
        forvalues r = 1/`n' {
            matrix `g'[`r', `i'] = (4 * `d1'[`r', 2] - `d2'[`r', 2]) / 3
        }
    }
    matrix `s' = `g' * `V' * `g''
    scalar `worst' = 0
    forvalues r = 1/`n' {
        scalar `worst' = max(`worst', cond(missing(`T'[`r', 3]), 1e9, abs(sqrt(`s'[`r', `r']) / `T'[`r', 3] - 1)))
    }
    return scalar worst = `worst'
    return scalar n = `n'
end

* ==== 1 to 4, on matrices ==========================================================================
import delimited using "fixtures/expected/rel_ref.csv", clear varnames(1) delimiters(",") stringcols(_all)
mata:
RL_K = st_sdata(., "case") :+ " " :+ st_sdata(., "set")
RL_V = strtoreal(st_sdata(., "value"))
void rl_ck(real scalar ok, string scalar label)
{
    stata("rl_ok " + (ok ? "1" : "0") + " " + char(34) + label + char(34))
}
real scalar rl_ref(string scalar key)
{
    external string colvector RL_K
    external real colvector RL_V
    real colvector at
    at = selectindex(RL_K :== key)
    if (rows(at) != 1) {
        _error("test_reliability: reference not found once: " + key)
    }
    return(RL_V[at])
}
void rl_unit()
{
    real matrix T0, L, B, P, Th, D, T, C, R, A, Phi, S, G, GD, gt, R2, C2, Z
    real colvector nu, om, al, kap, u
    real rowvector ci
    real scalar w, who, k, j, a, b
    string rowvector key

    // cross
    T0 = (-1, 0, 1, . \ .2, ., ., . \ -.5, .8, ., . \ -1.2, -.3, .4, 1.3 \ 0, .7, ., .)
    L  = (.7, 0 \ .6, .3 \ 0, .8 \ .2, .5 \ .5, 0)
    B  = (0, 0 \ .3, 0)
    P  = (1, .1 \ .1, .8)
    Th = J(5, 5, 0)
    Th[1, 4] = Th[4, 1] = .15
    D  = (1, 1, 1, . \ -1, ., ., . \ 1, 3, ., . \ 1, 1, 1, 1 \ 1, 1, ., .)
    nu = J(5, 1, 0)
    om = J(5, 1, 1)
    al = J(2, 1, 0)
    T = C = R = A = Phi = kap = .
    dwlsmv_rel_model(T0, nu, om, al, L, B, P, Th, T, C, R, A, Phi, kap)
    who = .
    rl_ck(dwlsmv_rel_status(T, om, C, R, (1..5), who) == 0, "1: cross has status 0")
    w = dwlsmv_rel(T, D, C, R, (1..5))
    printf("1 cross all: difference %9.2e\n", w - rl_ref("cross all"))
    rl_ck(abs(w - rl_ref("cross all")) < 1e-9, "1: cross, all items")
    w = dwlsmv_rel(T, D, C, R, (1, 3, 4))
    rl_ck(abs(w - rl_ref("cross sub")) < 1e-9, "1: cross, items 1 3 4")
    rl_ck(abs(dwlsmv_rel(T, D, C, R, (4, 1, 3)) - w) < 1e-14, "1: the order of the items does not matter")

    // group2: scale factors, intercepts, means
    T0 = (-1.5, -.5, .5, 1.5 \ 0, ., ., . \ 0, .6, 1.1, 1.6 \ -1, 1, ., . \ -1.5, -.5, .5, 1.5)
    L  = (.7, 0 \ .6, 0 \ .5, 0 \ 0, .5 \ 0, .6)
    P  = (1.4, .1 \ .1, .7)
    nu = (0 \ .3 \ 0 \ 0 \ -.2)
    om = (.9 \ 1.1 \ .8 \ 1 \ .95)
    al = (.8 \ -.3)
    D  = (T0 :< .) :/ (T0 :< .)
    dwlsmv_rel_model(T0, nu, om, al, L, J(2, 2, 0), P, J(5, 5, 0), T, C, R, A, Phi, kap)
    w = dwlsmv_rel(T, D, C, R, (1..5))
    printf("1 group2 all: difference %9.2e\n", w - rl_ref("group2 all"))
    rl_ck(abs(w - rl_ref("group2 all")) < 1e-9, "1: group2, all items")
    rl_ck(abs(dwlsmv_rel(T, D, C, R, (1..3)) - rl_ref("group2 f1")) < 1e-9, "1: group2, items 1 to 3")

    // edge: a communality of .9 ... 1 - 1e-9, and 1
    T0  = (0, .6 \ -.4, .5 \ .1, .)
    D   = (1, 1 \ 1, 1 \ 1, .)
    key = ("u1", "u2", "u4", "u6", "u9", "one")
    u   = (.1 \ .01 \ 1e-4 \ 1e-6 \ 1e-9 \ 0)
    for (k = 1; k <= 6; k++) {
        L = sqrt((1 - u[k] \ .5 \ .4))
        C = L * L'
        if (k == 6) {
            C[1, 1] = 1
        }
        R = C
        _diag(R, 1)
        rl_ck(dwlsmv_rel_status(T0, J(3, 1, 1), C, R, (1..3), who) == 0, "1: edge " + key[k] + " has status 0")
        w = dwlsmv_rel(T0, D, C, R, (1..3))
        printf("1 edge %s: difference %9.2e\n", key[k], w - rl_ref("edge " + key[k]))
        rl_ck(abs(w - rl_ref("edge " + key[k])) < 1e-9, "1: edge " + key[k])
    }

    // binary items cut at the median
    L = (.4 \ .6 \ .7 \ .8)
    C = L * L'
    R = C
    _diag(R, 1)
    w = sum(asin(C)) / sum(asin(R))
    rl_ck(abs(dwlsmv_rel(J(4, 1, 0), J(4, 1, 1), C, R, (1..4)) - w) < 1e-12, "1: the arcsine form")

    // ---- 2. statuses. A control with status 0 stands in part 1; here each is reached from C, R below
    T0 = J(4, 1, 0)
    om = J(4, 1, 1)
    rl_ck(dwlsmv_rel_status(T0, om, C, R, (1..4), who) == 0 & who == 0, "2: control")
    T = (0, 1 \ 0, 1 \ .5, .5 \ 0, 1)
    rl_ck(dwlsmv_rel_status(T, om, C, R, (1..4), who) == 1 & who == 3, "2: equal thresholds of item 3")
    rl_ck(dwlsmv_rel_status(T, om, C, R, (1, 2, 4), who) == 0, "2: without item 3")
    rl_ck(dwlsmv_rel_status(T0, (1 \ 0 \ 1 \ 1), C, R, (1..4), who) == 1 & who == -2, "2: scale factor 0")
    C2 = C
    C2[2, 2] = 1 + 1e-12
    rl_ck(dwlsmv_rel_status(T0, om, C2, R, (1..4), who) == 2 & who == 2, "2: a communality just above 1")
    C2[2, 2] = 1
    rl_ck(dwlsmv_rel_status(T0, om, C2, R, (1..4), who) == 0, "2: a communality of exactly 1")
    // C is singular in a proper model: its smallest eigenvalue is a rounding error of either sign
    a = 0
    b = 0
    for (k = 1; k <= 50; k++) {
        L  = (.31 + k / 100 \ .42 + k / 130 \ .87 - k / 90 \ .55)
        C2 = L * L'
        R2 = C2
        _diag(R2, 1)
        a  = a + (dwlsmv_rel_status(T0, om, C2, R2, (1..4), who) != 0)
        b  = b + (min(symeigenvalues(C2)) < 0)
    }
    printf("2 singular C: %g of 50 smallest eigenvalues are negative\n", b)
    rl_ck(a == 0, "2: a rounding error is not a negative eigenvalue")
    // two factors that correlate 1.2: the total fails, each half does not
    L  = (.6, 0 \ .6, 0 \ 0, .6 \ 0, .6)
    C2 = L * (1, 1.2 \ 1.2, 1) * L'
    R2 = C2
    _diag(R2, 1)
    rl_ck(dwlsmv_rel_status(T0, om, C2, R2, (1..4), who) == 3, "2: a factor correlation above 1")
    rl_ck(dwlsmv_rel_status(T0, om, C2, R2, (1, 2), who) == 0, "2: one factor's items only")
    // Theta: item variances .84, .64, .51, .36; a residual covariance beyond sqrt(.84 * .64)
    R2 = R
    R2[1, 2] = R2[2, 1] = R[1, 2] + .74
    rl_ck(dwlsmv_rel_status(T0, om, C, R2, (1..4), who) == 4, "2: Theta not positive semidefinite")
    R2[1, 2] = R2[2, 1] = R[1, 2] + .73
    rl_ck(dwlsmv_rel_status(T0, om, C, R2, (1..4), who) == 0, "2: Theta just inside")
    // R singular while C and Theta are positive semidefinite: two items without error on one factor
    C2 = J(2, 2, 1)
    rl_ck(dwlsmv_rel_status(J(2, 1, 0), J(2, 1, 1), C2, J(2, 2, 1), (1, 2), who) == 5, "2: R singular")

    // ---- 3. items that run against the others
    L = (.7 \ .6 \ -.5 \ .8)
    C = L * L'
    T0 = (-.5, .5 \ 0, .7 \ -.2, .9 \ -1, 1)
    D  = J(4, 2, 1)
    Z  = dwlsmv_rel_sign(T0, D, C, (1..4))
    rl_ck(rows(Z) == 4 & Z[., 3]' == (0, 0, 1, 0) & Z[1, 4] == 0, "3: one reversed item")
    D[3, .] = (-1, -1)
    rl_ck(rows(dwlsmv_rel_sign(T0, D, C, (1..4))) == 0, "3: nothing after reversing it")
    D = J(4, 2, 1)
    L = (-.7 \ .6 \ .5 \ .8)
    Z = dwlsmv_rel_sign(T0, D, L * L', (1..4))
    rl_ck(rows(Z) == 4 & Z[., 3]' == (1, 0, 0, 0), "3: the first item is the reversed one")
    L = (.7 \ -.6 \ .5 \ -.8)
    Z = dwlsmv_rel_sign(T0, D, L * L', (1..4))
    rl_ck(rows(Z) == 4 & Z[., 3]' == (0, 1, 0, 1) & Z[1, 4] == 1, "3: an even split, the side without the first item")
    // two factors that correlate .05: weakly linked, still one block, so an even split of all four
    L = (.7, 0 \ .6, 0 \ 0, -.5 \ 0, -.8)
    Z = dwlsmv_rel_sign(T0, D, L * (1, .05 \ .05, 1) * L', (1..4))
    rl_ck(rows(Z) == 4, "3: a weak link is a link")
    if (rows(Z) == 4) {
        rl_ck(Z[., 3]' == (0, 0, 1, 1) & Z[1, 4] == 1, "3: the even split over a weak link")
    }
    // two unrelated factors, the second with an even split
    L = (.7, 0 \ .6, 0 \ 0, .5 \ 0, -.8)
    Z = dwlsmv_rel_sign(T0, D, L * L', (1..4))
    rl_ck(rows(Z) == 2 & Z[., 2]' == (3, 4) & Z[., 3]' == (0, 1), "3: unrelated blocks are judged apart")

    // ---- 4. the interval
    ci = dwlsmv_rel_ci(.8, .02, 95)
    a  = invnormal(.975) * .02 / .2
    rl_ck(abs(ci[1] - (1 - .2 * exp(a))) < 1e-14 & abs(ci[2] - (1 - .2 * exp(-a))) < 1e-14, "4: the formula")
    b  = invnormal(.95) * .02 / .2
    ci = dwlsmv_rel_ci(.8, .02, 90)
    rl_ck(abs(ci[1] - (1 - .2 * exp(b))) < 1e-14, "4: level 90")
    ci = dwlsmv_rel_ci(.3, .5, 95)
    rl_ck(ci[1] == 0 & ci[2] < 1 & ci[2] > .3, "4: the floor at 0")
    rl_ck(missing(dwlsmv_rel_ci(.8, ., 95)) == 2, "4: missing without a standard error")
}
rl_unit()
end

* ==== 5. one factor ================================================================================
import delimited using "fixtures/data/case_D.csv", clear varnames(1) delimiters(",")
quietly dwlsmv (F1 -> y1-y4)
rl_ok "_rc == 0 & e(converged) == 1" "5: Case D fits"
rl_ok `""`e(estat_cmd)'" == "dwlsmv_estat""' "5: e(estat_cmd)"
tempname b1 V1 T1 T2 C1
matrix `b1' = e(b)
matrix `V1' = e(V)
matrix `C1' = e(codes)
rl_ok "rowsof(`C1') == 4 & `C1'[1, 1] == 0 & `C1'[4, 3] == 2" "5: e(codes)"
noisily estat reliability
matrix `T1' = r(table)
rl_ok "rowsof(`T1') == 1 & `T1'[1, 1] == 4 & `T1'[1, 6] == 0" "5: one row, four items, status 0"
rl_ok `""`: rownames `T1''" == "F1""' "5: the row is named F1"
rl_ok "r(N) == e(N) & r(level) == c(level)" "5: r(N) and r(level)"
local rm : r(matrices)
rl_ok "`: list posof "sets" in rm' > 0 & `: list posof "table" in rm' > 0" "5: r(sets) and r(table) exist"
rl_ok "mreldif(e(b), `b1') == 0 & mreldif(e(V), `V1') == 0" "5: e(b) and e(V) unchanged"
rl_num
display "5 Case D: standard error against differences, relative " %9.2e r(worst)
rl_ok "r(worst) < 1e-7" "5: the standard error"
estat reliability, items(y1 y2 y3 y4)
matrix `T2' = r(table)
rl_ok "reldif(`T1'[1, 2], `T2'[1, 2]) < 1e-14 & reldif(`T1'[1, 3], `T2'[1, 3]) < 1e-14" "5: items() with every item is the default"
estat reliability, items(y1-y3) level(90)
rl_ok "el(r(table), 1, 1) == 3 & r(level) == 90" "5: a range in items(), and level()"
* codes: 1 to K instead of 0 to K-1 changes nothing; a gap does
foreach v of varlist y1-y4 {
    generate byte s`v' = `v' + 1
}
preserve
drop y1-y4
rename s* *
quietly dwlsmv (F1 -> y1-y4)
quietly estat reliability
rl_ok "reldif(el(r(table), 1, 2), `T1'[1, 2]) < 1e-14" "5: codes 1, 2, 3 as 0, 1, 2"
restore
preserve
quietly summarize y1
quietly replace y1 = y1 + 2 if y1 == r(max)
quietly dwlsmv (F1 -> y1-y4)
rl_ok "mreldif(e(b), `b1') == 0" "5: a gap in the codes leaves the fit as it is"
quietly estat reliability
rl_ok "reldif(el(r(table), 1, 2), `T1'[1, 2]) > 1e-4" "5: a gap in the codes changes the coefficient"
rl_num
rl_ok "r(worst) < 1e-7" "5: the standard error with a gap"
restore
* reverse() against recoding and refitting, and the note
quietly dwlsmv (F1 -> y1-y4)
estat reliability, reverse(y2)
rl_ok `""`r(reversed)'" == "y2" & "`r(against)'" == "y2""' "5: a correct item reversed is named"
matrix `T2' = r(table)
rl_note "y2 runs against the other items of F1. You named y2 in reverse(); check whether it needs reversing." reverse(y2)
rl_ok "r(found)" "5: the note for an item reversed without need"
quietly estat reliability, reverse(y2)
rl_ok "el(r(sets), 1, 2) == -1 & el(r(sets), 1, 1) == 1" "5: r(sets) marks the reversed item"
rl_num, opts(reverse(y2))
rl_ok "r(worst) < 1e-7" "5: the standard error with a reversed item"
preserve
quietly summarize y2
quietly replace y2 = r(max) + r(min) - y2
quietly dwlsmv (F1 -> y1-y4), metric(unitvariance)
quietly estat reliability
display "5 recoded item: value " %9.2e reldif(el(r(table), 1, 2), `T2'[1, 2]) ", SE " %9.2e reldif(el(r(table), 1, 3), `T2'[1, 3])
rl_ok "reldif(el(r(table), 1, 2), `T2'[1, 2]) < 1e-6 & reldif(el(r(table), 1, 3), `T2'[1, 3]) < 1e-5" "5: reverse() is recoding"
rl_ok `""`r(against)'" == "y2""' "5: the recoded item is named"
rl_note "y2 runs against the other items of F1. If it was not recoded, add reverse(y2)."
rl_ok "r(found)" "5: the note for an item that needs reversing"
quietly estat reliability, reverse(y2)
rl_ok "reldif(el(r(table), 1, 2), `T1'[1, 2]) < 1e-6" "5: reverse() undoes the recoding"
rl_ok `""`r(against)'" == """' "5: nothing named after it"
restore
* the metric
quietly dwlsmv (F1 -> y1-y4), metric(unitvariance)
quietly estat reliability
rl_ok "reldif(el(r(table), 1, 2), `T1'[1, 2]) < 1e-6 & reldif(el(r(table), 1, 3), `T1'[1, 3]) < 1e-5" "5: the same under metric(unitvariance)"
* stored results, and no data
estimates store rl_m
tempfile est
estimates save `"`est'"'
clear
estimates use `"`est'"'
capture noisily estat reliability, items(y1 y3 y4)
rl_ok "_rc == 0" "5: from a file, with no data"
capture estat reliability, items(y1-y3)
rl_ok "_rc == 198" "5: a range needs the data"
estimates drop _all

* ==== 6. two factors ===============================================================================
import delimited using "fixtures/data/case_E.csv", clear varnames(1) delimiters(",")
quietly dwlsmv (F1 -> y1-y3) (F2 -> y4-y6), cov(e.y1*e.y2)
estat reliability, total
matrix `T1' = r(table)
rl_ok "rowsof(`T1') == 3 & `T1'[1, 1] == 3 & `T1'[3, 1] == 6" "6: F1, F2 and the total"
rl_ok `""`: rownames `T1''" == "F1 F2 total""' "6: the rows' names"
rl_num, opts(total)
display "6 residual covariance: relative " %9.2e r(worst)
rl_ok "r(worst) < 1e-7 & r(n) == 3" "6: the standard errors with a residual covariance"
estat reliability
rl_ok "rowsof(r(table)) == 2" "6: no total unless asked"
quietly dwlsmv (F1 -> y1-y3) (F2 -> y4-y6) (F2 <- F1)
rl_num, opts(total)
rl_ok "r(worst) < 1e-7" "6: the standard errors with a path"
quietly estat reliability
matrix `T1' = r(table)
quietly dwlsmv (F1 -> y1-y3) (F2 -> y4-y6)
quietly estat reliability
rl_ok "reldif(el(r(table), 2, 2), `T1'[2, 2]) < 1e-6 & reldif(el(r(table), 2, 3), `T1'[2, 3]) < 1e-5" "6: a path or a covariance, the same model and score"
quietly dwlsmv (F1 -> y1-y4) (F2 -> y4-y6)
estat reliability
local rm : r(matrices)
rl_ok "`: list posof "table" in rm' == 0" "6: a shared item leaves no default score"
rl_note "y4 loads on F1 and F2, so no score is shown"
rl_ok "r(found)" "6: the note on the shared item"
estat reliability, items(y4 y5 y6)
rl_ok "el(r(table), 1, 1) == 3 & el(r(table), 1, 6) == 0" "6: items() gives it"
rl_num, opts(items(y4 y5 y6) total)
rl_ok "r(worst) < 1e-7 & r(n) == 2" "6: the standard errors with a cross-loading"
quietly dwlsmv (F1 -> y1-y3 y4@0) (F2 -> y4-y6)
quietly estat reliability
rl_ok "rowsof(r(table)) == 2" "6: a loading fixed at 0 does not count"

* ==== 7. efa(), a block with outside factors, a second-order factor ================================
import delimited using "fixtures/data/esem_i.csv", clear varnames(1) delimiters(",")
quietly dwlsmv (F1 F2 -> y1-y6), efa(F1 F2)
capture noisily estat reliability
rl_ok "_rc == 0" "7: the command runs after efa()"
matrix `T1' = r(table)
rl_ok "rowsof(`T1') == 1 & `T1'[1, 1] == 6 & `T1'[1, 6] == 0" "7: one score per block"
rl_num
display "7 efa: relative " %9.2e r(worst)
rl_ok "r(worst) < 1e-6" "7: the standard error through the rotated e(V)"
quietly dwlsmv (F2 F1 -> y1-y6), efa(F2 F1)
quietly estat reliability
rl_ok "reldif(el(r(table), 1, 2), `T1'[1, 2]) < 1e-6 & reldif(el(r(table), 1, 3), `T1'[1, 3]) < 1e-5" "7: the order of the factors does not matter"
quietly dwlsmv (F1 F2 -> y1-y6), efa(F1 F2) epsilon(.05)
quietly estat reliability
display "7 another epsilon: value " %9.2e reldif(el(r(table), 1, 2), `T1'[1, 2]) ", SE " %9.2e reldif(el(r(table), 1, 3), `T1'[1, 3])
rl_ok "reldif(el(r(table), 1, 2), `T1'[1, 2]) < 1e-6 & reldif(el(r(table), 1, 3), `T1'[1, 3]) < 1e-5" "7: another rotation gives the same"
quietly dwlsmv (F1 F2 -> y1-y6) (G -> y7-y9) (F1 F2 <- G), efa(F1 F2)
estat reliability, total
matrix `T1' = r(table)
rl_ok `""`: rownames `T1''" == "G efa_b1 total""' "7: G, the block and the total"
rl_num, opts(total)
rl_ok "r(worst) < 1e-6" "7: the standard errors with a predicted block"
import delimited using "fixtures/data/case_H.csv", clear varnames(1) delimiters(",")
capture noisily quietly dwlsmv (F1 -> y1-y4) (F2 -> y5-y8) (F3 -> y9-y12) (S -> F1 F2 F3)
rl_ok "_rc == 0 & e(converged) == 1" "7: a second-order fit"
estat reliability, total
matrix `T1' = r(table)
rl_ok `""`: rownames `T1''" == "F1 F2 F3 total""' "7: no row for the second-order factor"
rl_num, opts(total)
rl_ok "r(worst) < 1e-7" "7: the standard errors with a second-order factor"
* a negative variance of the second-order factor, small enough that every score passes its own checks
local col = colnumb(e(b), "/var(S)")
rl_ok "!missing(`col')" "7: premise, /var(S) is in e(b)"
rl_put `col' -.001
quietly estat reliability, total
matrix `T2' = r(table)
rl_ok "rowsof(`T2') == 4 & `T2'[1, 6] == 0 & `T2'[2, 6] == 0 & `T2'[3, 6] == 0 & `T2'[4, 6] == 0" ///
    "7: premise, every score passes with a negative var(S)"
rl_note "The solution as a whole is inadmissible" total
rl_ok "r(found)" "7: the note on the whole solution, from the factors alone"

* ==== 8. several groups ============================================================================
import delimited using "fixtures/data/mg_D.csv", clear varnames(1) delimiters(",")
local gv g
local its y1 y2 y3 y4 y5
foreach lev in configural thresholds metric scalar {
    quietly dwlsmv (F1 -> `its'), group(`gv') invariance(`lev') metric(unitvariance)
    estat reliability
    matrix `T1' = r(table)
    rl_ok "rowsof(`T1') == rowsof(e(K)) & `T1'[2, 6] == 0" "8 `lev': one row per group"
    rl_num
    display "8 `lev': relative " %9.2e r(worst)
    rl_ok "r(worst) < 1e-6" "8 `lev': the standard errors"
    if "`lev'" == "metric" {
        * the intercepts of group 2 are free at this level, so their derivative is tested here
        local col = colnumb(e(b), "y2:2.g")
        rl_ok "!missing(`col')" "8: premise, y2:2.g is in e(b)"
        tempname V8
        matrix `V8' = e(V)
        rl_ok "`V8'[`col', `col'] > 0" "8: premise, the intercept of y2 in group 2 is free"
    }
}
quietly dwlsmv (F1 -> `its'), group(`gv') invariance(configural) metric(unitvariance)
quietly estat reliability
matrix `T1' = r(table)
quietly levelsof `gv', local(gs)
local g1 : word 1 of `gs'
quietly dwlsmv (F1 -> `its') if `gv' == `g1', metric(unitvariance)
quietly estat reliability
rl_ok "reldif(el(r(table), 1, 2), `T1'[1, 2]) < 1e-6" "8: configural is the separate fit"
quietly replace y1 = y1 * 2 if `gv' == `g1'
quietly dwlsmv (F1 -> `its'), group(`gv') invariance(configural) metric(unitvariance)
estat reliability
rl_note "y1 takes different values in the groups"
rl_ok "r(found)" "8: the note on different codes"
quietly estat reliability
rl_ok "reldif(el(r(table), 1, 2), `T1'[1, 2]) > 1e-5 & reldif(el(r(table), 2, 2), `T1'[2, 2]) < 1e-10" "8: each group uses its own codes"

* ==== 9. refusals and inadmissible estimates =======================================================
import delimited using "fixtures/data/case_E.csv", clear varnames(1) delimiters(",")
generate byte x = mod(_n, 2)
quietly dwlsmv (F1 -> y1-y3) (F2 -> y4-y6)
estimates store rl_e
foreach o in "items(y1)" "items(y1 y1 y2)" "items(y1 x)" "items(y1 nosuch)" "reverse(x)" "reverse(y1 y1)" "nosuch" {
    capture estat reliability, `o'
    rl_ok "_rc == 198" "9: `o' is refused with rc 198"
}
capture estat reliability, items(y1 y2) reverse(y5)
rl_ok "_rc == 0" "9: reverse() of an item in no score is a note"
quietly dwlsmv (F1 -> y1-y3) (F2 -> y4-y6) (F1 F2 <- x)
rl_ok `""`e(covariates)'" == "x""' "9: premise, a covariate fit"
capture estat reliability
rl_ok "_rc == 198" "9: a covariate fit is refused"
capture program drop rl_conv
program rl_conv, eclass
    ereturn scalar converged = 0
end
estimates restore rl_e
rl_conv
capture estat reliability
rl_ok "_rc == 198" "9: a fit that did not converge is refused"
* a loading that makes a communality exceed 1: F1 missing, F2 as before
estimates restore rl_e
quietly estat reliability, total
matrix `T1' = r(table)
local col = colnumb(e(b), "y2:F1")
rl_ok "!missing(`col')" "9: premise, y2:F1 is in e(b)"
rl_put `col' 5
estat reliability, total
matrix `T2' = r(table)
rl_ok "`T2'[1, 6] == 2 & missing(`T2'[1, 2]) & missing(`T2'[1, 3])" "9: status 2 for F1"
rl_ok "`T2'[2, 6] == 0 & `T2'[2, 2] == `T1'[2, 2]" "9: F2 keeps its value"
rl_ok "`T2'[3, 6] == 2" "9: status 2 for the total"
rl_note "y2 has a negative residual variance" total
rl_ok "r(found)" "9: the note names the item"
rl_note "The solution as a whole is inadmissible" total
rl_ok "r(found)" "9: the note on the whole solution"
* a residual variance of 0: the value without a standard error; close to 0: with one
quietly dwlsmv (F1 -> y1-y3) (F2 -> y4-y6), metric(unitvariance)
estimates store rl_u
local col = colnumb(e(b), "y2:F1")
rl_ok "!missing(`col')" "9: premise, y2:F1 is in e(b)"
rl_put `col' 1
capture noisily estat reliability
rl_ok "_rc == 0" "9: a residual variance of 0 does not stop the command"
matrix `T2' = r(table)
rl_ok "`T2'[1, 6] == 6 & !missing(`T2'[1, 2]) & missing(`T2'[1, 3]) & missing(`T2'[1, 4])" "9: status 6, a residual variance of 0"
rl_ok "`T2'[2, 6] == 0 & !missing(`T2'[2, 3])" "9: status 6 leaves F2 alone"
rl_note "the residual variance of y2 is practically 0"
rl_ok "r(found)" "9: the note for status 6"
rl_put `col' .999999
quietly estat reliability
rl_ok "el(r(table), 1, 6) == 0 & !missing(el(r(table), 1, 3))" "9: a residual variance of 2e-6 still has a standard error"
* no e(V)
estimates restore rl_u
quietly estat reliability
matrix `T1' = r(table)
rl_nov
capture confirm matrix e(V)
rl_ok "_rc != 0" "9: premise, no e(V)"
estat reliability
matrix `T2' = r(table)
rl_ok "`T2'[1, 6] == 6 & `T2'[1, 2] == `T1'[1, 2] & missing(`T2'[1, 3])" "9: no e(V), the value alone"
rl_note "No standard errors, because the fit has none"
rl_ok "r(found)" "9: the note without e(V)"
* a factor covariance beyond the variances: only the total fails
estimates restore rl_e
local col = colnumb(e(b), "/cov(F1,F2)")
rl_ok "!missing(`col')" "9: premise, /cov(F1,F2) is in e(b)"
rl_put `col' 1.2*sqrt(_b[/var(F1)]*_b[/var(F2)])
estat reliability, total
matrix `T2' = r(table)
rl_ok "`T2'[1, 6] == 0 & `T2'[2, 6] == 0 & `T2'[3, 6] == 3" "9: status 3 for the total only"
estimates drop _all

* ==== 10. what estat did before ====================================================================
quietly dwlsmv (F1 -> y1-y3) (F2 -> y4-y6)
matrix `b1' = e(b)
capture program drop rl_noest
program rl_noest, eclass
    ereturn local estat_cmd ""
end
foreach s in vce summarize ic nonsense {
    capture estat `s'
    local a_`s' = _rc
    if `a_`s'' == 0 {
        local m_`s' = cond("`s'" == "vce", "V", "stats")
        tempname M_`s'
        matrix `M_`s'' = r(`m_`s'')
    }
}
rl_noest
rl_ok `""`e(estat_cmd)'" == """' "10: premise, no handler"
foreach s in vce summarize ic nonsense {
    capture estat `s'
    rl_ok "_rc == `a_`s''" "10: estat `s' has the same return code"
    if `a_`s'' == 0 {
        rl_ok "mreldif(r(`m_`s''), `M_`s'') == 0" "10: estat `s' returns the same matrix"
    }
}
rl_ok "mreldif(e(b), `b1') == 0" "10: e(b) unchanged"

adopath - "`here'/src/ado"
adopath - "`here'/build"
if $RL_NF {
    display as error _n "test_reliability: $RL_NF of $RL_N check(s) failed"
    exit 9
}
display as result "test_reliability: $RL_N checks passed: the coefficient, its standard error and interval, item sets, codes, groups, statuses and refusals"
exit 0
