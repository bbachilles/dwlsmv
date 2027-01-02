*! Executed under StataMP 18 on 2026-12-30.
*!
*! vce(cluster id), the behaviour of dwlsmv and difftest (spec Module 12, "Clustered data"; the numbers against
*! references are test_cluster_ref.do's).
*!
*!   1  estimates and the unadjusted statistic are those without vce(), bit for bit; missing ids leave the sample
*!   2  one person per cluster: Gamma_C is Gamma and nothing changes to rounding; with the jackknife the
*!      standard errors differ, by a little (CL17)
*!   3  20 equal clusters: no jackknife, for five sizes and shuffled rows; 19: jackknife; both overrides
*!   4  equal clusters give J - 1 for every parameter; one held equal over two groups with equal parts 2(J_g - 1);
*!      a group without a part is left out
*!   5  another order of the rows, other labels and string ids: the same results
*!   6  the kept entry, by its counter: used by a second model, difftest and re-sorted data; not used after a change
*!      of a value, an if, a swap of two persons' clusters, the items, their order, or a dropped entry
*!   7  deleted estimates equal Stage 1 on the data without the cluster, bit for bit, a repaired pair included;
*!      a failed deletion stops at rc 459 and names the item and the cluster; two clusters per group
*!   8  the trace routine at the weights of its own matrix is dwlsmv_traces(); both guards of dwlsmv_cl_trace
*!   9  refusals by exact return code and message; difftest's refusals
*!  10  the output: t rows with their own df, level(), replay, the notes; test, estat reliability and standardized use
*!      e(df_r); efa(): the df of rotated estimates from the ratio of two fits; nothing stored without vce();
*!      intervals of efa()'s displays with each entry's t, sorted too; e(Nresid) from the clustered Gamma; e(N_clust_g)
*!  11  other paths: a fit that does not converge, one without e(V), marker recovery and difftest after it, efa() with
*!      outside factors, two blocks and a predicted block, second order, a residual covariance, ids with % and {
*!      The df there: nu at the ratio of the variances with and without clusters, for every parameter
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

global CL_NF 0
capture program drop cl_ok
program cl_ok
    args cond label
    if !(`cond') {
        display as error "test_cluster FAILED: `label'"
        global CL_NF = $CL_NF + 1
    }
    else display as text "  ok  `label'"
end

* runs a command with its output in a log; r(rc), and r(found) if the text without line breaks contains s
capture program drop cl_run
program cl_run, rclass
    gettoken s 0 : 0
    tempfile f
    capture log close cl_run
    quietly log using `"`f'"', text name(cl_run) replace
    capture noisily `0'
    local rc = _rc
    quietly log close cl_run
    mata: st_local("hit", strofreal(strpos(stritrim(invtokens(strtrim(cat(st_local("f"))'))), st_local("s")) > 0))
    return scalar rc = `rc'
    return scalar found = `hit'
end

* r(ok): does the replay print a line that holds exactly this text after its indent, and ends at column c
capture program drop cl_ends
program cl_ends, rclass
    args s c
    tempfile f
    capture log close cl_ends
    quietly log using `"`f'"', text name(cl_ends) replace
    capture noisily dwlsmv
    quietly log close cl_ends
    mata: st_local("hit", strofreal(anyof(cat(st_local("f")), (strtoreal(st_local("c")) - udstrlen(st_local("s"))) * " " + st_local("s"))))
    return scalar ok = `hit'
end

* a clustered fit's results without e(df_r), as after a fit that posts no standard errors
capture program drop cl_nodf
program cl_nodf, eclass
    ereturn scalar df_r = .
end

* the counter of the deletions
capture program drop cl_n
program cl_n, rclass
    mata: st_numscalar("r(n)", cl_count())
    return scalar n = r(n)
end

mata:

real scalar cl_count()
{
    pointer() scalar p

    p = findexternal("dwlsmv_cl_count")
    return(p == NULL ? 0 : *p)
}

// Stage 1 of the data in memory, one group; items as named, codes 0..K-1
struct dwlsmv_stage1 scalar cl_st(string scalar items, string scalar id, real scalar jk)
{
    struct dwlsmv_stage1 scalar st
    pointer(transmorphic) matrix C
    real matrix Y
    real colvector K
    real scalar j

    stata("capture drop __one")
    stata("quietly generate byte __one = 1")
    Y = st_data(., items)
    K = J(cols(Y), 1, .)
    for (j = 1; j <= cols(Y); j++) {
        K[j] = max(Y[., j]) + 1
    }
    C  = dwlsmv_cl_codes("__one", id, "", "")
    st = dwls_sample_stats(Y, K, 0, *C[1, 1])
    if (jk) {
        st.sdel = dwlsmv_cl_delete(Y, st.map, *C[1, 1], tokens(items), *C[2, 1], "")
    }
    return(st)
}

// check 1: the unadjusted statistic with and without codes
real scalar cl_traw(string scalar items, string scalar id, string scalar canon)
{
    struct dwlsmv_stage1 scalar a, b
    struct dwlsmv_fit scalar fa, fb

    a  = cl_st(items, id, 0)
    b  = dwls_sample_stats(st_data(., items), a.map.K)
    fa = dwls_fit(a, dwls_identify(canon, a.map))
    fb = dwls_fit(b, dwls_identify(canon, b.map))
    return(fa.T_raw == fb.T_raw & fa.theta == fb.theta & a.Gamma == b.Gamma & rows(b.nclus) == 0 & rows(b.GammaC) == 0)
}

// check 2: Gamma_C against Gamma with one person per cluster
real scalar cl_same(string scalar items, string scalar id)
{
    struct dwlsmv_stage1 scalar a

    a = cl_st(items, id, 0)
    return(max(abs(a.GammaC - a.Gamma)) / max(abs(a.Gamma)))
}

// check 7: every deleted estimate against Stage 1 on the reduced data; returns the largest difference
real scalar cl_del(string scalar items, string scalar id, real scalar nrep)
{
    struct dwlsmv_stage1 scalar a, b
    pointer(transmorphic) matrix C
    real matrix Y
    real scalar c, d

    a    = cl_st(items, id, 1)
    Y    = st_data(., items)
    C    = dwlsmv_cl_codes("__one", id, "", "")
    d    = 0
    nrep = sum(dwlsmv_emptycell_pairs(Y, a.map))
    for (c = 1; c <= rows(a.nclus); c++) {
        b = dwls_sample_stats(Y[selectindex(*C[1, 1] :!= c), .], a.map.K)
        d = max((d, max(abs(a.sdel[c, .]' - b.s))))
    }
    return(d)
}

// check 4: nu combined over groups. v and u are 2 x 1 parts, both groups with nJ clusters of n persons
real scalar cl_comb(real colvector v, real scalar nJ, real scalar n)
{
    struct dwlsmv_stage1 vector s
    real scalar g

    s = dwlsmv_stage1(2, 1)
    for (g = 1; g <= 2; g++) {
        s[g].nclus = J(nJ, 1, n)
        s[g].N     = nJ * n
    }
    // a group that does not contribute has no variance at the person level either
    return(dwlsmv_cl_nupar(v, (v :> 0), s))
}

// check 10: the largest relative gap between a rotated fit's df and nu at the ratio of its two variances
real scalar cl_rot(string scalar v0, string scalar v1, string scalar dn, string scalar id, real scalar jk)
{
    real colvector a, b, x, n, u
    real rowvector d
    real scalar i, nJ, w, k

    a = diagonal(st_matrix(v0))
    b = diagonal(st_matrix(v1))
    d = st_matrix(dn)
    x = st_data(., id)
    u = uniqrows(x)
    nJ = rows(u)
    n  = J(nJ, 1, .)
    for (i = 1; i <= nJ; i++) {
        n[i] = sum(x :== u[i])
    }
    k = (jk ? 1 : nJ / (nJ - 1) * (rows(x) - 1) / rows(x))
    w = 0
    for (i = 1; i <= rows(a); i++) {
        if (a[i] == 0) {
            w = max((w, (d[i] < .)))
            continue
        }
        if (d[i] >= .) {
            return(.)
        }
        w = max((w, reldif(d[i], dwlsmv_cl_nu(n, b[i] / a[i] / k))))
    }
    return(w)
}

// check 10: normalized residuals z of the first pair of items (statistic 13 of six items with three categories), without
// vce(), with nojackknife and with jackknife, against e over the root of the matrix's diagonal; and how far they differ
real rowvector cl_nres(string scalar items, string scalar id, real scalar e, real rowvector z)
{
    struct dwlsmv_stage1 scalar a
    real matrix J
    real rowvector w

    a = cl_st(items, id, 1)
    J = dwlsmv_cl_gammaj(a)
    w = e :/ sqrt((a.Gamma[13, 13], a.GammaC[13, 13], J[13, 13]) :/ a.N)
    return((mreldif(w, z), min((reldif(z[1], z[2]), reldif(z[2], z[3])))))
}

// check 8
real scalar cl_tr(string scalar items, string scalar id)
{
    struct dwlsmv_stage1 scalar a
    real matrix D, R

    a = cl_st(items, id, 0)
    // any full-rank matrix serves; fixed and with a different value in every cell
    D = J(a.map.D, 4, 1)
    D[., 2] = (1::a.map.D) :/ a.map.D
    D[., 3] = D[., 2] :^ 2
    D[., 4] = sin(1::a.map.D)
    R = dwlsmv_cl_gtraces(D, 1 :/ diagonal(a.GammaC), a.GammaC, a.map.D)
    return(max((mreldif(R[2, .], dwlsmv_traces(D, a.GammaC)[(1, 2)]), mreldif(R[1, .], R[2, .]))))
}

end

* ---- data ---------------------------------------------------------------------------
import delimited using "fixtures/data/cluster_one.csv", clear varnames(1) delimiters(",") stringcols(_all)
quietly destring *, replace
generate long n0 = _n
tempfile one two
quietly save `one'
import delimited using "fixtures/data/cluster_two.csv", clear varnames(1) delimiters(",") stringcols(_all)
quietly destring *, replace
quietly save `two'
local m "(F1 -> y1 y2 y3) (F2 -> y4 y5 y6)"
local xm "(F1 -> y1 y2 y3) (F2 -> y4 y5 y6 y3)"

* ---- 1. estimates -------------------------------------------------------------------
use `one', clear
quietly dwlsmv `m'
tempname b0 V0 b1 V1 b2 V2 M D1 D2
matrix `b0' = e(b)
matrix `V0' = e(V)
local novce `e(vce)'`e(clustvar)'
tempname T0 S0
scalar `T0' = e(T3)
scalar `S0' = e(srmr)
local z : length local novce
cl_ok "`z' == 0 & e(df_r) == . & e(N_clust) == ." "1: nothing about clusters is stored without vce()"
quietly dwlsmv `m', vce(cluster id)
matrix `b1' = e(b)
cl_ok "mreldif(`b0', `b1') == 0 & e(srmr) == `S0' & e(N) == 400" "1: e(b) and SRMR are those without vce(), bit for bit"
mata: st_local("x", invtokens(("factor F1 F2", "ind y1 y2 y3 y4 y5 y6", "lambda F1 y2 free", "lambda F1 y3 free", "lambda F2 y5 free", "lambda F2 y6 free", "psi F1 F1 free", "psi F2 F2 free", "psi F1 F2 free", "metric marker F1 y1", "metric marker F2 y4"), char(10)))
mata: st_numscalar("r1", cl_traw("y1 y2 y3 y4 y5 y6", "id", st_local("x")))
cl_ok "r1 == 1" "1: Gamma, theta and the unadjusted statistic are the same with codes, bit for bit"
quietly replace id = . in 1/7
quietly dwlsmv `m', vce(cluster id)
matrix `b1' = e(b)
quietly count if e(sample)
local ns = r(N)
quietly dwlsmv `m' if !missing(id)
matrix `b2' = e(b)
cl_ok "`ns' == 393 & e(N) == 393 & mreldif(`b1', `b2') == 0" "1: persons without an id leave the sample"

* ---- 2. one person per cluster ---------------------------------------------------------
use `one', clear
mata: st_numscalar("r1", cl_same("y1 y2 y3 y4 y5 y6", "n0"))
cl_ok "r1 < 1e-13" "2: Gamma_C is Gamma"
quietly dwlsmv `m', vce(cluster n0)
matrix `V1' = e(V)
cl_ok "e(jackknife) == 0 & e(N_clust) == 400 & reldif(e(N_clust_eff), 400) < 1e-10" "2: 400 clusters, no jackknife"
cl_ok "mreldif(`V0', `V1') < 1e-12 & reldif(e(T3_unc), `T0') < 1e-12" "2: standard errors and uncorrected T3 are today's"
quietly dwlsmv `m', vce(cluster n0, jackknife)
matrix `V2' = e(V)
local k = colnumb(`V2', "y2:F1")
local r = `V2'[`k', `k'] / `V0'[`k', `k'] - 1
display as text "      the jackknife's variance of a loading over today's, minus 1: " %9.2e `r'
cl_ok "abs(`r') > 1e-6 & abs(`r') < .05" "2: with the jackknife the variance differs, by less than 5%"

* ---- 3. which method ------------------------------------------------------------------
foreach s in 5 7 11 13 20 {
    use `one', clear
    set seed 20261230
    quietly keep in 1/`=20 * `s''
    generate double u = runiform()
    sort u
    generate k = 1 + mod(_n, 20)
    sort n0
    quietly dwlsmv `m', vce(cluster k)
    cl_ok "e(jackknife) == 0 & abs(e(N_clust_eff) - 20) < 1e-8" "3: 20 clusters of `s', shuffled: no jackknife"
}
matrix `D1' = e(df_b)
mata: st_numscalar("r1", max(abs(select(st_matrix("`D1'"), st_matrix("`D1'") :< .) :- 19)))
cl_ok "r1 < 1e-8 & abs(e(df_r) - 19) < 1e-8" "4: 20 equal clusters: 19 df for every parameter"
quietly dwlsmv `m', vce(cluster k, jackknife)
cl_ok "e(jackknife) == 1 & abs(e(df_r) - 19) < 1e-8" "3: jackknife with 20 clusters"
quietly replace k = 1 + mod(_n, 19)
quietly dwlsmv `m' in 1/380, vce(cluster k)
cl_ok "e(jackknife) == 1 & abs(e(N_clust_eff) - 19) < 1e-8" "3: 19 clusters: jackknife"
quietly dwlsmv `m' in 1/380, vce(cluster k, nojackknife)
cl_ok "e(jackknife) == 0" "3: nojackknife with 19 clusters"

* ---- 4. df over groups ------------------------------------------------------------------
mata: st_numscalar("r1", cl_comb((2 \ 2), 15, 10))
cl_ok "abs(r1 - 28) < 1e-9" "4: equal parts from two groups of 15 clusters: 28 df"
scalar r1 = .
capture mata: st_numscalar("r1", cl_comb((0 \ 2), 15, 10))
cl_ok "_rc == 0 & abs(r1 - 14) < 1e-9" "4: a group without a part is left out: 14 df"
* exact arithmetic (rational numbers, Python): sizes 5000, 5, 5 at r = 1
mata: st_numscalar("r1", dwlsmv_cl_nur((5 \ 5000 \ 5), 1))
cl_ok "reldif(r1, 1.2203695578977083) < 1e-13" "4: nu keeps its digits when one cluster dominates"
mata: st_numscalar("r1", cl_comb((0 \ 0), 15, 10))
cl_ok "r1 == ." "4: a parameter without variance has no df"

* ---- 5. order, labels, strings ------------------------------------------------------------
use `one', clear
quietly dwlsmv `m', vce(cluster id)
matrix `b1' = e(b)
matrix `V1' = e(V)
matrix `D1' = e(df_b)
tempname T1
scalar `T1' = e(T3)
generate str8 sid = "c" + string(1000 - id)
generate double u = mod(n0 * 7919, 401)
sort u
capture mata: mata drop dwlsmv_cl_kept
foreach v in id sid {
    quietly dwlsmv `m', vce(cluster `v')
    matrix `b2' = e(b)
    matrix `V2' = e(V)
    matrix `D2' = e(df_b)
    cl_ok "mreldif(`b1', `b2') < 1e-10 & mreldif(`V1', `V2') < 1e-10 & mreldif(`D1', `D2') < 1e-8 & reldif(`T1', e(T3)) < 1e-9 & e(N_clust) == 16" "5: re-sorted data, `v': the same results"
}

* ---- 6. the kept entry --------------------------------------------------------------------
use `one', clear
capture mata: mata drop dwlsmv_cl_kept
cl_n
local n = r(n)
quietly dwlsmv `m', vce(cluster id) metric(unitvariance)
estimates store small
cl_n
cl_ok "r(n) == `n' + 1" "6: computed once"
matrix `V1' = e(V)
quietly dwlsmv `xm', vce(cluster id) metric(unitvariance)
estimates store full
cl_n
cl_ok "r(n) == `n' + 1" "6: a second model on the same data uses it"
quietly difftest small full
matrix `M' = r(steps)
cl_n
cl_ok "r(n) == `n' + 1" "6: difftest uses it"
capture mata: mata drop dwlsmv_cl_kept
quietly difftest small full
* mreldif() is missing where both are, so the comparison is made in Mata
matrix `D2' = r(steps)
mata: st_numscalar("r1", st_matrix("`M'") == st_matrix("`D2'"))
cl_n
cl_ok "r(n) == `n' + 2 & r1 == 1" "6: difftest computes it when it is gone, with identical results"
sort y1 n0
quietly dwlsmv `m', vce(cluster id) metric(unitvariance)
cl_n
cl_ok "r(n) == `n' + 2" "6: re-sorted data use it"
sort n0
quietly dwlsmv `m', vce(cluster id, nojackknife)
cl_n
cl_ok "r(n) == `n' + 2" "6: nojackknife computes nothing"
* each single change, and back; the entry holds one key, so each fit below computes
local want = `n' + 2
capture program drop cl_step
program cl_step
    args lbl want
    cl_n
    cl_ok "r(n) == `want'" "6: `lbl': computed again"
end
quietly replace y1 = cond(y1 == 0, 1, 0) in 5
quietly dwlsmv `m', vce(cluster id)
local ++want
cl_step "one value changed" `want'
use `one', clear
quietly dwlsmv `m' if n0 > 3, vce(cluster id)
local ++want
cl_step "another if" `want'
quietly dwlsmv `m', vce(cluster id)
local ++want
matrix `V1' = e(V)
cl_step "the full sample again" `want'
* two persons with different answers swap their clusters
local c1 = id[1]
local j 2
while id[`j'] == `c1' | (y1[`j'] == y1[1] & y2[`j'] == y2[1]) {
    local ++j
}
local c2 = id[`j']
quietly replace id = `c2' in 1
quietly replace id = `c1' in `j'
quietly dwlsmv `m', vce(cluster id)
local ++want
matrix `V2' = e(V)
cl_step "two persons swap clusters" `want'
cl_ok "mreldif(`V1', `V2') > 1e-6" "6: and e(V) moves with the swap"
quietly dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5), vce(cluster id) metric(unitvariance)
local ++want
cl_step "an item less" `want'
quietly dwlsmv (F1 -> y2 y1 y3) (F2 -> y4 y5), vce(cluster id) metric(unitvariance)
local ++want
cl_step "another order of the items" `want'
quietly clonevar id9 = id
quietly dwlsmv (F1 -> y2 y1 y3) (F2 -> y4 y5), vce(cluster id9) metric(unitvariance)
local ++want
cl_step "another cluster variable" `want'

* ---- 7. deletions -------------------------------------------------------------------------
use `one', clear
mata: r = .
mata: st_numscalar("r1", cl_del("y1 y2 y3 y4 y5 y6", "id", r))
cl_ok "r1 == 0" "7: deleted estimates equal Stage 1 on the reduced data, bit for bit"
* two binary items with one empty cell, in the sample and in every deletion
generate byte z1 = y1 > 0
generate byte z2 = z1 == 1 & y4 > 0
generate byte z3 = y5 > 0
scalar r1 = .
capture mata: st_numscalar("r1", cl_del("z1 z2 z3", "id", r))
local rc = _rc
mata: st_numscalar("r2", r)
cl_ok "`rc' == 0 & r1 == 0 & r2 == 1" "7: the same with a pair repaired for an empty cell"
* the lowest category of y3 only in cluster 55
quietly generate byte w3 = y3
quietly replace w3 = 1 if y3 == 0 & id != 55
quietly count if w3 == 0
cl_ok "r(N) > 0" "7: the category is in use"
cl_run "without cluster 55" dwlsmv (F1 -> y1 y2 w3) (F2 -> y4 y5 y6), vce(cluster id)
cl_ok "r(rc) == 459 & r(found)" "7: a failed deletion: rc 459, the cluster is named"
cl_run "w3: a category is used in this cluster only" dwlsmv (F1 -> y1 y2 w3) (F2 -> y4 y5 y6), vce(cluster id)
cl_ok "r(rc) == 459 & r(found)" "7: and the item"
quietly dwlsmv (F1 -> y1 y2 w3) (F2 -> y4 y5 y6), vce(cluster id, nojackknife)
cl_ok "e(jackknife) == 0" "7: nojackknife fits it"
use `two', clear
bysort g (id y1 y2 y3 y4 y5): generate byte half = 10 * g + (_n > _N / 2)
quietly dwlsmv (F -> y1-y5), metric(unitvariance) group(g) invariance(configural) vce(cluster half)
matrix `M' = e(N_clust_g)
cl_ok "e(N_clust) == 4 & `M'[1, 1] == 2 & `M'[1, 2] == 2 & e(T3) < . & e(df_r) >= 1 - 1e-8 & e(df_r) < 2" "7: two clusters per group"
quietly dwlsmv (F -> y1-y5), metric(unitvariance) group(g) invariance(metric) vce(cluster half)
estimates store m2
quietly dwlsmv (F -> y1-y5), metric(unitvariance) group(g) invariance(thresholds) vce(cluster half)
estimates store t2
quietly difftest m2 t2
matrix `M' = r(steps)
* t2 corrected is t1^2 / d at two clusters, so df1 is d
local c1 = colnumb(`M', "df1")
local c2 = colnumb(`M', "F")
cl_ok "reldif(`M'[1, `c1'], `M'[1, 1]) < 1e-10 & `M'[1, `c2'] < . & `M'[1, 1] > 0" "7: difftest with two clusters per group"

* the key: the group variable and its values
use `two', clear
generate g2 = g
generate g3 = 5 * g
capture mata: mata drop dwlsmv_cl_kept
cl_n
local want = r(n)
foreach v in g g2 g g3 {
    quietly dwlsmv (F -> y1-y5), metric(unitvariance) group(`v') invariance(configural) vce(cluster id)
    local ++want
    cl_step "group variable `v'" `want'
}
quietly replace g3 = 6 * g
quietly dwlsmv (F -> y1-y5), metric(unitvariance) group(g3) invariance(configural) vce(cluster id)
local ++want
cl_step "other group values" `want'
matrix `M' = e(N_clust_g)
cl_ok "`M'[1, 1] == 12 & `M'[1, 2] == 10 & e(N_clust) == 22" "6: e(N_clust_g) holds each group's count"
cl_ok "e(N_clust_eff) <= 10 + 1e-8" "6: the effective number is that of the smaller group"
cl_run "computed from the cluster sizes in the group where it is smallest." dwlsmv
cl_ok "r(rc) == 0 & r(found)" "6: and the output says which group's it is"
local t = strtrim("`: display %9.4g e(N_clust_eff)'")
cl_run "adjusted for 22 clusters in id; effective number = `t')" dwlsmv
cl_ok "r(rc) == 0 & r(found)" "6: beside the total number of clusters"
cl_n
quietly dwlsmv (F -> y1-y5), metric(unitvariance) group(g3) invariance(configural) vce(cluster id)
cl_step "the same again: not" `want'

* ---- 8. traces ----------------------------------------------------------------------------
use `one', clear
mata: st_numscalar("r1", cl_tr("y1 y2 y3 y4 y5 y6", "id"))
cl_ok "r1 < 1e-12" "8: the trace routine at its own matrix's weights is dwlsmv_traces()"
mata: r = dwlsmv_cl_trace((2, 3 \ 2, 3), 9, 2)
capture mata: r = dwlsmv_cl_trace((2, 3 \ 2, 3), ., 2)
cl_ok "_rc == 3498" "8: a missing nu of a contributing group stops"
capture mata: r = dwlsmv_cl_trace((2, 3 \ 2, 3), 9, 0)
cl_ok "_rc == 3498" "8: D = 0 stops"

* ---- 9. refusals ----------------------------------------------------------------------------
use `one', clear
generate const = 3
generate byte x = mod(n0, 2)
quietly dwlsmv `m'
foreach t in 1 2 3 4 5 6 7 8 9 {
    if `t' == 1 local a "459|there is only one cluster|vce(cluster const)"
    if `t' == 2 local a "198|is not available with dwlsmv|vce(robust)"
    if `t' == 3 local a "198|Sampling weights are planned|vce(bootstrap)"
    if `t' == 4 local a "198|keepbound is not available with vce(cluster)|vce(cluster id) keepbound"
    if `t' == 5 local a "198|mindices is not available with vce(cluster)|vce(cluster id, nojackknife) mindices"
    if `t' == 6 local a "198|jackknife and nojackknife contradict|vce(cluster id, jackknife nojackknife)"
    if `t' == 7 local a "198|option foo not allowed|vce(cluster id, foo)"
    if `t' == 8 local a "111|not found|vce(cluster nosuch)"
    if `t' == 9 local a "100|varlist required|vce(cluster)"
    gettoken rc a : a, parse("|")
    gettoken b a : a, parse("|")
    gettoken msg a : a, parse("|")
    gettoken b opt : a, parse("|")
    cl_run "`msg'" dwlsmv `m', `opt'
    cl_ok "r(rc) == `rc' & r(found)" "9: `opt': rc `rc'"
}
foreach o in "" ", nojackknife" {
    cl_run "vce(cluster) is not available with a covariate" dwlsmv `m' (F1 F2 <- x), vce(cluster id`o')
    cl_ok "r(rc) == 198 & r(found)" "9: a covariate`o': rc 198"
}
use `two', clear
generate i2 = id
quietly replace i2 = 21 if id == 31
* the cluster is in all three groups and is counted once
generate g3 = cond(id == 42, 3, g)
generate i3 = cond(inlist(id, 31, 21), 21, id)
quietly replace i3 = 21 in 1
quietly replace g3 = 3 in 1
quietly replace i3 = 900 + mod(_n, 3) if g3 == 3 & _n > 1
cl_run "1 cluster has members in more than one group of g3, for example 21" dwlsmv (F -> y1-y5), metric(unitvariance) group(g3) invariance(configural) vce(cluster i3)
cl_ok "r(rc) == 459 & r(found)" "9: a cluster in three groups is counted once"
drop g3 i3
cl_run "1 cluster has members in more than one group of g, for example 21" dwlsmv (F -> y1-y5), metric(unitvariance) group(g) invariance(configural) vce(cluster i2)
cl_ok "r(rc) == 459 & r(found)" "9: a cluster in two groups: rc 459, counted and named"
quietly replace i2 = cond(g == 1, 1, id)
cl_run "the group g = 1 has only one cluster" dwlsmv (F -> y1-y5), metric(unitvariance) group(g) invariance(configural) vce(cluster i2)
cl_ok "r(rc) == 459 & r(found)" "9: one cluster in a group: rc 459"
use `one', clear
generate id9 = id
quietly dwlsmv `xm', metric(unitvariance)
estimates store f0
quietly dwlsmv `xm', metric(unitvariance) vce(cluster id)
estimates store f1
quietly dwlsmv `m', metric(unitvariance) vce(cluster id)
estimates store s1
quietly dwlsmv `m', metric(unitvariance) vce(cluster id9)
estimates store s9
quietly dwlsmv `m', metric(unitvariance) vce(cluster id, nojackknife)
estimates store sn
cl_run "one model was fitted with vce(cluster) and the other without" difftest s1 f0
cl_ok "r(rc) == 3498 & r(found)" "9: difftest, one model without vce()"
cl_run "the models use different cluster variables" difftest s9 f1
cl_ok "r(rc) == 3498 & r(found)" "9: difftest, two cluster variables"
cl_run "jackknife" difftest sn f1
cl_ok "r(rc) == 3498 & r(found)" "9: difftest, two methods"
quietly replace id = cond(id == 12, 55, 12) in 1
cl_run "difftest check 2" difftest s1 f1
cl_ok "r(rc) == 3498 & r(found)" "9: difftest after a cluster id changed"
use `two', clear
quietly dwlsmv (F -> y1-y5), metric(unitvariance) group(g) invariance(metric) vce(cluster id)
estimates store m2
quietly dwlsmv (F -> y1-y5), metric(unitvariance) group(g) invariance(thresholds) vce(cluster id)
estimates store t2
quietly difftest m2 t2
quietly replace id = cond(g == 1, cond(id == 31, 32, 31), cond(id == 21, 22, 21)) in 1
cl_run "difftest check 2" difftest m2 t2
cl_ok "r(rc) == 3498 & r(found)" "9: the same with groups"
* a Stage 1 refusal names keepbound only where it would help
use `one', clear
* w copies an item with three categories, q2 one with two
generate byte w  = y1
generate byte q1 = y1 > 0
generate byte q2 = q1
foreach p in "y1 w" "q1 q2" {
    capture quietly dwlsmv (F -> `p' y3 y4), keepbound metric(unitvariance)
    local r0 = _rc
    cl_run "keepbound, which is not available with vce(cluster)" dwlsmv (F -> `p' y3 y4), vce(cluster id) metric(unitvariance)
    local r1 = r(rc)
    local r2 = r(found)
    cl_run "keep_bound = 1 above is the dwlsmv option keepbound." dwlsmv (F -> `p' y3 y4) , metric(unitvariance)
    cl_ok "`r1' == r(rc) & `r1' != 0 & `r2' == r(found)" "9: `p', two copies of an item: keepbound is named when it is without vce() (named `r2', rc `r1'; keepbound alone rc `r0')"
}

* ---- 10. output ----------------------------------------------------------------------------
use `one', clear
quietly dwlsmv `m', vce(cluster id)
quietly dwlsmv, level(90)
matrix `M'  = r(table)
matrix `D1' = e(df_b)
matrix `b1' = e(b)
matrix `V1' = e(V)
local k = colnumb(`b1', "y2:F1")
local h = invttail(`D1'[1, `k'], .05) * sqrt(`V1'[`k', `k'])
foreach w in ll ul pvalue {
    local r_`w' = rownumb(`M', "`w'")
}
cl_ok "reldif(`M'[`r_ll', `k'], `b1'[1, `k'] - `h') < 1e-12 & reldif(`M'[`r_ul', `k'], `b1'[1, `k'] + `h') < 1e-12" "10: the interval uses the row's own df"
cl_ok "reldif(`M'[`r_pvalue', `k'], 2 * ttail(`D1'[1, `k'], abs(`b1'[1, `k'] / sqrt(`V1'[`k', `k'])))) < 1e-12" "10: and the p-value"
mata: st_numscalar("r1", min(st_matrix("`D1'")))
mata: st_numscalar("r2", max(st_matrix("`D1'")))
cl_ok "e(df_r) == r1 & r2 > r1 + .5" "10: e(df_r) is the smallest, and the df differ between rows"
foreach t in "(Std. err. adjusted for 16 clusters in id; effective number = 4.855)" "The effective number of clusters is computed from the cluster sizes. Standard errors:" "by the jackknife, leaving out one cluster at a time" "Warning: the effective number of clusters is below 20" "at most 15 restrictions at once" "P>|t|" {
    cl_run "`t'" dwlsmv
    cl_ok "r(rc) == 0 & r(found)" "10: printed: `t'"
}
* the line above the table: it ends at column 78, and goes over two lines when it does not fit
cl_run "Clusters: 16 in id" dwlsmv
cl_ok "r(rc) == 0 & !r(found)" "10: the clusters are not named a second time below the table"
rename id school_and_class_identifier_1234
quietly dwlsmv `m', vce(cluster school_and_class_identifier_1234)
cl_run "adjusted for 16 clusters in school_and_class_identifier_1234; effective number = 4.855)" dwlsmv
cl_ok "r(rc) == 0 & r(found)" "10: a long name: the line is complete"
cl_ends "(Std. err. adjusted for 16 clusters in school_and_class_identifier_1234;" 78
cl_ok "r(ok) == 1" "10: and its first part ends at column 78"
cl_ends "effective number = 4.855)" 78
cl_ok "r(ok) == 1" "10: the effective number stands on a line of its own, ending there too"
rename school_and_class_identifier_1234 id
* two letters outside ASCII: 78 columns but 80 bytes, so counting bytes would break the line
local nm = "gr" + uchar(246) + uchar(223) + "e_klasse"
rename id `nm'
quietly dwlsmv `m', vce(cluster `nm')
cl_ends "(Std. err. adjusted for 16 clusters in `nm'; effective number = 4.855)" 78
cl_ok "r(ok) == 1" "10: a name with letters outside ASCII: one line, ending at column 78"
rename `nm' id
quietly dwlsmv `m', vce(cluster id)
cl_ends "(Std. err. adjusted for 16 clusters in id; effective number = 4.855)" 78
cl_ok "r(ok) == 1" "10: a short name: one line, ending at column 78"
* without standard errors nothing stands above the table, so the note below names the clusters (set by hand)
estimates store cl_keep
cl_nodf
cl_run "Clusters: 16 in id; effective number 4.855, from the cluster sizes." dwlsmv
cl_ok "r(rc) == 0 & r(found)" "10: without standard errors the note names the clusters"
cl_run "Std. err. adjusted" dwlsmv
cl_ok "r(rc) == 0 & !r(found)" "10: and there is no line about standard errors"
quietly estimates restore cl_keep
estimates drop cl_keep
cl_run "uses the smallest degrees of freedom" dwlsmv, standardized
cl_ok "r(rc) == 0 & r(found)" "10: standardized says which df it uses"
quietly estat reliability
matrix `M' = r(table)
tempname f
* the interval is symmetric on the log(1 - omega) scale, with half-width t * se / (1 - omega)
local w = colnumb(`M', "omega")
scalar `f' = ln((1 - `M'[1, `w']) / (1 - `M'[1, colnumb(`M', "ul")])) * (1 - `M'[1, `w']) / `M'[1, colnumb(`M', "se")]
display as text "      the reliability interval's quantile " %9.6f `f' ", t " %9.6f invttail(e(df_r), .025)
cl_ok "reldif(`f', invttail(e(df_r), .025)) < 1e-8" "10: estat reliability uses e(df_r)"
quietly test _b[y2:F1] = 1
cl_ok "reldif(r(df_r), e(df_r)) < 1e-12" "10: test uses e(df_r)"
* rotated estimates: nu from the variance with clusters over the variance without
quietly dwlsmv (F1 F2 -> y1-y6), efa(F1 F2)
matrix `V0' = e(V)
quietly dwlsmv (F1 F2 -> y1-y6), efa(F1 F2) vce(cluster id)
matrix `V1' = e(V)
matrix `D1' = e(df_b)
mata: st_numscalar("r1", cl_rot("`V0'", "`V1'", "`D1'", "id", 1))
cl_ok "r1 < 1e-8" "10: efa(): the df of every rotated estimate follow from the two variances"
quietly dwlsmv (F1 F2 -> y1-y6), efa(F1 F2) vce(cluster id, nojackknife)
matrix `V1' = e(V)
matrix `D1' = e(df_b)
mata: st_numscalar("r1", cl_rot("`V0'", "`V1'", "`D1'", "id", 0))
cl_ok "r1 < 1e-8" "10: the same without the jackknife"
cl_run "adjusted for 16 clusters in id; effective number = 4.855)" dwlsmv, se ci
cl_ok "r(rc) == 0 & r(found)" "10: efa(): replay with se and ci"
* each displayed interval uses its own df: y1 on F1, and the factor correlation
local k = colnumb(`V1', "y1:F1")
local c = colnumb(`V1', "/cov(F1,F2)")
matrix `b1' = e(b)
foreach j in k c {
    local h = invttail(`D1'[1, ``j''], .025) * sqrt(`V1'[``j'', ``j''])
    foreach w in 7 8 {
        local s`j'`w' = stritrim("[" + strofreal(`b1'[1, ``j''] - `h', "%`w'.3f") + ", " + strofreal(`b1'[1, ``j''] + `h', "%`w'.3f") + "]")
    }
    local z`j' = stritrim("[" + strofreal(`b1'[1, ``j''] - invnormal(.975) * sqrt(`V1'[``j'', ``j'']), "%7.3f") + ",")
    cl_run "`s`j'7'" dwlsmv, ci
    cl_ok "r(found)" "10: efa(), ci: `s`j'7'"
    local nz = strpos("`s`j'7'", "`z`j''")
    cl_ok "`nz' == 0" "10: and the normal quantile would show another limit"
    set linesize 64
    cl_run "`s`j'8'" dwlsmv, ci
    cl_ok "r(found)" "10: the same in the long form"
    set linesize 120
}
* sort: the rows move, and each keeps its own df (every loading, side by side and as lists)
mata: st_numscalar("r1", dwlsmv_loadorder(st_matrix("e(Lambda_b1)")) != (1::6))
cl_ok "r1 == 1" "10: premise, sort changes the order of these loadings"
local miss 0
foreach w in 7 8 {
    if `w' == 8 set linesize 64
    forvalues i = 1/6 {
        forvalues f = 1/2 {
            local j = colnumb(`b1', "y`i':F`f'")
            local h = invttail(`D1'[1, `j'], .025) * sqrt(`V1'[`j', `j'])
            local s = stritrim("[" + strofreal(`b1'[1, `j'] - `h', "%`w'.3f") + ", " + strofreal(`b1'[1, `j'] + `h', "%`w'.3f") + "]")
            cl_run "`s'" dwlsmv, ci sort
            if !(r(rc) == 0 & r(found)) local ++miss
        }
    }
    set linesize 120
}
cl_ok "`miss' == 0" "10: efa(), ci sort: all 24 intervals use the loading's own df"
local k = colnumb(`b1', "/y1:cut1")
if missing(`k') local k = colnumb(`b1', "y1:cut1")
cl_ok "!missing(`k')" "10: premise, the first threshold is found by name"
local s = strtrim(string(`b1'[1, `k'] - invttail(`D1'[1, `k'], .025) * sqrt(`V1'[`k', `k']), "%9.0g"))
cl_run "`s'" dwlsmv, thresholds
cl_ok "r(found)" "10: efa(), thresholds: the lower limit `s' uses the row's df"
* the standardized table: e(df_r) in every row that has a standard error
quietly dwlsmv `m', vce(cluster id)
quietly dwlsmv, standardized
matrix `M' = r(table)
local r = rownumb(`M', "df")
mata: st_numscalar("r1", max(abs(select(st_matrix("`M'")[`r', .], st_matrix("`M'")[2, .] :< .) :- st_numscalar("e(df_r)"))))
cl_ok "r1 == 0" "10: standardized: every row has e(df_r)"
* e(Nresid): the denominators are those of the clustered matrix, so it moves and e(Resid) does not
local nr 0
foreach o in "" ", nojackknife" ", jackknife" {
    if "`o'" == "" quietly dwlsmv `m'
    else quietly dwlsmv `m', vce(cluster id`o')
    local ++nr
    tempname Q`nr' Z`nr'
    matrix `Q`nr'' = e(Resid)
    matrix `Z`nr'' = e(Nresid)
}
mata: st_matrix("rn", cl_nres("y1 y2 y3 y4 y5 y6", "id", st_matrix("`Q1'")[2, 1], (st_matrix("`Z1'")[2, 1], st_matrix("`Z2'")[2, 1], st_matrix("`Z3'")[2, 1])))
scalar r1 = rn[1, 1]
scalar r2 = rn[1, 2]
cl_ok "r1 < 1e-10 & r2 > 1e-3 & mreldif(`Q1', `Q2') == 0 & mreldif(`Q1', `Q3') == 0" "10: e(Nresid) divides by the matrix of the standard errors; e(Resid) is unchanged"

* ---- 11. other paths --------------------------------------------------------------------------
* every parameter's df against nu at the ratio of its variances with and without clusters
capture program drop cl_dfs
program cl_dfs
    args lbl id model
    tempname V0 V1 D1
    capture noisily quietly dwlsmv `model'
    local rc = _rc
    capture confirm matrix e(V)
    if `rc' | _rc {
        cl_ok "0" "11: `lbl': premise, the fit without vce() has e(V)"
        exit
    }
    matrix `V0' = e(V)
    foreach o in jackknife nojackknife {
        capture noisily quietly dwlsmv `model' vce(cluster `id', `o')
        local rc = _rc
        capture confirm matrix e(V)
        if `rc' | _rc {
            cl_ok "0" "11: `lbl', `o': the fit has e(V)"
            continue
        }
        matrix `V1' = e(V)
        matrix `D1' = e(df_b)
        mata: st_numscalar("r1", cl_rot("`V0'", "`V1'", "`D1'", "`id'", `=("`o'" == "jackknife")'))
        cl_ok "r1 < 1e-6" "11: `lbl', `o': df of every parameter"
    }
    capture noisily quietly dwlsmv, se ci
    if _rc == 198 capture noisily quietly dwlsmv
    cl_ok "_rc == 0" "11: `lbl': replay"
end
use `one', clear
cl_dfs "a residual covariance" id "`m', metric(unitvariance) cov(e.y1*e.y4)"
import delimited using "fixtures/data/esem_i.csv", clear varnames(1) delimiters(",")
* 1000 persons in 31 clusters of very different sizes; not a sampling design, only a grouping
quietly keep in 1/1000
generate id = floor(sqrt(_n))
cl_dfs "efa() with an outside factor it predicts" id "(F1 F2 -> y1-y6) (G -> y7-y9) (G <- F1 F2), efa(F1 F2)"
cl_dfs "a predicted block" id "(F1 F2 -> y1-y6) (G -> y7-y9) (F1 F2 <- G), efa(F1 F2)"
* the outside table: a row's own df, and the marker without one
quietly dwlsmv (F1 F2 -> y1-y6) (G -> y7-y9) (G <- F1 F2), efa(F1 F2) vce(cluster id)
matrix `b1' = e(b)
matrix `V1' = e(V)
matrix `D1' = e(df_b)
local k = colnumb(`b1', "y8:G")
local s = strtrim(string(`b1'[1, `k'] - invttail(`D1'[1, `k'], .025) * sqrt(`V1'[`k', `k']), "%9.0g"))
cl_run "`s'" dwlsmv
local k7 = colnumb(`D1', "y7:G")
cl_ok "r(found) & `k7' < . & `D1'[1, `k7'] == ." "11: efa(), the outside table: the lower limit `s' of y8:G; no df for the marker"
import delimited using "fixtures/data/esem_mb_mbi.csv", clear varnames(1) delimiters(",")
quietly keep in 1/2000
generate id = floor(sqrt(_n))
cl_dfs "two efa() blocks" id "(F1 F2 -> y1-y6) (F3 F4 -> y7-y12), efa(F1 F2) efa(F3 F4)"
import delimited using "fixtures/data/case_F.csv", clear varnames(1) delimiters(",")
generate id = floor(sqrt(_n))
cl_dfs "a second-order factor" id "(F1 -> y1 y2 y3) (F2 -> y4 y5 y6) (F3 -> y7 y8 y9) (G -> F1 F2 F3), metric(unitvariance)"
* four factors for nine items: the unrotated fit does not converge (test_rotse_post.do 6)
capture noisily quietly dwlsmv (F1 F2 F3 F4 -> y1-y9), efa(F1 F2 F3 F4) vce(cluster id)
cl_ok "_rc == 0" "11: efa() without standard errors runs"
capture confirm matrix e(V)
local v = _rc
capture confirm matrix e(df_b)
cl_ok "`v' != 0 & _rc != 0 & e(df_r) == . & e(N_clust) < ." "11: and posts no df"
cl_run "Clusters:" dwlsmv
cl_ok "r(rc) == 0 & r(found)" "11: and says how many clusters"
* a fit that does not converge, and marker recovery
import delimited using "fixtures/data/marker_trap.csv", clear varnames(1) delimiters(",")
generate id = floor(sqrt(_n))
local mI "(MathAb -> q1@1 q2@1 q3-q8) (MathAtt -> att1-att5) (MathAtt -> MathAb)"
local mT "(MathAb -> q1-q8) (MathAtt -> att1-att5) (MathAtt -> MathAb)"
capture noisily quietly dwlsmv `mI', vce(cluster id, nojackknife)
cl_ok "_rc == 0 & e(converged) == 0" "11: premise, the fit does not converge"
local nm : e(matrices)
local p1 : list posof "df_b" in nm
local p2 : list posof "V" in nm
cl_ok "`p1' == 0 & `p2' == 0 & e(df_r) == . & e(T3) == . & e(T3_unc) == . & e(p_T3_unc) == . & e(N_clust) == 22" "11: no convergence: the counts are posted, no df and no T3"
cl_run "less reliable" dwlsmv
cl_ok "r(rc) == 0 & !r(found)" "11: and nothing is said about standard errors or tests"
cl_run "Clusters: 22 in id" dwlsmv
cl_ok "r(rc) == 0 & r(found)" "11: but the clusters are"
quietly dwlsmv `mT', vce(cluster id, nojackknife)
local rec = ("`e(recovery)'" == "recovered")
cl_ok "e(converged) == 1 & `rec' == 1 & e(df_r) < . & e(T3_unc) < ." "11: marker recovery, with df and T3"
estimates store r0
scalar `T1' = e(T3)
quietly dwlsmv `mT', vce(cluster id, nojackknife) metric(unitvariance)
cl_ok "reldif(`T1', e(T3)) < 1e-5" "11: the recovered fit has the T3 of the unit-variance fit"
quietly dwlsmv (MathAb -> q1-q8 att1) (MathAtt -> att1-att5) (MathAtt -> MathAb), vce(cluster id, nojackknife)
local rec "`e(recovery)'"
estimates store r1
capture noisily quietly difftest r0 r1
cl_ok "_rc == 0" "11: difftest after marker recovery (the larger model: `rec')"
* clustered, converged, without e(V): reliability gives the value alone (the test of the handler, set by hand)
use `one', clear
capture program drop cl_nov
program cl_nov, eclass
    tempname b C
    matrix `b' = e(b)
    matrix `C' = e(codes)
    local ind "`e(indicators)'"
    ereturn post `b', obs(400)
    ereturn matrix codes = `C'
    ereturn scalar converged = 1
    ereturn local indicators "`ind'"
    ereturn local vce "cluster"
    ereturn local estat_cmd "dwlsmv_estat"
    ereturn local cmd "dwlsmv"
end
quietly dwlsmv `m', vce(cluster id)
cl_nov
cl_run "No standard errors, because the fit has none" estat reliability
cl_ok "r(rc) == 0 & r(found)" "11: estat reliability after a clustered fit without e(V)"
* string ids that a format or a macro could take for something else
generate str12 sid = "50%s{" + string(id) + "}"
quietly dwlsmv `m', vce(cluster id)
matrix `V1' = e(V)
capture noisily quietly dwlsmv `m', vce(cluster sid)
cl_ok "_rc == 0 & mreldif(`V1', e(V)) < 1e-10" "11: ids with a percent sign and braces"
quietly generate byte w3 = y3
quietly replace w3 = 1 if y3 == 0 & id != 55
cl_run "50%s{55}" dwlsmv (F1 -> y1 y2 w3) (F2 -> y4 y5 y6), vce(cluster sid)
cl_ok "r(rc) == 459 & r(found)" "11: and such an id is named as it is"
* the effective number a hair under 20 is not shown as 20 beside the warning
quietly expand 2
quietly replace id = 1 + mod(_n, 20)
quietly dwlsmv `m' in 1/799, vce(cluster id)
cl_ok "e(N_clust_eff) < 20 & e(jackknife) == 1" "11: premise, just under 20 effective clusters"
cl_run "effective number just under 20" dwlsmv
cl_ok "r(found)" "11: and the output says just under 20"
* 1,000 and more: a thousands separator in both numbers
use `one', clear
quietly expand 3
quietly replace id = _n
quietly dwlsmv `m', vce(cluster id)
cl_run "adjusted for 1,200 clusters in id; effective number = 1,200)" dwlsmv
cl_ok "r(rc) == 0 & r(found)" "11: 1,200 clusters and effective clusters"

if $CL_NF {
    display as error "test_cluster: $CL_NF failure(s)"
    exit 9
}
display as result "test_cluster: vce(cluster) leaves the estimates alone, picks its method from the sizes, keeps its deletions while they apply, refuses what it cannot do, and its output uses the right degrees of freedom"
exit 0
