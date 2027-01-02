*! Probe: can an ado program host an estat handler through e(estat_cmd), and what stays as it was?
*! Spec Module 12, "Reliability of a sum score", Checks ("First, before any of this").
*! Executed 2026-12-29 under Stata 16.1 (24 checks, 0 failed; tools/probe_estat_host_stata16.txt). Writes only to its own log and to temporary files. Needs no dwlsmv.

version 16
clear all
set more off
set linesize 120
display "PROBE stata " c(stata_version) " born " c(born_date) " procs " c(processors) " " c(os) " " c(machine_type)

global PE_F 0
global PE_N 0
capture program drop pe_ok
program pe_ok
    args cond label
    global PE_N = $PE_N + 1
    if (`cond') display "PASS  `label'"
    else {
        display "FAIL  `label'"
        global PE_F = $PE_F + 1
    }
end

* a small estimation command; host = 0 posts no handler
capture program drop pe_fit
program pe_fit, eclass
    args host
    tempname b V C
    tempvar t
    generate byte `t' = 1
    matrix `b' = (.7, .8, 1, -.5, .4)
    matrix `V' = I(5) / 100
    matrix colnames `b' = y1:F1 y2:F1 /var(F1) /y1:cut1 /y2:cut1
    matrix colnames `V' = y1:F1 y2:F1 /var(F1) /y1:cut1 /y2:cut1
    matrix rownames `V' = y1:F1 y2:F1 /var(F1) /y1:cut1 /y2:cut1
    ereturn post `b' `V', esample(`t') obs(`=_N')
    matrix `C' = (1, 2, 5 \ scalar(pe_x), 1, . \ 1, 2, 5 \ 0, 1, .)
    matrix rownames `C' = -1:y1 -1:y2 2:y1 2:y2
    matrix colnames `C' = c1 c2 c3
    ereturn matrix codes = `C'
    ereturn local indicators "y1 y2"
    if (`host') ereturn local estat_cmd "pe_estat"
    ereturn local cmd "pe_fit"
end

capture program drop pe_estat
program pe_estat, rclass
    gettoken sub rest : 0, parse(" ,")
    if ("`sub'" == "reliability") {
        syntax anything [, items(string) total reverse(string) level(cilevel)]
        tempname T
        matrix `T' = (2, .8, `level')
        matrix colnames `T' = items omega level
        matrix rownames `T' = F1
        return local got_items "`items'"
        return local got_total "`total'"
        return local got_reverse "`reverse'"
        return scalar level = `level'
        return matrix table = `T'
        exit
    }
    estat_default `0'
    return add
end

scalar pe_x = .1 + .2
set obs 40
generate y1 = mod(_n, 3)
generate y2 = mod(_n, 2)

* ---- 1. what works today, without a handler ----
pe_fit 0
foreach s in vce summarize ic nonsense {
    capture noisily estat `s'
    local rc0_`s' = _rc
    display "without handler: estat `s' rc = " _rc
    if ("`s'" == "vce" & _rc == 0) matrix V0 = r(V)
    if ("`s'" == "summarize" & _rc == 0) matrix S0 = r(stats)
}
capture noisily estat reliability
display "without handler: estat reliability rc = " _rc
pe_ok "_rc != 0" "without a handler, estat reliability is an error"

* ---- 2. with the handler ----
pe_fit 1
matrix b1 = e(b)
matrix V1 = e(V)
capture noisily estat reliability
pe_ok "_rc == 0" "estat reliability reaches the handler"
capture noisily estat reliability, items(y1 y2) total reverse(y2) level(90)
pe_ok "_rc == 0" "estat reliability with options, rc 0"
pe_ok `""`r(got_items)'" == "y1 y2""' "items() arrives"
pe_ok `""`r(got_total)'" == "total""' "total arrives"
pe_ok `""`r(got_reverse)'" == "y2""' "reverse() arrives"
capture confirm matrix r(table)
pe_ok "_rc == 0" "r(table) comes back through estat"
capture noisily assert r(level) == 90
pe_ok "_rc == 0" "r(level) comes back through estat"
capture noisily estat reliability, nosuch
display "bad option rc = " _rc
pe_ok "_rc == 198" "a bad option gives rc 198"
pe_ok "mreldif(e(b), b1) == 0 & mreldif(e(V), V1) == 0" "e(b) and e(V) unchanged"
pe_ok `""`e(cmd)'" == "pe_fit""' "e(cmd) unchanged"
foreach s in vce summarize ic nonsense {
    capture noisily estat `s'
    local rc1 = _rc
    display "with handler: estat `s' rc = `rc1'"
    if ("`s'" == "vce" & `rc1' == 0) {
        matrix V2 = r(V)
        pe_ok "mreldif(V0, V2) == 0" "estat vce: same r(V)"
    }
    if ("`s'" == "summarize" & `rc1' == 0) {
        matrix S2 = r(stats)
        pe_ok "mreldif(S0, S2) == 0" "estat summarize: same r(stats)"
    }
    pe_ok "`rc1' == `rc0_`s''" "estat `s': same rc with and without the handler"
}

* ---- 3. the name e(codes) ----
capture confirm matrix e(codes)
pe_ok "_rc == 0" "ereturn matrix accepts the name codes"
matrix C1 = e(codes)
matrix list C1
local re : roweq C1
local rn : rownames C1
display "roweq [`re'] rownames [`rn']"
pe_ok `""`re'" == "-1 -1 2 2""' "group values, a negative one included, as row equations"
pe_ok "C1[2,1] == scalar(pe_x)" "codes are kept exactly"

* ---- 4. store, restore, save, use; without the data ----
estimates store pe_a
pe_fit 0
estimates restore pe_a
capture noisily estat reliability
pe_ok "_rc == 0" "after estimates store and restore"
tempfile est
estimates save `"`est'"'
clear
ereturn clear
estimates drop _all
estimates use `"`est'"'
capture confirm matrix e(codes)
pe_ok "_rc == 0" "e(codes) survives estimates save and use"
capture noisily estat reliability, items(y1 y2)
pe_ok "_rc == 0" "after estimates use, with no data in memory"

* ---- 5. callers under other versions, abbreviation ----
version 16: capture noisily estat reliability
pe_ok "_rc == 0" "called under version 16"
capture noisily estat rel
display "estat rel rc = " _rc "  (information only)"

display "PROBE RESULT: $PE_N checks, $PE_F failed"
