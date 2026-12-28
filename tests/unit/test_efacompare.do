*! Extended 2026-12-20 (D15a, coverage of a surviving mutant): check 15, comm1 is 0 for a nose code other than 2,
*! through a stub. Passes on StataMP 18.
*! Drafted 2026-11-18 by a read-only agent; executed by the main session the same day, StataMP 18.
*! What broke on the first run: checks 7 and 12 (80 columns) failed only because the file set
*! linesize 120, so {p} paragraphs wrapped at 120; it now sets linesize 80. Nothing else changed.
*! Renamed from test_dwlsmv_nf.do with the command (dwlsmv_nf -> efacompare, owner 2026-11-18,
*! E-113); the checks are unchanged.
*!
*! efacompare (owner 2026-11-17 / 2026-11-18; E-111, review section 3; spec Module 12,
*! Surface): one row per number of factors m, each row the stored results of the standalone fit
*!     dwlsmv (F1..Fm -> items), efa(F1..Fm) [epsilon() rstarts()]
*! on the same sample. The deciding check is equality with that standalone fit, exact (== on the
*! columns that are copies, == on the two derived columns recomputed here with different code from
*! the ado's: ascending sort and a double loop, against the ado's descending sort and a diagonal
*! mask). No tolerance anywhere. Error paths assert the exact rc (198, 2000, 3498).
*!
*! Rows by status: 1 fitted; 2 the unrotated fit did not converge (rc 0, e(converged) 0): m and df
*! only, conv 0; 3 the geomin rotation did not converge from any start (rc 3498 AND the Mata external
*! dwlsmv_rotfail, owner 2026-11-18 option A): m and df only. Any other rc stops the command.
*!
*! End to end through build/ldwlsmv.mlib and src/ado, as test_efa_surface.do and test_unconv_post.do.
*! Private subprograms are reached the way test_efa_display.do reaches _dwlsmv_efaci: drop the
*! autoloaded program, `run' the file (every test below then runs that file's code).
*!
*! Checks:
*!   1  Case E (p = 6, ordinal), m = 1..3 (maxfactors(3) reaches the df = 0 row): every row against its
*!      standalone fit; r(Ev), r(N), r(p), r(maxfactors); the default range ends at m = 2; the
*!      caller's e() (a CFA fit made before) is untouched after the call
*!   2  Case G (p = 6, binary), m = 1..3: the same
*!   3  an if and an in subset on Case E: rows equal the standalone fits on the same subset; r(N)
*!   4  epsilon() and rstarts() reach every fit: rows equal the standalone fits with the same options
*!   5  the range at p = 4 (df(4,1) = 2, df(4,2) < 0): default m = 1 only; maxfactors(2) is rc 198
*!   6  Case F, N = 500 (keep in 1/500), m = 1..5: every row against its standalone fit; the m = 5
*!      row is a not-converged row (premise, asserted); df = 27 19 12 6 1; the display's notes
*!   7  Case F, N = 5000, full default run (m = 1..5), output logged: rc 0 past a failed m = 4 and
*!      m = 5; statuses 1 1 1 2 for m = 1..4, and m = 5 blank (status 2 or 3: rotation failure at 6
*!      processors, not converged at 4, measured 2026-11-18); the notes; no output line wider than
*!      80 columns; rows 1..3 against their standalone fits
*!   8  (b) Case F, N = 5000, m = 4: PRECONDITION asserted first, standalone: rc 0, e(converged) 0,
*!      e(rot)[b1,nose] 1 (unconverged), no e(V), e(T3) missing, AND e(rot)[b1,minima], e(Lambda_b1), e(Phi_b1) posted
*!      (so that a blank row proves the command blanked them). The row at m = 4 is built and checked in
*!      9 (status 2, conv 0, df 6, every other column missing)
*!   9  9a: check 7's m = 5 row against its standalone fit, at whichever status it has. Then (c) the
*!      mixed sequence through the private row program, on Case F and Case G's first 500 rows side by side: F m = 3,
*!      F m = 4, G m = 3, F m = 3. PRECONDITION asserted: standalone G m = 3 is rc 3498 and sets
*!      dwlsmv_rotfail, and the failed call leaves the F m = 4 fit in e() (the stale-result trap). The
*!      G m = 3 row is the rotation-failure row with nothing carried from F m = 4; the two F m = 3 rows
*!      are identical; the F rows equal the full run's rows of check 7. (Revised 2026-11-18, after
*!      measuring: F m = 5 was the rotation failure until a four-processor run made it non-converged. Revised again 2026-12-24, D14e, after measuring: Case E m = 3 was it until
*!      the new efa() start made it non-converged.) 9b: a whole efacompare run with a rotation failure
*!  10  the mark: dropped on entry to an estimation call (set by hand, then a converging fit), kept by
*!      a replay; NOT set by a different rc 3498 (Stage 1 refusal of a constant item); the row program
*!      at m = 2 on that constant item exits 3498 even with the mark set by hand beforehand (a mark
*!      from an earlier call is not read), and efacompare on it exits 3498 with the caller's e() restored
*!  11  error paths, exact rc: 198 (p < 4, an item named F1, a duplicated item, a string item,
*!      maxfactors() above the cap and below 1, a bad epsilon() and rstarts(), group(), standardized),
*!      2000 (empty sample), 3498 (a Stage 1 abort at m = 1 passes through)
*!  16  r(R) and r(Rstatus) (D14b, 2026-12-22): against lavaan (Case D, emptycell) and Stage 1; names, symmetry, unit
*!      diagonal; the same matrix whichever m supplies it; a repaired pair 1, pairs at the bound 2 (duplicate
*!      and reversed duplicate, keepbound); e(bound) read by stripe; internal-error guards; absent when no row
*!      converged, and taken from the first converged row (stub dwlsmv)
*!  12  the display of a default run on Case E: the two blocks, no note for rows that do not exist, the
*!      one note that applies, and width
*!
*! Mutants planned (review.md section 3 (e)); each should turn a check red, run by the main session:
*!   M1  the default range off by one (ends at the largest m with df >= 0, or one early): 1, 5, 7
*!   M2  the df cap at > 1 (m = 1 only dropped, or df = 1 rows dropped): 5, 7
*!   M3  the second- or the fourth-largest |lambda| taken instead of the third: every full row (1, 2, 6)
*!   M4  max instead of min over the factors for lam3: 1, 2, 6
*!   M5  |phi| without abs (a negative factor correlation can be the largest in absolute value): 1, 2, 6
*!   M6  the diagonal included in max |phi|: 1, 2, 6
*!   M7  minima and gap swapped: 1, 2, 6
*!   M8  the admissibility flag inverted: 1, 2, 6 (comm1 is compared on every converged row)
*!   M9  `ereturn clear' removed: may SURVIVE, since a row is decided by rc and the mark, not by e();
*!       it is defence in depth. A survivor needs a demonstrated contract violation (memory rule)
*!  M10  the caller's e() not restored (the `restore' of _estimates hold removed): 1 and 10
*!  M11  `if' not passed to the inner call: 3, and every case whose N differs
*!  M12  the not-converged row filled from e(): 7, 8
*!  M13  the rotation-failure row filled from the previous row (stale e()): 7, 9
*!  M14  any rc 3498 at m >= 2 treated as a rotation failure (the mark not read): 10 (the constant
*!       item at m = 2 must exit 3498)
*!  M15  the mark not dropped on entry (dwlsmv, or the row program): 10
*!  M16  epsilon() / rstarts() not passed on: 4
*!  M17  the non-converged row shows T3 (or any fit column): 7, 8
*!  M18  the rotation-failure row reports conv 0 instead of missing: 7, 9
*!
*! Not certified: that any column identifies the true number of factors.
*! Not measured: whether the Case F failures at N = 5000 hold at 4 processors. The suite runs at both
*! counts, and checks 8 and 9 assert the premises, so a change shows as a failure, not a skip.
*! Time: Case F at N = 5000 fits m = 4 and m = 5 in about 11 and 14 seconds each (measured, one
*! machine); the file fits each of them a handful of times only (checks 7, 8, 9).
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16
clear all
set more off
* 80, the width the display checks (7, 12) assert: {p} paragraphs wrap at the line size
set linesize 80

quietly do tools/build_mlib.do
local here `c(pwd)'
adopath ++ "`here'/build"
adopath ++ "`here'/src/ado"
mata: mata mlib index

global TNF_NF 0
* a tempfile, not a fixed name in c(tmpdir): two runs at once (mutants, parallel suites) would lock
* each other's log (r(608), seen 2026-11-18)
tempfile tnflg
global TNF_LG "`tnflg'"

* the private subprograms: drop the autoloaded command and run the file
capture program drop efacompare
capture program drop _efacompare_row
capture program drop _efacompare_show
quietly run src/ado/efacompare.ado

* independent recomputation of the two derived columns (different code from the ado's)
mata:
real scalar tnf_lam3(real matrix L)
{
    real scalar k, best
    real colvector x, v

    v = J(cols(L), 1, .)
    for (k = 1; k <= cols(L); k++) {
        x = sort(abs(L[., k]), 1)
        v[k] = x[rows(x) - 2]
    }
    best = min(v)
    return(best)
}

real scalar tnf_phimax(real matrix P)
{
    real scalar i, j, best

    if (rows(P) < 2) {
        return(.)
    }
    best = 0
    for (i = 1; i <= rows(P); i++) {
        for (j = 1; j <= cols(P); j++) {
            if (i != j) {
                best = max((best, abs(P[i, j])))
            }
        }
    }
    return(best)
}
end

capture program drop tnf_ok
program tnf_ok
    args cond label
    if !(`cond') {
        display as error "test_efacompare: `label'"
        global TNF_NF = $TNF_NF + 1
    }
end

* 1 if the mark exists
capture program drop tnf_mark
program tnf_mark, rclass
    mata: st_local("has", strofreal(findexternal("dwlsmv_rotfail") != NULL))
    return scalar has = `has'
end

* want (0/1): is the phrase in the log $TNF_LG (lines joined by one space)
capture program drop tnf_chk
program tnf_chk
    args want phrase label
    mata: st_local("got", strofreal(strpos(invtokens(cat(st_global("TNF_LG"))', " "), st_local("phrase")) > 0))
    if `got' != `want' {
        display as error "test_efacompare: `label' (phrase [`phrase'] found `got', expected `want')"
        global TNF_NF = $TNF_NF + 1
    }
end

* the longest line of the log
capture program drop tnf_width
program tnf_width, rclass
    mata: st_local("w", strofreal(max(strlen(cat(st_global("TNF_LG"))))))
    return scalar w = `w'
end

* a full row (name R) against the posted e() of the standalone fit; e() is a converged fit
capture program drop tnf_full
program tnf_full
    args R lab
    tempname E
    local m = el(`R', 1, 1)
    matrix `E' = e(Ev)
    tnf_ok "el(`R',1,2) == e(df_T3)"  "`lab': df"
    tnf_ok "el(`R',1,3) == 1"         "`lab': status"
    tnf_ok "el(`R',1,4) == e(converged)" "`lab': conv"
    tnf_ok "el(`R',1,5) == e(T3)"     "`lab': T3"
    tnf_ok "el(`R',1,6) == e(p_T3)"   "`lab': p"
    tnf_ok "el(`R',1,7) == e(rmsea_s)" "`lab': RMSEA"
    tnf_ok "el(`R',1,8) == e(cfi_s)"  "`lab': CFI"
    tnf_ok "el(`R',1,9) == e(tli_s)"  "`lab': TLI"
    * 0.10.0 (D11b): the standalone fit's minima, gap and nose read from e(rot) by column name
    scalar tnf_mn = el(e(rot), 1, colnumb(e(rot), "minima"))
    scalar tnf_gp = el(e(rot), 1, colnumb(e(rot), "gap"))
    scalar tnf_ns = el(e(rot), 1, colnumb(e(rot), "nose"))
    tnf_ok "el(`R',1,10) == scalar(tnf_mn) & scalar(tnf_mn) < ." "`lab': minima"
    tnf_ok "el(`R',1,11) == scalar(tnf_gp)" "`lab': gap"
    mata: st_numscalar("tnf_l3", tnf_lam3(st_matrix("e(Lambda_b1)"))); st_numscalar("tnf_ph", tnf_phimax(st_matrix("e(Phi_b1)")))
    tnf_ok "el(`R',1,12) == scalar(tnf_l3)" "`lab': lam3"
    tnf_ok "el(`R',1,13) == scalar(tnf_ph)" "`lab': phimax"
    * nose code 2 is inadmissible (release A's word e(rot_nose) "inadmissible")
    local c1 = (scalar(tnf_ns) == 2)
    tnf_ok "el(`R',1,14) == `c1'"     "`lab': comm1"
    tnf_ok "el(`R',1,15) == el(`E',1,`m')" "`lab': ev_m"
    tnf_ok "el(`R',1,16) == e(srmr)"  "`lab': srmr"
end

* a blank row: status st (2 not converged, 3 rotation failed); only m and df are set
capture program drop tnf_blank
program tnf_blank
    args R lab st df
    tnf_ok "el(`R',1,2) == `df'" "`lab': df"
    tnf_ok "el(`R',1,3) == `st'" "`lab': status"
    if `st' == 2 {
        tnf_ok "el(`R',1,4) == 0" "`lab': conv is 0"
    }
    else {
        tnf_ok "missing(el(`R',1,4))" "`lab': conv is missing"
    }
    forvalues c = 5/16 {
        tnf_ok "missing(el(`R',1,`c'))" "`lab': column `c' is missing"
    }
end

* two rows equal element by element (missing equals missing)
capture program drop tnf_same
program tnf_same
    args A B lab
    forvalues c = 1/16 {
        tnf_ok "el(`A',1,`c') == el(`B',1,`c')" "`lab': column `c'"
    }
end

* every m = 1..mmax of the table TAB against its standalone fit. The standalone call is classified by
* its own rc: rc 0 and converged, rc 0 and not converged, rc 3498 with the mark; any other rc fails.
* e() is cleared first, so it is read only after rc 0.
capture program drop tnf_vs
program tnf_vs
    syntax varlist [if] [in], TAB(name) MMAX(integer) LAB(string) EV(name) N(integer) [OPTS(string)]
    local p : word count `varlist'
    tempname R E1
    forvalues m = 1/`mmax' {
        local fl ""
        forvalues k = 1/`m' {
            local fl `fl' F`k'
        }
        local fl : list retokenize fl
        matrix `R' = `tab'[`m', 1..16]
        ereturn clear
        capture mata: rmexternal("dwlsmv_rotfail")
        capture quietly dwlsmv (`fl' -> `varlist') `if' `in', efa(`fl') `opts'
        local rc = _rc
        tnf_mark
        local mk = r(has)
        local dfm = `p'*(`p'-1)/2 - (`p'*`m' - `m'*(`m'-1)/2)
        tnf_ok "el(`R',1,1) == `m'" "`lab' m=`m': the m column"
        if `rc' == 0 {
            tnf_ok "e(N) == `n'" "`lab' m=`m': N"
            matrix `E1' = e(Ev)
            tnf_ok "mreldif(`E1', `ev') == 0" "`lab' m=`m': r(Ev) equals e(Ev)"
            tnf_ok "e(df_T3) == `dfm'" "`lab' m=`m': e(df_T3) is the formula"
        }
        if `rc' == 0 & e(converged) == 1 {
            tnf_full `R' "`lab' m=`m' (fitted)"
        }
        else if `rc' == 0 {
            tnf_blank `R' "`lab' m=`m' (not converged)" 2 `dfm'
        }
        else if `rc' == 3498 & `mk' {
            tnf_blank `R' "`lab' m=`m' (rotation failed)" 3 `dfm'
        }
        else {
            tnf_ok "0" "`lab' m=`m': the standalone fit has rc `rc' and no mark, which efacompare would not have shown as a row"
        }
        display as text "  `lab' m=`m': status " el(`R',1,3) " (standalone rc `rc')"
    }
end


* ---- data ----
tempname TAB EV0 B0 TAB5 EV5 R3a R3b R4 R5 RX

* ---- 1  Case E, with a caller's e() ----
import delimited using "fixtures/data/case_E.csv", clear varnames(1) delimiters(",")
quietly dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6), metric(unitvariance)
matrix `B0' = e(b)
local cmd0 `"`e(cmdline)'"'
local N0 = e(N)
quietly log using "$TNF_LG", text replace name(tnflog)
capture noisily efacompare y1-y6, maxfactors(3)
local rc = _rc
matrix `TAB' = r(table)
matrix `EV0' = r(Ev)
local NR = r(N)
local RP = r(p)
local RM = r(maxfactors)
quietly log close tnflog
tnf_ok "`rc' == 0" "1: the run is rc 0 (rc `rc')"
tnf_ok "`RP' == 6 & `RM' == 3" "1: r(p) and r(maxfactors)"
tnf_ok "rowsof(`TAB') == 3 & colsof(`TAB') == 16" "1: the table is 3 x 16"
tnf_ok "`NR' == 5000" "1: r(N)"
local same = ("`e(cmd)'" == "dwlsmv" & "`e(efa_b1)'" == "" & `"`e(cmdline)'"' == `"`cmd0'"')
tnf_ok "`same' & e(N) == `N0'" "1: the caller's e() is back"
tnf_ok "mreldif(e(b), `B0') == 0" "1: the caller's e(b) is untouched"
tnf_chk 1 "df = 0 (m = 3)" "1: the df = 0 note names m = 3"
tnf_chk 1 "The default geomin epsilon changes with m" "1: the epsilon note (m up to 3)"
tnf_vs y1-y6, tab(`TAB') mmax(3) lab("E") ev(`EV0') n(`NR')
* the default range ends at the largest m with df >= 1: df(6,2) = 4, df(6,3) = 0
quietly efacompare y1-y6
local RM = r(maxfactors)
local nrow = rowsof(r(table))
tnf_ok "`RM' == 2 & `nrow' == 2" "1: the default range is m = 1, 2"

* ---- 2  Case G (binary) ----
import delimited using "fixtures/data/case_G.csv", clear varnames(1) delimiters(",")
quietly efacompare y1-y6, maxfactors(3)
matrix `TAB' = r(table)
matrix `EV0' = r(Ev)
local NR = r(N)
tnf_vs y1-y6, tab(`TAB') mmax(3) lab("G") ev(`EV0') n(`NR')

* ---- 3  if and in on Case E ----
import delimited using "fixtures/data/case_E.csv", clear varnames(1) delimiters(",")
generate byte sub = mod(_n, 3) != 0
quietly efacompare y1-y6 if sub in 1/4000
matrix `TAB' = r(table)
matrix `EV0' = r(Ev)
local NR = r(N)
quietly count if sub in 1/4000
local cnt = r(N)
tnf_ok "`NR' == `cnt' & `NR' < 4000" "3: r(N) is the marked sample (`NR' of `cnt')"
tnf_vs y1-y6 if sub in 1/4000, tab(`TAB') mmax(2) lab("E if/in") ev(`EV0') n(`NR')

* ---- 4  epsilon() and rstarts() ----
quietly efacompare y1-y6, maxfactors(2) epsilon(1e-3) rstarts(10)
matrix `TAB' = r(table)
matrix `EV0' = r(Ev)
local NR = r(N)
tnf_vs y1-y6, tab(`TAB') mmax(2) lab("E eps/starts") ev(`EV0') n(`NR') opts(epsilon(1e-3) rstarts(10))

* ---- 5  the range at p = 4 ----
quietly efacompare y1-y4
local RM = r(maxfactors)
local nrow = rowsof(r(table))
tnf_ok "`RM' == 1 & `nrow' == 1" "5: p = 4: the default is m = 1 only"
capture efacompare y1-y4, maxfactors(2)
local rc = _rc
tnf_ok "`rc' == 198" "5: p = 4, maxfactors(2) is rc 198 (rc `rc')"

* ---- 6  Case F, N = 500 ----
import delimited using "fixtures/data/case_F.csv", clear varnames(1) delimiters(",")
keep in 1/500
quietly log using "$TNF_LG", text replace name(tnflog)
capture noisily efacompare y1-y9
local rc = _rc
matrix `TAB' = r(table)
matrix `EV0' = r(Ev)
local NR = r(N)
local RM = r(maxfactors)
quietly log close tnflog
tnf_ok "`rc' == 0" "6: the run is rc 0 (rc `rc')"
tnf_ok "`NR' == 500 & `RM' == 5" "6: r(N), r(maxfactors)"
forvalues m = 1/5 {
    local want : word `m' of 27 19 12 6 1
    tnf_ok "el(`TAB',`m',2) == `want'" "6: df at m = `m'"
}
local st5 = el(`TAB', 5, 3)
tnf_ok "`st5' == 2" "6: the premise: the unrotated fit at m = 5 does not converge on N = 500 (status `st5')"
tnf_chk 1 "Not converged (m = 5)" "6: the not-converged note"
tnf_chk 1 "Largest residuals: m = 5 left out because" "6: a not-converged row is left out of the residual block, with its footnote"
tnf_chk 0 "Rotation failed" "6: no rotation-failure note"
tnf_chk 1 "The default geomin epsilon changes with m" "6: the epsilon note"
tnf_chk 1 "Rotated quantities (minima" "6: the conditional-minimum note"
tnf_chk 0 "df = 0 (m" "6: no df = 0 note"
tnf_vs y1-y9, tab(`TAB') mmax(5) lab("F500") ev(`EV0') n(`NR')

* ---- 7  Case F, N = 5000: the full run ----
import delimited using "fixtures/data/case_F.csv", clear varnames(1) delimiters(",")
tnf_ok "_N == 5000" "7: Case F has 5000 rows"
quietly log using "$TNF_LG", text replace name(tnflog)
capture noisily efacompare y1-y9
local rc = _rc
matrix `TAB5' = r(table)
matrix `EV5' = r(Ev)
local NR = r(N)
local RP = r(p)
local RM = r(maxfactors)
quietly log close tnflog
tnf_ok "`rc' == 0" "7: the run continues past the failed rows and is rc 0 (rc `rc')"
tnf_ok "`NR' == 5000 & `RM' == 5 & `RP' == 9" "7: r(N), r(maxfactors), r(p)"
* m = 1..4 hold at 6 and at 4 processors (measured 2026-11-18). m = 5 depends on the processor
* count: at 6 the rotation fails, at 4 the unrotated fit does not converge (measured the same day,
* after the first four-processor suite run). Either is a blank row; which one it must be is
* decided against the standalone fit in check 9.
forvalues m = 1/4 {
    local want : word `m' of 1 1 1 2
    tnf_ok "el(`TAB5',`m',3) == `want'" "7: status at m = `m' (premise, measured 2026-11-18)"
}
forvalues m = 1/5 {
    local wdf : word `m' of 27 19 12 6 1
    tnf_ok "el(`TAB5',`m',2) == `wdf'" "7: df at m = `m'"
}
local st5 = el(`TAB5', 5, 3)
tnf_ok "`st5' == 2 | `st5' == 3" "7: m = 5 is a blank row, not converged or rotation failed (status `st5')"
tnf_chk 1 "Not converged (m = 4" "7: the not-converged note names m = 4"
if `st5' == 3 {
    tnf_chk 1 "Rotation failed (m = 5)" "7: the rotation-failure note names m = 5"
}
else {
    tnf_chk 0 "Rotation failed" "7: no rotation-failure note when m = 5 is not converged"
}
tnf_chk 0 "df = 0 (m" "7: no df = 0 note"
tnf_width
local W = r(w)
tnf_ok "`W' <= 80" "7: the output fits in 80 columns (longest line `W')"
* rows 1..3 against their standalone fits (cheap); rows 4 and 5 are checked in 8 and 9
tnf_vs y1-y9, tab(`TAB5') mmax(3) lab("F5000") ev(`EV5') n(`NR')

* ---- 8  (b) the real non-converged efa() path: PRECONDITION, standalone m = 4 ----
* If a later change makes this fit converge, the test FAILS here; it does not skip. The fixture
* would then have to be replaced.
ereturn clear
capture quietly dwlsmv (F1 F2 F3 F4 -> y1-y9), efa(F1 F2 F3 F4)
local rc = _rc
tnf_ok "`rc' == 0" "8: standalone m = 4 is rc 0 (rc `rc')"
tnf_ok "e(converged) == 0" "8: standalone m = 4 did not converge"
local nose = (el(e(rot), 1, colnumb(e(rot), "nose")) == 1)
tnf_ok "`nose'" "8: e(rot)[b1,nose] is 1, unconverged"
capture confirm matrix e(V)
local rcv = _rc
tnf_ok "`rcv' == 111" "8: no e(V) (rc `rcv')"
tnf_ok "missing(e(T3))" "8: e(T3) is missing"
* what the row must blank is really posted, at the last iterate
capture confirm matrix e(Lambda_b1)
local rcl = _rc
capture confirm matrix e(Phi_b1)
local rcp = _rc
scalar tnf_mn = el(e(rot), 1, colnumb(e(rot), "minima"))
tnf_ok "`rcl' == 0 & `rcp' == 0 & scalar(tnf_mn) < . & scalar(tnf_mn) >= 1" "8: e(Lambda_b1), e(Phi_b1), e(rot)[b1,minima] are posted (blanking is not vacuous)"
tnf_ok "e(df_T3) == 6" "8: df 6"

* ---- 9  (c) the mixed sequence: success, not converged, rotation failure, success ----
* Revised 2026-12-24 (D14e, chosen after measuring): Case E at m = 3 no longer fails to rotate, since
* with the new efa() start its unrotated fit is reported as not converged (check 14). Case G's first
* 500 rows at m = 3 do, at 6 and 4 processors.
* Revised 2026-11-18 after the first four-processor suite run (chosen after measuring): Case F at
* m = 5 fails to rotate at 6 processors but does not converge at 4, so it cannot carry the
* rotation failure. Case F (N = 5000) and Case G's first 500 rows (e1-e6, missing after row 500) are
* put side by side in one data set, so the sequence runs with no reload:
* F m = 3 (fitted), F m = 4 (not converged), G m = 3 (rotation failed), F m = 3 (fitted).
*
* 9a. the m = 5 row of check 7 against its standalone fit, whichever status it has
ereturn clear
capture mata: rmexternal("dwlsmv_rotfail")
capture quietly dwlsmv (F1 F2 F3 F4 F5 -> y1-y9), efa(F1 F2 F3 F4 F5)
local rc = _rc
tnf_mark
local mk = r(has)
matrix `RX' = `TAB5'[5, 1..16]
if `rc' == 0 & e(converged) == 0 {
    tnf_blank `RX' "9a: F m = 5 (standalone not converged)" 2 1
}
else if `rc' == 3498 & `mk' {
    tnf_blank `RX' "9a: F m = 5 (standalone rotation failed)" 3 1
}
else {
    tnf_ok "0" "9a: F m = 5 standalone rc `rc', mark `mk': not a state check 7 allows"
}
display as text "  9a: F m = 5 standalone rc `rc', converged " e(converged) ", mark `mk'"

* the two cases side by side
tempfile fe
preserve
import delimited using "fixtures/data/case_G.csv", clear varnames(1) delimiters(",")
quietly keep in 1/500
rename (y1 y2 y3 y4 y5 y6) (e1 e2 e3 e4 e5 e6)
quietly save `fe'
restore
quietly merge 1:1 _n using `fe', nogenerate
tnf_ok "_N == 5000" "9: Case F and Case G side by side, 5000 rows"
quietly count if !missing(e1, e2, e3, e4, e5, e6)
tnf_ok "r(N) == 500" "9: 500 of them with Case G's items"

* PRECONDITION: standalone G m = 3 is rc 3498 and sets the mark, and the failed call leaves the
* previous fit (F m = 4) in e(): the stale-result trap. No ereturn clear here, on purpose.
capture quietly dwlsmv (F1 F2 F3 F4 -> y1-y9), efa(F1 F2 F3 F4)
capture quietly dwlsmv (F1 F2 F3 -> e1-e6), efa(F1 F2 F3)
local rc = _rc
tnf_mark
local mk = r(has)
tnf_ok "`rc' == 3498" "9: standalone G m = 3 is rc 3498 (rc `rc')"
tnf_ok "`mk' == 1" "9: the failed rotation sets dwlsmv_rotfail"
local stale = ("`e(efa_b1)'" == "F1 F2 F3 F4")
tnf_ok "`stale' & e(df_T3) == 6" "9: the failed call leaves the F m = 4 fit in e()"

_efacompare_row y1-y9 if 1, m(3) matname(`R3a')
_efacompare_row y1-y9 if 1, m(4) matname(`R4')
_efacompare_row e1-e6 if 1, m(3) matname(`R5')
_efacompare_row y1-y9 if 1, m(3) matname(`R3b')
tnf_blank `R4' "9: the F m = 4 row" 2 6
tnf_blank `R5' "9: the G m = 3 row (nothing carried from F m = 4)" 3 0
tnf_same `R3a' `R3b' "9: the two F m = 3 rows"
tnf_ok "el(`R3a',1,3) == 1" "9: the F m = 3 row is a fitted row"
* each F row equals the full run's row of check 7 (rows 1..3 equal their standalone fits there)
matrix `RX' = `TAB5'[3, 1..16]
tnf_same `R3a' `RX' "9: F m = 3 against the full run"
matrix `RX' = `TAB5'[4, 1..16]
tnf_same `R4' `RX' "9: F m = 4 against the full run"

* 9b. a whole run with a rotation failure: the other rows are shown, and the notes name the right cause
quietly log using "$TNF_LG", text replace name(tnflog)
capture noisily efacompare e1-e6, maxfactors(3)
local rc = _rc
matrix `TAB' = r(table)
quietly log close tnflog
tnf_ok "`rc' == 0 & el(`TAB',1,3) == 1 & el(`TAB',2,3) == 1 & el(`TAB',3,3) == 3" "9b: statuses 1 1 3 (rc `rc')"
tnf_chk 1 "Rotation failed (m = 3)" "9b: the rotation-failure note names m = 3"
* the labels in the table: "did not converge" in a footnote contains "not conv", so m and df go with them (D15c)
tnf_chk 1 "3     0  rot fail" "9b: the label of the m = 3 row"
tnf_chk 1 "Largest residuals: m = 3 left out because" "9b: the residual footnote"
tnf_chk 0 "No start (m" "9b: no note on starting values"
tnf_chk 0 "usable start" "9b: nor a mention of a start in the residual footnote"

* ---- 10  the mark ----
import delimited using "fixtures/data/case_E.csv", clear varnames(1) delimiters(",")
* dropped on entry to an estimation call
mata: dwlsmv_rotfail = 1
quietly dwlsmv (F1 F2 -> y1-y6), efa(F1 F2)
tnf_mark
tnf_ok "r(has) == 0" "10: an estimation call drops a mark left by an earlier call"
* kept by a replay
mata: dwlsmv_rotfail = 1
quietly dwlsmv
tnf_mark
tnf_ok "r(has) == 1" "10: a replay leaves the mark alone"
capture mata: rmexternal("dwlsmv_rotfail")
* a different rc 3498 (Stage 1: a constant item) does not set the mark
generate byte cst = 1
capture quietly dwlsmv (F1 F2 -> y1 y2 y3 y4 y5 cst), efa(F1 F2)
local rc = _rc
tnf_mark
tnf_ok "`rc' == 3498" "10: a constant item is a Stage 1 refusal, rc 3498 (rc `rc')"
tnf_ok "r(has) == 0" "10: that rc 3498 does not set the mark"
* the row program at m = 2 does not read a mark left by an earlier call
mata: dwlsmv_rotfail = 1
capture quietly _efacompare_row y1 y2 y3 y4 y5 cst if 1, m(2) matname(`RX')
local rc = _rc
tnf_ok "`rc' == 3498" "10: the row program exits 3498 on a non-rotation rc 3498 (rc `rc')"
* efacompare on it: m = 1 stops with the rc, and the caller's e() is back
quietly dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6), metric(unitvariance)
matrix `B0' = e(b)
local cmd0 `"`e(cmdline)'"'
capture efacompare y1 y2 y3 y4 y5 cst
local rc = _rc
tnf_ok "`rc' == 3498" "10: efacompare passes a Stage 1 rc 3498 at m = 1 through (rc `rc')"
local same = ("`e(cmd)'" == "dwlsmv" & "`e(efa_b1)'" == "" & `"`e(cmdline)'"' == `"`cmd0'"')
tnf_ok "`same'" "10: the caller's e() is restored after the error exit"
tnf_ok "mreldif(e(b), `B0') == 0" "10: the caller's e(b) is untouched after the error exit"

* ---- 11  error paths, exact rc ----
capture efacompare y1 y2 y3
local rc = _rc
tnf_ok "`rc' == 198" "11: p = 3 is rc 198 (rc `rc')"
generate F1 = y1
capture efacompare F1 y2 y3 y4 y5
local rc = _rc
tnf_ok "`rc' == 198" "11: an item named F1 is rc 198 (rc `rc')"
drop F1
capture efacompare y1 y2 y3 y4 y5 y1
local rc = _rc
tnf_ok "`rc' == 198" "11: a duplicated item is rc 198 (rc `rc')"
generate str1 s = "a"
capture efacompare y1 y2 y3 y4 y5 s
local rc = _rc
tnf_ok "`rc' == 198" "11: a string item is rc 198 (rc `rc')"
drop s
capture efacompare y1-y6, maxfactors(4)
local rc = _rc
tnf_ok "`rc' == 198" "11: maxfactors(4) above the cap of 3 is rc 198 (rc `rc')"
capture efacompare y1-y6, maxfactors(0)
local rc = _rc
tnf_ok "`rc' == 198" "11: maxfactors(0) is rc 198 (rc `rc')"
capture efacompare y1-y6, epsilon(0)
local rc = _rc
tnf_ok "`rc' == 198" "11: epsilon(0) is rc 198 (rc `rc')"
capture efacompare y1-y6, epsilon(abc)
local rc = _rc
tnf_ok "`rc' == 198" "11: epsilon(abc) is rc 198 (rc `rc')"
capture efacompare y1-y6, rstarts(0)
local rc = _rc
tnf_ok "`rc' == 198" "11: rstarts(0) is rc 198 (rc `rc')"
capture efacompare y1-y6, rstarts(2.5)
local rc = _rc
tnf_ok "`rc' == 198" "11: rstarts(2.5) is rc 198 (rc `rc')"
generate byte g = 1 + (mod(_n, 2) == 0)
capture efacompare y1-y6, group(g)
local rc = _rc
tnf_ok "`rc' == 198" "11: group() is not an option, rc 198 (rc `rc')"
capture efacompare y1-y6, standardized
local rc = _rc
tnf_ok "`rc' == 198" "11: standardized is not an option, rc 198 (rc `rc')"
capture efacompare y1-y6 if y1 > 100
local rc = _rc
tnf_ok "`rc' == 2000" "11: an empty sample is rc 2000 (rc `rc')"

* ---- 12  the display of a default run on Case E ----
quietly log using "$TNF_LG", text replace name(tnflog)
capture noisily efacompare y1-y6
local rc = _rc
matrix `TAB' = r(table)
quietly log close tnflog
tnf_ok "`rc' == 0 & el(`TAB',1,3) == 1 & el(`TAB',2,3) == 1" "12: Case E m = 1, 2 are fitted rows (premise)"
tnf_chk 1 "Exploratory factor analysis by number of factors" "12: the title"
tnf_chk 1 "RMSEA" "12: block 1 header"
tnf_chk 1 "minima" "12: block 2 header"
tnf_chk 1 "Rotated quantities (minima" "12: the conditional-minimum note"
tnf_chk 0 "Not converged" "12: no not-converged note"
tnf_chk 0 "Rotation failed" "12: no rotation-failure note"
tnf_chk 0 "df = 0 (m" "12: no df = 0 note"
tnf_chk 0 "The default geomin epsilon changes with m" "12: no epsilon note (m up to 2)"
tnf_width
local W = r(w)
tnf_ok "`W' <= 80" "12: the output fits in 80 columns (longest line `W')"
* with epsilon() given the epsilon note goes
quietly log using "$TNF_LG", text replace name(tnflog)
capture noisily efacompare y1-y6, maxfactors(3) epsilon(1e-3)
quietly log close tnflog
tnf_chk 0 "The default geomin epsilon changes with m" "12: no epsilon note when epsilon() is given"

* ---- 13  a negative factor correlation (added by the main session 2026-11-18) ----
* Mutant M5 (|phi| without abs) survived checks 1-12: every fixture's factor correlation is
* positive. Case E with y4-y6 reverse-coded has phi_12 < 0 (asserted as the premise), so phimax
* must be its absolute value.
import delimited using "fixtures/data/case_E.csv", clear varnames(1) delimiters(",")
foreach v of varlist y4 y5 y6 {
    quietly summarize `v'
    quietly replace `v' = r(max) + r(min) - `v'
}
ereturn clear
capture quietly dwlsmv (F1 F2 -> y1-y6), efa(F1 F2)
local rc = _rc
* phi_12 is compared exactly, so it is kept in a scalar: a local stores rounded decimal text and can
* change the last bit (it did on StataMP 16.1, 2026-12-26).
tempname PH21
scalar `PH21' = .
if `rc' == 0 scalar `PH21' = el(e(Phi_b1), 2, 1)
local ph21 = `PH21'
tnf_ok "`rc' == 0 & e(converged) == 1 & `ph21' < 0" "13: premise: Case E reversed, m = 2 converges with phi_12 < 0 (`ph21')"
quietly efacompare y1-y6
matrix `TAB' = r(table)
matrix `EV0' = r(Ev)
local NR = r(N)
tnf_ok "el(`TAB',2,13) == abs(scalar(`PH21')) & el(`TAB',2,13) > 0" "13: phimax is |phi_12|"
tnf_vs y1-y6, tab(`TAB') mmax(2) lab("E reversed") ev(`EV0') n(`NR')

* ---- 14  residual diagnostics: SRMR column and the largest-residuals block (main session 2026-11-22) ----
* The top 3 lines of each m are rebuilt from the standalone fit's e(Resid), e(Nresid) with
* dwlsmv_resid_rank() (tested against lavaan in test_resid_diag.do) and looked for, formatted as
* the display formats them, in the log.
import delimited using "fixtures/data/case_E.csv", clear varnames(1) delimiters(",")
quietly log using "$TNF_LG", text replace name(tnflog)
capture noisily efacompare y1-y6, maxfactors(3)
local rc = _rc
matrix `TAB' = r(table)
quietly log close tnflog
* 0.10.0 (D14e): not converged; until then its rotation failed (that row is 9b's now)
tnf_ok "`rc' == 0 & el(`TAB',3,2) == 0 & el(`TAB',3,3) == 2" "14: premise: Case E m = 3 has df = 0 and is reported as not converged"
tnf_chk 1 "3     0  not conv" "14: the label of the m = 3 row (D15c)"
tnf_chk 1 "SRMR" "14: SRMR column header"
tnf_chk 1 "Largest residuals (ranked by absolute normalized residual)" "14: block 3 title"
tnf_chk 1 "norm.res." "14: block 3 header"
tnf_chk 1 "Largest residuals: m = 3 left out because" "14: the row not converged is left out, with its footnote"
tnf_chk 0 "Largest residuals at df = 0" "14: no df = 0 residual note when no df = 0 row is fitted"
tnf_chk 0 "Not ranked:" "14: no excluded-pair footnote on Case E"
* a fitted df = 0 row is not reachable from data here: at p = 6, m = 3 dwlsmv refuses the fit as
* not identified (rank(Delta) 32 of 33, measured 2026-11-22 on Case G and simulated data), so the
* display of one is checked below on a hand-built table (posting at df = 0 is test_resid_post.do
* part 3)
tnf_ok "missing(el(`TAB',3,16))" "14: srmr is missing on the row not converged"
tnf_width
local W = r(w)
tnf_ok "`W' <= 80" "14: the output fits in 80 columns (longest line `W')"
forvalues m = 1/2 {
    local fl ""
    forvalues k = 1/`m' {
        local fl `fl' F`k'
    }
    quietly dwlsmv (`fl' -> y1-y6), efa(`fl')
    tnf_ok "el(`TAB',`m',16) == e(srmr)" "14: m = `m': r(table) srmr is the standalone e(srmr)"
    tnf_ok "round(el(`TAB',`m',7), .001) != round(el(`TAB',`m',16), .001) & round(el(`TAB',`m',9), .001) != round(el(`TAB',`m',16), .001)" "14: m = `m': premise, RMSEA, TLI and SRMR differ at 3 decimals"
    local seg : display %7.3f el(`TAB',`m',9) "  " %7.3f el(`TAB',`m',16)
    tnf_chk 1 "`seg'" "14: m = `m': TLI then SRMR as printed in the Fit block"
    mata: tnfR = dwlsmv_resid_rank(st_matrix("e(Nresid)"), 3); tnfE = st_matrix("e(Resid)"); tnfZ = st_matrix("e(Nresid)")
    forvalues q = 1/3 {
        mata: tnfi = tnfR[`q', 1]; tnfj = tnfR[`q', 2]; st_local("pr", "y" + strofreal(tnfi) + "-y" + strofreal(tnfj)); st_local("ev", strofreal(tnfE[tnfj, tnfi])); st_local("zv", strofreal(tnfZ[tnfj, tnfi]))
        local es = cond(`ev' >= 0, "+", "-") + strofreal(abs(`ev'), "%5.3f")
        local line : display %3.0f `m' "  " %4.0f `q' "   " %-21s "`pr'" "  " %9s "`es'" "   " %9.2f `zv'
        tnf_chk 1 "`line'" "14: m = `m' rank `q' line"
    }
}
capture mata: mata drop tnfR tnfE tnfZ tnfi tnfj

* a fitted df = 0 row, hand-built (owner 2026-11-22: df = 0 rows stay in the table, with a note).
* The display is called directly; the values are arbitrary, only status, df and m matter.
tempname HT HR
matrix `HT' = (1, 9, 1, 1, 30, .2, .02, .99, .98, 1, ., ., ., 0, 1.5, .03) \ ///
              (2, 4, 1, 1, 10, .1, .01, .99, .99, 1, ., .3, .2, 0, .9, .02) \ ///
              (3, 0, 1, 1, 0, ., ., ., ., 1, ., .3, .2, 0, .5, .004)
matrix `HR' = (2, 1, 1, 2, .031, 2.5) \ (3, 1, 3, 5, -.012, -1.25)
quietly log using "$TNF_LG", text replace name(tnflog)
_efacompare_show, matname(`HT') n(500) p(6) items(y1 y2 y3 y4 y5 y6) mmax(3) epsgiven(0) resname(`HR') excl("")
quietly log close tnflog
local line : display %3.0f 3 "  " %4.0f 1 "   " %-21s "y3-y5" "  " %9s "-0.012" "   " %9.2f -1.25
tnf_chk 1 "`line'" "14: a fitted df = 0 row is ranked in the table"
tnf_chk 1 "Largest residuals at df = 0 (m = 3)" "14: the df = 0 residual note names m = 3"
tnf_chk 0 "left out because" "14: no left-out note when every row is fitted"
* the same table with m = 3 rotation failed: left out, and no df = 0 residual note
matrix `HT'[3, 3] = 3
matrix `HR' = `HR'[1, 1...]
quietly log using "$TNF_LG", text replace name(tnflog)
_efacompare_show, matname(`HT') n(500) p(6) items(y1 y2 y3 y4 y5 y6) mmax(3) epsgiven(0) resname(`HR') excl("")
quietly log close tnflog
tnf_chk 1 "Largest residuals: m = 3 left out because" "14: a rotation-failed df = 0 row is left out"
tnf_chk 0 "Largest residuals at df = 0" "14: no df = 0 residual note for a row not fitted"

* a fitted df = 0 row through the row program (review mutant, 2026-11-22): p = 3, m = 1 has
* df = 0; efacompare itself refuses p < 4, and p = 6, m = 3 is refused as not identified, so this
* is the one df = 0 fitted row reachable from committed data
tempname RW0 TP0
capture noisily _efacompare_row y1 y2 y3, m(1) matname(`RW0') topname(`TP0')
local rc0 = _rc
tnf_ok "`rc0' == 0" "14: df = 0 row: the row program runs on y1-y3, m = 1 (rc `rc0')"
if `rc0' == 0 {
    tnf_ok "el(`RW0',1,2) == 0 & el(`RW0',1,3) == 1" "14: df = 0 row: premise, df 0 and status fitted"
    tnf_ok "el(`RW0',1,16) == e(srmr)" "14: df = 0 row: srmr is the posted e(srmr)"
    capture confirm matrix `TP0'
    tnf_ok "!_rc" "14: df = 0 row: the largest residuals are returned (topname matrix exists)"
    capture confirm matrix `TP0'
    if !_rc tnf_ok "colsof(`TP0') == 6 & rowsof(`TP0') == 3" "14: df = 0 row: 3 x 6 (p = 3 has 3 pairs)"
}

* an excluded (repaired) pair: emptycell y1-y2
import delimited using "fixtures/data/emptycell.csv", clear varnames(1) delimiters(",")
quietly log using "$TNF_LG", text replace name(tnflog)
capture noisily efacompare y1-y4, maxfactors(1)
local rc = _rc
quietly log close tnflog
tnf_ok "`rc' == 0" "14: emptycell m = 1 runs (rc `rc')"
tnf_chk 1 "Not ranked: y1-y2 (one-empty-cell repair" "14: the repaired pair is named in a footnote"
tnf_chk 0 "y1-y2      " "14: the repaired pair is not a ranked line"

* ---- 15  comm1 is the inadmissibility flag, not any reason for withheld standard errors (D15a review) ----
* a stub of dwlsmv_m11_efa_se_mb() returns status 6 (chart), so every fitted row has nose 6 and no e(V), on an
* admissible fit (check 1 has comm1 0 on the same rows)
import delimited using "fixtures/data/case_E.csv", clear varnames(1) delimiters(",")
capture mata: mata drop dwlsmv_m11_efa_se_mb()
mata:
real scalar dwlsmv_m11_efa_se_mb(string scalar bn, string scalar vn, string scalar canon, string scalar rbn,
                                 string scalar lamstem, string scalar phistem, string scalar vrn,
                                 string scalar blocks, string scalar infon)
{
    st_local("rot_se_status", "6")
    st_local("rot_cond", ".")
    return(1)
}
end
capture quietly dwlsmv (F1 F2 -> y1-y6), efa(F1 F2)
local rc = _rc
local n15 = .
capture local n15 = el(e(rot), 1, colnumb(e(rot), "nose"))
tnf_ok "`rc' == 0 & `n15' == 6" "15: the premise: the standalone fit posts nose 6 (rc `rc')"
capture quietly efacompare y1-y6, maxfactors(2)
local rc = _rc
tempname T15
matrix `T15' = r(table)
tnf_ok "`rc' == 0 & rowsof(`T15') == 2" "15: efacompare runs with two rows (rc `rc')"
tnf_ok "el(`T15',1,14) == 0 & el(`T15',2,14) == 0" "15: comm1 is 0 on admissible rows whose nose is 6"
capture mata: mata drop dwlsmv_m11_efa_se_mb()
mata: mata mlib index

* a fitted row with no rankable pair (review mutant, 2026-11-22): hand-built e(), every
* off-diagonal Nresid missing; no top matrix is written and every pair is named
capture program drop tnf_top0
program tnf_top0, eclass
    tempname b R Z
    matrix `b' = (0)
    matrix colnames `b' = x
    ereturn post `b'
    matrix `R' = (0, .1, .2 \ .1, 0, .3 \ .2, .3, 0)
    matrix `Z' = J(3, 3, .)
    ereturn matrix Resid = `R'
    ereturn matrix Nresid = `Z'
    ereturn local indicators "y1 y2 y3"
    local efc_excl "stale"
    capture matrix drop tnf_top0m
    capture noisily mata: dwlsmv_efacompare_top(1, "tnf_top0m")
    local rcm = _rc
    capture confirm matrix tnf_top0m
    local made = !_rc
    capture matrix drop tnf_top0m
    c_local rcm "`rcm'"
    c_local made "`made'"
    c_local ex "`efc_excl'"
end
tnf_top0
local exok = ("`ex'" == "y1-y2 y1-y3 y2-y3")
tnf_ok "`rcm' == 0" "14: no rankable pair: dwlsmv_efacompare_top runs (rc `rcm')"
tnf_ok "`made' == 0" "14: no rankable pair: no top matrix is created"
tnf_ok "`exok'" "14: no rankable pair: efc_excl lists every pair, in item order (got [`ex'])"

* ---- 16  r(R) and r(Rstatus): the polychoric matrix (D14b, 2026-12-22) ----
* References independent of dwlsmv_efacompare_r(): lavaan's polychorics (committed fixtures; spec 7.2, rho tier, 1e-8
* abs and rel), and Stage 1's own rho from dwls_sample_stats(). The second is an identity up to the rounding
* of Lambda Phi Lambda' + (r - rho): a few dozen terms of size at most 1, so 1e-14 (45 eps) bounds it.
mata:
// the polychoric matrix from Stage 1, items in the order of vars
real matrix tnf_s1R(string scalar vars, real scalar kb)
{
    struct dwlsmv_stage1 scalar st
    real matrix Y, R
    real colvector K
    real scalar k, P, i, j, v

    Y = st_data(., tokens(vars))
    K = J(cols(Y), 1, .)
    for (v = 1; v <= cols(Y); v++) {
        K[v] = rows(uniqrows(Y[., v]))
    }
    st = dwls_sample_stats(Y, K, kb)
    P  = st.map.P
    R  = I(cols(Y))
    for (k = 1; k <= P; k++) {
        i = st.map.var_i[st.map.T + k]
        j = st.map.var_j[st.map.T + k]
        R[i, j] = st.s[st.map.T + k]
        R[j, i] = R[i, j]
    }
    return(R)
}

// largest |a - b|, missing if the shapes differ or any element is missing
real scalar tnf_gap(real matrix A, real matrix B)
{
    if (rows(A) != rows(B) | cols(A) != cols(B)) {
        return(.)
    }
    if (missing(A) + missing(B) > 0) {
        return(.)
    }
    return(max(abs(A - B)))
}

// the same in units of 1e-8 abs plus 1e-8 rel
real scalar tnf_ratio(real matrix A, real matrix B)
{
    if (rows(A) != rows(B) | cols(A) != cols(B)) {
        return(.)
    }
    if (missing(A) + missing(B) > 0) {
        return(.)
    }
    return(max(abs(A - B) :/ (1e-8 :+ 1e-8 :* abs(B))))
}
end

* shape, names, exact symmetry and exact unit diagonal of R and S (matrix names), items the names
capture program drop tnf_Rform
program tnf_Rform
    args R S items lab
    local p : word count `items'
    foreach M in `R' `S' {
        tnf_ok "rowsof(`M') == `p' & colsof(`M') == `p'" "`lab': `p' x `p'"
        local rn : rownames `M'
        local cn : colnames `M'
        local ok = ("`rn'" == "`items'" & "`cn'" == "`items'")
        tnf_ok "`ok'" "`lab': row and column names are the items"
        mata: st_local("sy", strofreal(st_matrix("`M'") == st_matrix("`M'")'))
        tnf_ok "`sy'" "`lab': exactly symmetric"
    }
    mata: st_local("d1", strofreal(diagonal(st_matrix("`R'")) == J(`p', 1, 1)))
    mata: st_local("d0", strofreal(diagonal(st_matrix("`S'")) == J(`p', 1, 0)))
    tnf_ok "`d1'" "`lab': the diagonal of R is exactly 1"
    tnf_ok "`d0'" "`lab': the diagonal of Rstatus is 0"
end

* is each of r(R), r(Rstatus), r(Ev) in r() after a run: c_locals hasR hasS hasEv (1 present), from the list
* of names, since reading an absent matrix gives a missing one with rc 0
capture program drop tnf_has
program tnf_has
    local ms : r(matrices)
    foreach q in R Rstatus Ev {
        local h`q' : list q in ms
    }
    c_local hasR `hR'
    c_local hasS `hRstatus'
    c_local hasEv `hEv'
end

tempname R1 S1 Q1 Q2 LV
* 16a. Case E: Stage 1, names, no special pair. lavaan's matrix is printed, not asserted: on Case E lavaan's own rho-hat
* misses the 1e-8 tier (its optimizer stops short; test_gamma.do 5d, test_resid_diag.do part B). It is asserted on
* Case D (16a2) and emptycell (16c)
import delimited using "fixtures/expected/lavaan_case_E_sampstat.csv", clear varnames(1) delimiters(",") stringcols(_all)
tnf_ok "_N == 6" "16a: the lavaan fixture has 6 rows"
mata: st_matrix("`LV'", strtoreal(st_sdata(., ("y1", "y2", "y3", "y4", "y5", "y6"))))
import delimited using "fixtures/data/case_E.csv", clear varnames(1) delimiters(",")
quietly efacompare y1-y6
tnf_has
tnf_ok "`hasR' & `hasS' & `hasEv'" "16a: r(R), r(Rstatus) and r(Ev) are returned"
matrix `R1' = r(R)
matrix `S1' = r(Rstatus)
matrix `EV0' = r(Ev)
tnf_Rform `R1' `S1' "y1 y2 y3 y4 y5 y6" "16a"
mata: st_numscalar("tnf_g", tnf_ratio(st_matrix("`R1'"), st_matrix("`LV'")))
mata: st_numscalar("tnf_h", tnf_gap(st_matrix("`R1'"), tnf_s1R("y1 y2 y3 y4 y5 y6", 0)))
tnf_ok "scalar(tnf_h) <= 1e-14" "16a: r(R) is Stage 1's rho (gap `=scalar(tnf_h)')"
display as text "  16a: lavaan ratio " scalar(tnf_g) " (1e-8 abs and rel; printed, not asserted), Stage 1 gap " scalar(tnf_h)
mata: st_local("z", strofreal(st_matrix("`S1'") == J(6, 6, 0)))
tnf_ok "`z'" "16a: every status is 0"
* another item order: values follow the names
quietly efacompare y4 y1 y6 y2 y5 y3, maxfactors(1)
matrix `Q1' = r(R)
matrix `Q2' = r(Rstatus)
tnf_Rform `Q1' `Q2' "y4 y1 y6 y2 y5 y3" "16a reordered"
* 1e-10: each pair is estimated afresh with its two items exchanged, to a root certified far below that
mata: tnfM = st_matrix("`R1'"); tnfo = (4, 1, 6, 2, 5, 3); tnfM = tnfM[tnfo, tnfo]; st_numscalar("tnf_h", tnf_gap(st_matrix("`Q1'"), tnfM))
mata: mata drop tnfo tnfM
tnf_ok "scalar(tnf_h) <= 1e-10" "16a: with the items reordered r(R) follows the names (gap `=scalar(tnf_h)')"
display as text "  16a: reordered gap " scalar(tnf_h)

* 16a2. Case D against lavaan, asserted
import delimited using "fixtures/expected/lavaan_case_D_sampstat.csv", clear varnames(1) delimiters(",") stringcols(_all)
quietly ds label, not
local dit `r(varlist)'
local dp : word count `dit'
tnf_ok "_N == `dp' & `dp' >= 4" "16a2: the Case D fixture is square, at least 4 items"
mata: st_matrix("`LV'", strtoreal(st_sdata(., tokens("`dit'"))))
import delimited using "fixtures/data/case_D.csv", clear varnames(1) delimiters(",")
quietly efacompare `dit', maxfactors(1)
tnf_has
tnf_ok "`hasR' & `hasS'" "16a2: r(R) and r(Rstatus) are returned"
matrix `Q1' = r(R)
matrix `Q2' = r(Rstatus)
tnf_Rform `Q1' `Q2' "`dit'" "16a2"
mata: st_numscalar("tnf_g", tnf_ratio(st_matrix("`Q1'"), st_matrix("`LV'")))
tnf_ok "scalar(tnf_g) <= 1" "16a2: r(R) is lavaan's polychoric matrix at 1e-8 abs and rel (ratio `=scalar(tnf_g)')"
display as text "  16a2: Case D lavaan ratio " scalar(tnf_g)
import delimited using "fixtures/data/case_E.csv", clear varnames(1) delimiters(",")

* 16b. the same matrix whichever m supplies it, and r(R) is the first converged row's
forvalues m = 1/2 {
    capture matrix drop tnf_R`m'
    capture matrix drop tnf_S`m'
    _efacompare_row y1-y6 if 1, m(`m') matname(`RX') rname(tnf_R`m') rsname(tnf_S`m')
    tnf_ok "el(`RX',1,3) == 1" "16b: premise, m = `m' is a fitted row"
}
mata: st_numscalar("tnf_h", tnf_gap(st_matrix("tnf_R1"), st_matrix("tnf_R2"))); st_local("z", strofreal(st_matrix("tnf_R1") == st_matrix("`R1'"))); st_local("zs", strofreal(st_matrix("tnf_S1") == st_matrix("tnf_S2")))
tnf_ok "scalar(tnf_h) <= 1e-14" "16b: m = 1 and m = 2 give the same matrix (gap `=scalar(tnf_h)')"
tnf_ok "`z' & `zs'" "16b: r(R) is the m = 1 row's matrix exactly; the statuses agree"
matrix drop tnf_R1 tnf_R2 tnf_S1 tnf_S2

* 16c. a repaired pair: emptycell y1-y2, against lavaan's repaired rho
import delimited using "fixtures/expected/lavaan_emptycell_sampstat.csv", clear varnames(1) delimiters(",") stringcols(_all)
matrix `LV' = I(4)
forvalues i = 1/3 {
    forvalues j = `=`i' + 1'/4 {
        quietly levelsof value if label == "y`i'~~y`j'", local(v) clean
        matrix `LV'[`i', `j'] = real("`v'")
        matrix `LV'[`j', `i'] = real("`v'")
    }
}
import delimited using "fixtures/data/emptycell.csv", clear varnames(1) delimiters(",")
quietly efacompare y1-y4
tnf_has
tnf_ok "`hasR' & `hasS'" "16c: r(R) and r(Rstatus) are returned"
matrix `R1' = r(R)
matrix `S1' = r(Rstatus)
tnf_Rform `R1' `S1' "y1 y2 y3 y4" "16c"
mata: st_numscalar("tnf_g", tnf_ratio(st_matrix("`R1'"), st_matrix("`LV'")))
tnf_ok "scalar(tnf_g) <= 1" "16c: r(R) is lavaan's, the repaired pair included (ratio `=scalar(tnf_g)')"
mata: st_local("z", strofreal(st_matrix("`S1'") == (0, 1, 0, 0 \ 1, 0, 0, 0 \ 0, 0, 0, 0 \ 0, 0, 0, 0)))
tnf_ok "`z'" "16c: status 1 at y1, y2 and 0 elsewhere"

* 16d. repaired and at-bound pairs in one run: emptycell's y1, y2 (as b1, b2; repaired) beside Case E items with y1d a copy of
* y1 and y4r the reverse of y4 (at the bound; three categories, since a binary duplicate has two empty cells and
* is refused even under keepbound)
tempfile fb
keep y1 y2
rename (y1 y2) (b1 b2)
quietly save `fb'
import delimited using "fixtures/data/case_E.csv", clear varnames(1) delimiters(",")
quietly merge 1:1 _n using `fb', keep(match) nogenerate
generate byte y1d = y1
generate byte y4r = 2 - y4
local it b1 y1 y4 b2 y1d y4r
capture efacompare `it', maxfactors(1)
local rc = _rc
tnf_ok "`rc' == 3498" "16d: premise, without keepbound the duplicate is a Stage 1 refusal (rc `rc')"
capture quietly efacompare `it', maxfactors(1) keepbound
local rc = _rc
tnf_ok "`rc' == 0" "16d: runs under keepbound (rc `rc')"
tnf_has
tnf_ok "`hasR' & `hasS'" "16d: r(R) and r(Rstatus) are returned"
if `rc' == 0 & `hasR' & `hasS' {
    matrix `R1' = r(R)
    matrix `S1' = r(Rstatus)
    tnf_Rform `R1' `S1' "`it'" "16d"
    mata: tnfW = J(6, 6, 0); tnfW[1, 4] = tnfW[4, 1] = 1; tnfW[2, 5] = tnfW[5, 2] = 2; tnfW[3, 6] = tnfW[6, 3] = 2
    mata: st_local("z", strofreal(st_matrix("`S1'") == tnfW))
    mata: mata drop tnfW
    tnf_ok "`z'" "16d: status 1 at b1, b2; 2 at y1, y1d and at y4, y4r; 0 elsewhere"
    mata: st_numscalar("tnf_h", tnf_gap(st_matrix("`R1'"), tnf_s1R("`it'", 1)))
    tnf_ok "scalar(tnf_h) <= 1e-14" "16d: r(R) is Stage 1's rho under keepbound (gap `=scalar(tnf_h)')"
    tnf_ok "el(`R1',2,5) > .99 & el(`R1',3,6) < -.99" "16d: the duplicate is held near 1, the reversed one near -1"
}

* 16e. dwlsmv_efacompare_r() on a hand-built e(): e(bound)'s columns shuffled, so a read by position fails; and its
* internal-error guards, rc 3498. variant: 0 valid, 1 a pair missing from e(bound), 2 items out of order in
* e(Resid), 3 e(Nresid) mis-sized, 4 e(Phi_b1) absent, 5 items out of order in e(Lambda_b1) (D15b)
capture program drop tnf_hand
program tnf_hand, eclass
    args variant
    tempname b L P E Z B
    matrix `b' = (0)
    matrix colnames `b' = x
    ereturn post `b'
    matrix `L' = (.8, 0 \ .7, .1 \ 0, .6)
    matrix rownames `L' = a b c
    if `variant' == 5 matrix rownames `L' = b a c
    matrix `P' = (1, .5 \ .5, 1)
    matrix `E' = (0, .01, .02 \ .01, 0, .03 \ .02, .03, 0)
    matrix rownames `E' = a b c
    matrix colnames `E' = a b c
    if `variant' == 2 matrix rownames `E' = b a c
    matrix `Z' = (., ., 1 \ ., ., . \ 1, ., .)
    if `variant' == 3 matrix `Z' = J(2, 2, .)
    * pairs in the order (b,c), (a,c), (a,b): b-c at the bound, a-b repaired
    matrix `B' = (1, 0, 0)
    matrix colnames `B' = b:c a:c a:b
    if `variant' == 1 matrix colnames `B' = b:c a:c a:z
    ereturn matrix Lambda_b1 = `L'
    if `variant' != 4 ereturn matrix Phi_b1 = `P'
    ereturn matrix Resid = `E'
    ereturn matrix Nresid = `Z'
    ereturn matrix bound = `B'
    ereturn local indicators "a b c"
    capture matrix drop tnf_hR
    capture matrix drop tnf_hS
    capture noisily mata: dwlsmv_efacompare_r("tnf_hR", "tnf_hS")
    c_local rch = _rc
end
tnf_hand 0
tnf_ok "`rch' == 0" "16e: the valid hand-built e() runs (rc `rch')"
if `rch' == 0 {
    tnf_Rform tnf_hR tnf_hS "a b c" "16e"
    * by hand: a-b .8*.7 + .8*.5*.1 + .01 = .61; a-c .8*.5*.6 + .02 = .26; b-c .7*.5*.6 + .1*.6 + .03 = .30
    mata: st_numscalar("tnf_h", tnf_gap(st_matrix("tnf_hR"), (1, .61, .26 \ .61, 1, .3 \ .26, .3, 1)))
    tnf_ok "scalar(tnf_h) <= 1e-15" "16e: R by hand (gap `=scalar(tnf_h)')"
    mata: st_local("z", strofreal(st_matrix("tnf_hS") == (0, 1, 0 \ 1, 0, 2 \ 0, 2, 0)))
    tnf_ok "`z'" "16e: a-b repaired, b-c at the bound, read by e(bound)'s stripe"
}
forvalues v = 1/5 {
    tnf_hand `v'
    tnf_ok "`rch' == 3498" "16e: malformed e(), variant `v', is rc 3498 (rc `rch')"
}
capture matrix drop tnf_hR tnf_hS

* 16f. no row converged, and a first converged row that is not m = 1. No committed data set has an m = 1
* fit that does not converge, so dwlsmv is replaced by a stub: m factors, converged from m = $TNF_CV on, R's
* off-diagonal .1 + m/100, so the row that supplied r(R) shows
capture program drop dwlsmv
program dwlsmv, eclass
    syntax anything(equalok) [if] [in], EFA(string) [*]
    local m : word count `efa'
    tempname b Ev L P E Z B rot
    matrix `b' = (0)
    matrix colnames `b' = x
    ereturn post `b'
    local ok = (`m' >= $TNF_CV)
    ereturn scalar converged = `ok'
    ereturn scalar df_T3 = 15 - 6 * `m' + `m' * (`m' - 1) / 2
    matrix `Ev' = (3, 1, .8, .6, .4, .2)
    ereturn matrix Ev = `Ev'
    matrix `L' = J(6, `m', 0)
    matrix rownames `L' = y1 y2 y3 y4 y5 y6
    matrix `P' = I(`m')
    ereturn matrix Lambda_b1 = `L'
    ereturn matrix Phi_b1 = `P'
    matrix `rot' = (1, ., 0)
    matrix colnames `rot' = minima gap nose
    ereturn matrix rot = `rot'
    ereturn local indicators "y1 y2 y3 y4 y5 y6"
    if `ok' {
        matrix `E' = J(6, 6, .1 + `m' / 100) - (.1 + `m' / 100) * I(6)
        matrix rownames `E' = y1 y2 y3 y4 y5 y6
        matrix `Z' = J(6, 6, 1)
        ereturn matrix Resid = `E'
        ereturn matrix Nresid = `Z'
        matrix `B' = J(1, 15, 0)
        local cn ""
        forvalues i = 1/5 {
            forvalues j = `=`i' + 1'/6 {
                local cn `cn' y`i':y`j'
            }
        }
        matrix colnames `B' = `cn'
        ereturn matrix bound = `B'
        foreach s in T3 p_T3 rmsea_s cfi_s tli_s srmr {
            ereturn scalar `s' = .5
        }
    }
end
import delimited using "fixtures/data/case_E.csv", clear varnames(1) delimiters(",")
global TNF_CV 99
capture noisily efacompare y1-y6
local rc = _rc
tnf_has
matrix `TAB' = r(table)
tnf_ok "`rc' == 0" "16f: no row converged: rc 0 (rc `rc')"
tnf_ok "el(`TAB',1,3) == 2 & el(`TAB',2,3) == 2" "16f: premise, both rows are not converged"
tnf_ok "!`hasR' & !`hasS'" "16f: neither r(R) nor r(Rstatus) is returned"
tnf_ok "`hasEv'" "16f: r(Ev) is (the control for the absence check)"
global TNF_CV 1
quietly efacompare y1-y6
tnf_has
tnf_ok "`hasR' & `hasS'" "16f: control, both returned when the rows converge"
if `hasR' {
    matrix `R1' = r(R)
    tnf_ok "abs(el(`R1',2,1) - .11) <= 1e-15" "16f: m = 1 supplies r(R) when it converges"
}
global TNF_CV 2
quietly efacompare y1-y6
tnf_has
matrix `TAB' = r(table)
tnf_ok "el(`TAB',1,3) == 2 & el(`TAB',2,3) == 1" "16f: premise, m = 1 not converged, m = 2 fitted"
tnf_ok "`hasR' & `hasS'" "16f: both are returned when only m = 2 converges"
if `hasR' & `hasS' {
    matrix `R1' = r(R)
    matrix `S1' = r(Rstatus)
    tnf_Rform `R1' `S1' "y1 y2 y3 y4 y5 y6" "16f"
    tnf_ok "abs(el(`R1',2,1) - .12) <= 1e-15" "16f: m = 2 supplies r(R)"
}
program drop dwlsmv
global TNF_CV

if $TNF_NF {
    display as error _n "test_efacompare: $TNF_NF failure(s)"
    exit 9
}
display as result "test_efacompare: every row of efacompare equals its standalone fit; non-converged and rotation-failed rows, the mark, the range and the error paths"
