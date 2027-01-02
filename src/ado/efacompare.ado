*! version 0.11.0  efacompare -- fit and over-extraction diagnostics by number of factors, one row per m
*!
*!   efacompare varlist [if] [in] [, maxfactors(#) epsilon(#) rstarts(#) keepbound graph(numlist) cutoff(#)
*!       labels(string) labsize(#) note(string) name(string) saving(string)]
*!
*! Drafted 2026-11-18 by a read-only agent; run by the main session the same day (StataMP 18,
*! tests/unit/test_dwlsmv_nf.do, every help example), with no change needed to this file.
*! Renamed from dwlsmv_nf before publication (owner 2026-11-18; the development record): the command,
*! its private subprograms, its help and its test (now tests/unit/test_efacompare.do). Behaviour
*! is unchanged.
*!
*! Design: the design package and its review in the development record; owner calls of 2026-11-17 and
*! 2026-11-18 (the development record); spec Module 12, Surface, "efacompare". It loops
*!     dwlsmv (F1..Fm -> varlist) if touse, efa(F1..Fm) [epsilon() rstarts() keepbound]
*! for m = 1, 2, ... under quietly and reads one row of results per m. Stage 1 is recomputed at every
*! m (no reuse), so a row equals the standalone fit by construction. No verdict, no cutoffs, no
*! difference test between m. The caller's e() is held and restored, so nothing is left in e().
*!
*! The row of one m is built by the private _efacompare_row, which decides the row from the return
*! code, never from e() alone (dwlsmv does not clear e() on entry, so after a failed call e() still
*! holds the previous fit):
*!   rc 0, e(converged) = 1        the full row (status 1)
*!   rc 0, e(converged) = 0        m, df, conv = 0, all else missing (status 2)
*!   rc 3498, m >= 2, and the Mata external dwlsmv_rotfail exists (dwlsmv sets it on the geomin
*!                                 "no converged start" exit only, owner 2026-11-18, option A):
*!                                 m, df, all else missing (status 3)
*!   rc 3498, any m, and the Mata external dwlsmv_startfail exists (0.10.0, D14e: no usable starting
*!                                 values for the loadings; owner 2026-12-25): m, df, all else
*!                                 missing (status 4)
*!   any other rc                  the command stops with that rc (one line names m and the
*!                                 standalone command that shows dwlsmv's own message)
*!
*! Residual diagnostics (2026-11-22, main session; owner decision 5 of 2026-11-21, derivation
*! @sec-resid-diag): the Fit block gains SRMR (e(srmr)), widened to 77 columns so TLI stays, and
*! r(table) gains srmr as its last column. A "Largest residuals" block lists, for each fitted row
*! (df = 0 included, owner 2026-11-22), the 3 pairs with the largest |normalized residual| (dwlsmv_resid_rank() on
*! e(Nresid): ties by item order), the signed residual from e(Resid). Rows not converged or whose rotation
*! failed are left out with a footnote, and a df = 0 row gets one of its own; pairs with no normalized residual (one-empty-cell
*! repair or held at the bound, O1/O2) are named in a footnote. The top 3 is not returned in r().
*!
*! Correlations returned (2026-12-22, D14b; owner decisions of that day): r(R), the polychoric matrix the fits are
*! based on, and r(Rstatus) (0 ordinary, 1 one-empty-cell repair, 2 held at the bound), from the first
*! converged row by dwlsmv_efacompare_r(); neither is returned when no row converged.
*!
*! The colored graph (0.11.0, 2026-12-30; owner decisions of that day, spec Module 12, The colored graph of
*! efacompare): graph() draws itemscreen's network once per m named, side by side, each item colored by the
*! factors it loads on. The network comes from dwlsmv_scr_run() before the first fit, the drawing from
*! dwlsmv_netdraw() and dwlsmv_netpanels(). Without graph() nothing here changes.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

program efacompare, rclass
    version 16
    syntax varlist [if] [in] [, MAXfactors(integer -1) EPSilon(string) RSTarts(string) KEEPbound ///
        GRaph(string) CUToff(string) LABELs(string asis) LABSize(string) NOTE(string asis) NAME(string asis) ///
        SAVING(string asis)]
    local items `varlist'
    local p : word count `items'

    * refusals, rc 198, before anything is run
    if `p' < 4 {
        display as error "efacompare needs at least 4 items: with fewer, even one factor leaves no degrees of freedom."
        exit 198
    }
    foreach v of local items {
        if regexm("`v'", "^F[0-9]+$") {
            display as error "item `v' is named like a factor: efacompare names its factors F1, F2, ..."
            display as error "Rename the item (for example with rename) and run the command again."
            exit 198
        }
    }
    local dups : list dups items
    if "`dups'" != "" {
        display as error "item `: word 1 of `dups'' is listed twice."
        exit 198
    }
    capture confirm numeric variable `items'
    if _rc {
        display as error "the items must be numeric variables."
        exit 198
    }
    if `"`epsilon'"' != "" {
        capture confirm number `epsilon'
        if _rc | real(`"`epsilon'"') <= 0 {
            display as error "epsilon() must be a positive number."
            exit 198
        }
    }
    if `"`rstarts'"' != "" {
        capture confirm integer number `rstarts'
        if _rc | real(`"`rstarts'"') < 1 {
            display as error "rstarts() must be a positive integer."
            exit 198
        }
    }

    * the range. df(p, m) = p(p-1)/2 - (p*m - m(m-1)/2), thresholds saturated (the formula
    * dwlsmv_m11_efa_canon.mata refuses a negative value of). df falls as m rises up to m = p, so the
    * caps are found by stepping m up; cap1 is the default's end, cap0 the most maxfactors() may reach
    local cap1 0
    local cap0 0
    forvalues k = 1/`p' {
        local dfk = `p'*(`p'-1)/2 - (`p'*`k' - `k'*(`k'-1)/2)
        if `dfk' >= 1 local cap1 = `k'
        if `dfk' >= 0 local cap0 = `k'
    }
    if `maxfactors' == -1 local mmax = `cap1'
    else {
        if `maxfactors' < 1 {
            display as error "maxfactors() must be at least 1."
            exit 198
        }
        if `maxfactors' > `cap0' {
            display as error "maxfactors(`maxfactors') is too large for `p' items: the largest number of factors"
            display as error "that leaves df >= 0 is `cap0'; the default range ends at `cap1' (df >= 1)."
            exit 198
        }
        local mmax = `maxfactors'
    }

    * the graph's options, checked before anything is fitted
    if `"`graph'"' == "" {
        foreach o in cutoff labels labsize note name saving {
            if `"``o''"' != "" {
                display as error "`o'() is an option of the graph: add graph() with the numbers of factors to draw."
                exit 198
            }
        }
    }
    else {
        capture numlist `"`graph'"', integer range(>=1) sort
        if _rc {
            display as error "graph() must list whole numbers of factors, such as graph(2 3)."
            exit 198
        }
        local gm `r(numlist)'
        local gdup : list dups gm
        if "`gdup'" != "" {
            display as error "graph() lists `: word 1 of `gdup'' twice."
            exit 198
        }
        local last : word `: word count `gm'' of `gm'
        if `last' > `mmax' {
            display as error "graph(`last') is above the largest number of factors fitted, `mmax'."
            exit 198
        }
        if `"`cutoff'"' == "" local cutoff .3
        capture confirm number `cutoff'
        local bad = _rc
        if !`bad' local bad = !(`cutoff' > 0 & `cutoff' < 1)
        if `bad' {
            display as error "cutoff() must be a number above 0 and below 1."
            exit 198
        }
        if `"`labels'"' != "" {
            local nl : word count `labels'
            if `nl' != `p' {
                display as error "labels() has `nl' labels for `p' items. Give one word or quoted phrase per item,"
                display as error "in the order of the items."
                exit 198
            }
        }
        if `"`labsize'"' != "" {
            capture confirm number `labsize'
            local bad = _rc
            if !`bad' local bad = !(`labsize' > 0 & `labsize' < .)
            if `bad' {
                display as error "labsize() must be a positive number, the size of the text in points."
                exit 198
            }
        }
        _efacompare_free, name(`name') saving(`saving')
    }

    * the sample, marked once (items, if, in); each fit is given if `touse', so a row's N is the
    * standalone fit's N on the same if/in
    marksample touse
    quietly count if `touse'
    local N = r(N)
    if `N' == 0 error 2000

    local opts ""
    if `"`epsilon'"' != "" local opts `opts' epsilon(`epsilon')
    if `"`rstarts'"' != "" local opts `opts' rstarts(`rstarts')
    if "`keepbound'" != "" local opts `opts' keepbound

    * the network, before the slow part. With a constant item there is none: the fit at m = 1 refuses the item
    if "`gm'" != "" {
        local one 0
        foreach v of local items {
            quietly summarize `v' if `touse', meanonly
            if r(min) == r(max) local one 1
        }
        if !`one' {
            tempname gR gS gT gA gO gP gI gE gL
            capture noisily mata: dwlsmv_scr_run("`items'", "`touse'", ///
                ("`gR'", "`gS'", "`gT'", "`gA'", "`gO'", "`gP'", "`gI'", "`gE'"))
            if _rc {
                local rc = _rc
                display as error "efacompare: the network for graph() could not be computed; without graph() the table does not need it."
                exit `rc'
            }
        }
    }

    * the caller's e() is held and restored when this program ends, on every exit path
    tempname eh tab row evm ev top res R Rst
    _estimates hold `eh', restore nullok

    local evset 0
    local rset 0
    local rn ""
    local excl ""
    display as text "Fitting m = 1, ..., `mmax' (one dot per m): " _continue
    forvalues m = 1/`mmax' {
        capture matrix drop `evm'
        capture matrix drop `top'
        local efc_excl ""
        * the correlations depend on Stage 1 only, not on m: the first converged row supplies them
        local ropt = cond(`rset', "", "rname(`R') rsname(`Rst')")
        local lopt ""
        if `: list m in gm' {
            tempname lm`m'
            local lopt lname(`lm`m'')
        }
        _efacompare_row `items' if `touse', m(`m') matname(`row') evname(`evm') topname(`top') `ropt' `lopt' `opts'
        if !`rset' {
            capture confirm matrix `R'
            if !_rc local rset 1
        }
        matrix `tab' = nullmat(`tab') \ `row'
        capture confirm matrix `top'
        if !_rc matrix `res' = nullmat(`res') \ `top'
        * the pairs with no normalized residual depend on the data only (Stage 1), not on m
        if "`excl'" == "" local excl `efc_excl'
        local rn `rn' m`m'
        if !`evset' {
            capture confirm matrix `evm'
            if !_rc {
                matrix `ev' = `evm'
                local evset 1
            }
        }
        display as text "." _continue
    }
    display as text ""
    matrix rownames `tab' = `rn'

    local epsg = (`"`epsilon'"' != "")
    capture confirm matrix `res'
    local resopt = cond(_rc, "", "resname(`res')")
    _efacompare_show, matname(`tab') n(`N') p(`p') items(`items') mmax(`mmax') epsgiven(`epsg') ///
        `resopt' excl(`excl')

    if "`gm'" != "" {
        * the m that have loadings, and those that do not
        local gok ""
        local gnames ""
        local gbad ""
        foreach m of local gm {
            capture confirm matrix `lm`m''
            if _rc local gbad `gbad' `m'
            else {
                local gok `gok' `m'
                local gnames `gnames' `lm`m''
            }
        }
        if "`gok'" != "" {
            mata: st_matrix("`gL'", dwlsmv_net_slots(tokens("`gnames'")))
            local rn ""
            foreach m of local gok {
                local rn `rn' m`m'
            }
            local cn ""
            forvalues k = 1/`=colsof(`gL')' {
                local cn `cn' F`k'
            }
            matrix rownames `gL' = `rn'
            matrix colnames `gL' = `cn'
        }
        * a graph that cannot be drawn does not cost the results of the fits
        capture noisily _efacompare_graph, items(`items') links(`gA') info(`gI') tab(`tab') slots(`gL') ms(`gok') bad(`gbad') ///
            lnames(`gnames') cutoff(`cutoff') labels(`labels') labsize(`labsize') note(`note') name(`name') ///
            saving(`saving')
        local rc = _rc
        if `rc' == 1 exit 1
        if `rc' {
            display as error "The graph was not drawn, or not saved (rc `rc'). The table and the stored results are complete."
        }
        return scalar cutoff = `cutoff'
        if el(`gI', 1, 7) == 1 return matrix R_smooth = `gT'
        foreach m of local gok {
            return matrix loadings_`m' = `lm`m''
        }
        if "`gok'" != "" return matrix letters = `gL'
        return matrix links = `gA'
    }

    return scalar N = `N'
    return scalar p = `p'
    return scalar maxfactors = `mmax'
    if `evset' return matrix Ev = `ev'
    if `rset' {
        return matrix Rstatus = `Rst'
        return matrix R = `R'
    }
    return matrix table = `tab'
end

* one row for one m. Columns: m df status conv T3 p RMSEA CFI TLI minima gap lam3 phimax comm1 ev_m srmr
* status 1 fitted, 2 not converged, 3 rotation failed, 4 no usable start. matname() receives the 1 x 16 row; evname(),
* if given, receives e(Ev) when dwlsmv returned rc 0. topname(), if given, receives for a fitted row
* (any df) the largest normalized residuals, up to 3 x 6: (m, rank, i, j, residual, normalized),
* i < j item positions; for such a row the caller's local efc_excl receives the pairs with no
* normalized residual, "a-b" each. rname() and rsname(), if given (together), receive for a fitted
* row the correlation matrix and its status matrix, p x p. lname(), if given, receives for a fitted row
* the rotated loadings, e(Lambda_b1). eclass because of ereturn clear; tests
* call it directly, in any order, after `program drop efacompare' and `run src/ado/efacompare.ado'
program _efacompare_row, eclass
    version 16
    syntax varlist [if], M(integer) MATname(name) [EVname(name) TOPname(name) RNAME(name) RSNAME(name) ///
        LNAME(name) EPSilon(string) RSTARTS(string) KEEPBOUND]
    local p : word count `varlist'
    local fl ""
    forvalues k = 1/`m' {
        local fl `fl' F`k'
    }
    local fl : list retokenize fl
    local dfm = `p'*(`p'-1)/2 - (`p'*`m' - `m'*(`m'-1)/2)
    local opts ""
    if `"`epsilon'"' != "" local opts `opts' epsilon(`epsilon')
    if `"`rstarts'"' != "" local opts `opts' rstarts(`rstarts')
    if "`keepbound'" != "" local opts `opts' keepbound

    * dwlsmv never clears e() on entry: a failed call leaves the previous fit there. Clear it, so e()
    * is read only after rc 0. The marks are dropped here as well (dwlsmv drops them on entry too).
    ereturn clear
    capture mata: rmexternal("dwlsmv_rotfail")
    capture mata: rmexternal("dwlsmv_startfail")
    capture quietly dwlsmv (`fl' -> `varlist') `if', efa(`fl') `opts'
    local rc = _rc

    local rot 0
    if `rc' == 3498 & `m' >= 2 {
        mata: st_local("rot", strofreal(findexternal("dwlsmv_rotfail") != NULL))
    }

    * no usable start can happen at any m, 1 included
    local nostart 0
    if `rc' == 3498 {
        mata: st_local("nostart", strofreal(findexternal("dwlsmv_startfail") != NULL))
    }

    local cn m df status conv T3 p RMSEA CFI TLI minima gap lam3 phimax comm1 ev_m srmr
    if `rc' == 0 {
        if "`evname'" != "" matrix `evname' = e(Ev)
        if e(converged) == 1 {
            tempname L3 T3k PH EvM
            matrix `EvM' = e(Ev)
            * lam3: per factor column, the 3rd-largest absolute loading; the minimum over columns.
            * One Mata line per column, no subscript on a call result, no brace block.
            scalar `L3' = .
            forvalues k = 1/`m' {
                mata: dnfL = abs(st_matrix("e(Lambda_b1)")); dnfx = sort(dnfL[., `k'], -1); st_numscalar("`T3k'", dnfx[3])
                scalar `L3' = min(`L3', `T3k')
            }
            * phimax: the largest absolute off-diagonal of Phi (missing at m = 1)
            mata: dnfP = abs(st_matrix("e(Phi_b1)")); st_numscalar("`PH'", (cols(dnfP) > 1 ? max(dnfP - diag(diagonal(dnfP))) : .))
            capture mata: mata drop dnfL dnfx dnfP
            * 0.10.0 (D11b): e(rot) by column name; nose code 2 is inadmissible (release A's
            * e(rot_minima), e(rot_gap) and e(rot_nose) are retired)
            tempname R MN GP
            matrix `R' = e(rot)
            scalar `MN' = el(`R', 1, colnumb(`R', "minima"))
            scalar `GP' = el(`R', 1, colnumb(`R', "gap"))
            local comm1 = (el(`R', 1, colnumb(`R', "nose")) == 2)
            matrix `matname' = (`m', e(df_T3), 1, 1, e(T3), e(p_T3), e(rmsea_s), e(cfi_s), e(tli_s), ///
                `MN', `GP', `L3', `PH', `comm1', el(`EvM', 1, `m'), e(srmr))
            * the largest normalized residuals of every fitted row, df = 0 included (owner 2026-11-22):
            * there they are near zero when the model reproduces the correlations, larger when it
            * does not (as when no exact solution exists); no cutoff tells the two apart
            if "`topname'" != "" {
                mata: dwlsmv_efacompare_top(`m', "`topname'")
                c_local efc_excl `"`efc_excl'"'
            }
            if "`rname'" != "" mata: dwlsmv_efacompare_r("`rname'", "`rsname'")
            if "`lname'" != "" matrix `lname' = e(Lambda_b1)
        }
        else {
            * the unrotated fit did not converge: the last iterate is not a solution, so nothing but
            * m and df is read, although e(rot), e(Lambda_b1), e(Phi_b1) are posted
            matrix `matname' = (`m', e(df_T3), 2, 0, ., ., ., ., ., ., ., ., ., ., ., .)
        }
    }
    else if `rot' {
        * the geomin "no converged start" exit (the mark): nothing posted, e() is cleared
        matrix `matname' = (`m', `dfm', 3, ., ., ., ., ., ., ., ., ., ., ., ., .)
    }
    else if `nostart' {
        * the efa() start could not be used (the mark): nothing posted, e() is cleared
        matrix `matname' = (`m', `dfm', 4, ., ., ., ., ., ., ., ., ., ., ., ., .)
    }
    else {
        local hint ""
        if `rc' == 3498 & `m' >= 2 local hint " (not a rotation failure)"
        display as error _n "efacompare: dwlsmv stopped at m = `m' with rc `rc'`hint'. To see its message, run (with the same if/in): dwlsmv (`fl' -> `varlist'), efa(`fl')`opts'"
        exit `rc'
    }
    matrix colnames `matname' = `cn'
end

* the display of the table: three blocks of at most 77 columns, then the footnotes that apply
program _efacompare_show
    version 16
    syntax, MATname(name) N(integer) P(integer) ITEMS(string) MMAX(integer) EPSGiven(integer) ///
        [RESname(name) EXCL(string)]
    local nr = rowsof(`matname')
    local l2 ""
    local l3 ""
    local l4 ""
    local l0 ""
    local lr ""
    local r0 ""
    forvalues r = 1/`nr' {
        local mm = el(`matname', `r', 1)
        local st = el(`matname', `r', 3)
        if `st' == 2 local l2 `l2' `mm'
        if `st' == 3 local l3 `l3' `mm'
        if `st' == 4 local l4 `l4' `mm'
        if el(`matname', `r', 2) == 0 local l0 `l0' `mm'
        * rows left out of the residual table: not fitted; fitted rows at df = 0 are in it
        if `st' != 1 local lr `lr' `mm'
        if `st' == 1 & el(`matname', `r', 2) == 0 local r0 `r0' `mm'
    }

    display as text _n "Exploratory factor analysis by number of factors m (oblique geomin)"
    display as text "{p 0 6 2}Observations: `n'.  Items (p = `p'): `items'{p_end}"
    display as text "Columns are defined in {help efacompare}."

    display as text _n "Fit"
    display as text "{hline 77}"
    display as text _col(2) %3s "m" _col(7) %4s "df" _col(13) %-8s "status" _col(23) %9s "T3" ///
        _col(34) %7s "p" _col(43) %7s "RMSEA" _col(52) %7s "CFI" _col(61) %7s "TLI" _col(70) %7s "SRMR"
    display as text "{hline 77}"
    forvalues r = 1/`nr' {
        local st = el(`matname', `r', 3)
        local lab = cond(`st' == 1, "fitted", cond(`st' == 2, "not conv", cond(`st' == 3, "rot fail", "no start")))
        display as result _col(2) %3.0f el(`matname', `r', 1) _col(7) %4.0f el(`matname', `r', 2) ///
            _col(13) %-8s "`lab'" _col(23) %9.3f el(`matname', `r', 5) _col(34) %7.3f el(`matname', `r', 6) ///
            _col(43) %7.3f el(`matname', `r', 7) _col(52) %7.3f el(`matname', `r', 8) ///
            _col(61) %7.3f el(`matname', `r', 9) _col(70) %7.3f el(`matname', `r', 16)
    }
    display as text "{hline 77}"

    display as text _n "Rotated diagnostics and eigenvalue"
    display as text "{hline 77}"
    display as text _col(2) %3s "m" _col(7) %6s "minima" _col(15) %10s "gap" _col(27) %8s "lam3" ///
        _col(37) %8s "phimax" _col(47) %6s "comm1" _col(55) %9s "ev_m"
    display as text "{hline 77}"
    forvalues r = 1/`nr' {
        display as result _col(2) %3.0f el(`matname', `r', 1) _col(7) %6.0f el(`matname', `r', 10) ///
            _col(15) %10.4g el(`matname', `r', 11) _col(27) %8.3f el(`matname', `r', 12) ///
            _col(37) %8.3f el(`matname', `r', 13) _col(47) %6.0f el(`matname', `r', 14) ///
            _col(55) %9.3f el(`matname', `r', 15)
    }
    display as text "{hline 77}"

    * largest residuals: top 3 per fitted m, ranked by |normalized residual|
    if "`resname'" != "" {
        display as text _n "Largest residuals (ranked by absolute normalized residual)"
        display as text "{hline 77}"
        display as text _col(2) %3s "m" _col(7) %4s "rank" _col(14) %-21s "pair" _col(37) %9s "residual" ///
            _col(49) %9s "norm.res."
        display as text "{hline 77}"
        local nq = rowsof(`resname')
        forvalues q = 1/`nq' {
            local a : word `=el(`resname', `q', 3)' of `items'
            local b : word `=el(`resname', `q', 4)' of `items'
            local pr = abbrev("`a'", 10) + "-" + abbrev("`b'", 10)
            local ev = el(`resname', `q', 5)
            local es = cond(`ev' >= 0, "+", "-") + strofreal(abs(`ev'), "%5.3f")
            display as result _col(2) %3.0f el(`resname', `q', 1) _col(7) %4.0f el(`resname', `q', 2) ///
                _col(14) %-21s "`pr'" _col(37) %9s "`es'" _col(49) %9.2f el(`resname', `q', 6)
        }
        display as text "{hline 77}"
    }

    * footnotes, only the ones that apply
    if "`l2'" != "" {
        display as text "{p 0 6 2}Not converged (m = `l2'): the unrotated fit did not converge. It is the last iterate, not a solution, so the fit statistics and the rotated diagnostics are not reported.{p_end}"
    }
    if "`l3'" != "" {
        display as text "{p 0 6 2}Rotation failed (m = `l3'): the geomin rotation did not converge from any of its starts, and nothing is reported for these rows. dwlsmv itself suggests fewer factors or more starts with rstarts().{p_end}"
    }
    if "`l4'" != "" {
        display as text "{p 0 6 2}No start (m = `l4'): no usable starting values could be computed for the loadings, so nothing was fitted. This concerns the starting values, not whether the model is identified. It can happen when an item, or every item, is uncorrelated with the others.{p_end}"
    }
    if "`l0'" != "" {
        display as text "{p 0 6 2}df = 0 (m = `l0'): T3, p and the fit indices are shown as dwlsmv posts them; a value dwlsmv does not post is missing.{p_end}"
    }
    if !`epsgiven' & `mmax' >= 3 {
        display as text "{p 0 6 2}The default geomin epsilon changes with m (1e-4 at m = 2, 1e-3 at m = 3, 1e-2 at m >= 4); give epsilon() to use one value throughout.{p_end}"
    }
    if `mmax' >= 2 {
        display as text "{p 0 6 2}Rotated quantities (minima, gap, lam3, phimax) are conditional on the selected minimum.{p_end}"
    }
    if "`lr'" != "" {
        display as text "{p 0 6 2}Largest residuals: m = `lr' left out because they did not converge`=cond("`l4'" == "", " or rotation failed", ", rotation failed or there was no usable start")'.{p_end}"
    }
    if "`resname'" != "" & "`r0'" != "" {
        display as text "{p 0 6 2}Largest residuals at df = 0 (m = `r0'): residuals near zero mean the model reproduces the correlations exactly; larger ones mean the model does not reproduce them, as happens when no exact solution exists, which T3 and the fit indices cannot show.{p_end}"
    }
    if "`excl'" != "" {
        display as text "{p 0 6 2}Not ranked: `excl' (one-empty-cell repair or held at the bound): no normalized residual is computed for these pairs; their residuals count in SRMR.{p_end}"
    }
    if "`resname'" != "" {
        display as text "{p 0 6 2}SRMR summarizes all pairs; normalized residuals are descriptive and rank pairs within each row, not tests (see {help efacompare}).{p_end}"
    }
end

* name() and saving() without replace, refused before the fits if the graph or the file exists (Stata's own rc)
program _efacompare_free
    version 16
    syntax [, NAME(string asis) SAVING(string asis)]
    foreach o in name saving {
        if `"``o''"' == "" continue
        gettoken what rest : `o', parse(",")
        local what = strtrim(`"`what'"')
        local rest : subinstr local rest "," " ", all
        if "`o'" == "name" {
            * confirm gives rc 7, twoway 198 for the same name
            capture noisily confirm name `what'
            if _rc exit 198
            if `: word count `what'' > 1 {
                display as error "name() takes one name."
                exit 198
            }
        }
        if `: list posof "replace" in rest' continue
        if "`o'" == "name" {
            quietly graph dir, memory
            local there `r(list)'
            if `: list posof "`what'" in there' {
                display as error "graph `what' already exists; use name(`what', replace)."
                exit 110
            }
        }
        else {
            local what `what'
            if !regexm(`"`what'"', "\.[^./\\]*$") local what `"`what'.gph"'
            capture confirm file `"`what'"'
            if !_rc {
                display as error `"file `what' already exists; use saving(, replace)."'
                exit 602
            }
        }
    }
end

* the graph and what is said about it. slots() is read only when ms() is not empty. The data in memory are
* preserved, and the random-number state is put back on every exit
program _efacompare_graph
    version 16
    syntax, ITEMS(string) LINKS(name) INFO(name) TAB(name) SLOTS(name) CUToff(string) [MS(string) BAD(string) ///
        LNAMES(string) LABELS(string asis) LABSIZE(string) NOTE(string asis) NAME(string asis) SAVING(string asis)]
    local p : word count `items'

    * the numbers of factors without a panel
    foreach m of local bad {
        local st = el(`tab', `m', 3)
        local why : word `=`st' - 1' of "the fit did not converge" "the rotation failed" "there were no usable starting values"
        display as text _n "{p 0 2 2}Graph: no panel for m = `m', because `why'.{p_end}"
    }
    if el(`info', 1, 7) == 1 {
        display as text _n "{p 0 2 2}Network: the correlation matrix is not positive definite. It was smoothed for the network only; the fits use the original correlations.{p_end}"
    }
    if "`ms'" == "" {
        display as text _n "Warning: none of the numbers of factors in graph() has a solution, so no"
        display as text "graph was drawn."
        exit
    }

    forvalues i = 1/`p' {
        if `"`labels'"' == "" local lb`i' : word `i' of `items'
        else local lb`i' : word `i' of `labels'
    }
    * one m alone gets the graph without colors beside it
    local plain = (`: word count `ms'' == 1)
    local titles ""
    if `plain' local titles `""No colors""'
    foreach m of local ms {
        local titles `"`titles' "EFA: `m' factor`=cond(`m' == 1, "", "s")'""'
    }
    tempname pos
    preserve
    quietly drop _all
    local rng0 = c(rng)
    local state0 = c(rngstate)
    set rng mt64
    set seed 1
    capture noisily mata: dwlsmv_netdraw("`links'", "`pos'", "lb")
    local rc = _rc
    set rng `rng0'
    set rngstate `state0'
    if `rc' exit `rc'
    if `nd' == 0 {
        display as text _n "Warning: no item has a link in the network, so no graph was drawn."
        exit
    }
    mata: dwlsmv_netpanels("`pos'", "`lnames'", "`slots'", st_local("titles"), `cutoff', `plain')

    * 6 inches per panel, less when there are so many rows that the graph would be over 20 inches high
    local asp = `high'/`wide'
    local xs = 6*`ncol'
    local xs = min(`xs', 19.6/`asp')
    local ys = `xs'*`asp' + .4
    * text and lines keep their size relative to the circles; itemscreen's graph is 9 inches wide
    local sc = `xs'*`one'/`wide'/9
    if "`labsize'" == "" local labsize = max(5, `size'*`sc')
    local letsize = max(4, .75*`labsize')

    local pl
    forvalues b = 1/18 {
        local lw = 19.5*(`b' - .5)*.05*`sc'
        local op = round(25 + 60*min(1, (`b' - .5)/6))
        quietly count if bin == `b' & w > 0 & w < .
        if r(N) local pl `pl' (pcspike y1 x1 y2 x2 if bin == `b' & w > 0 & w < ., lwidth(`lw'pt) lcolor("107 106 102%`op'"))
        quietly count if bin == `b' & w < 0
        if r(N) local pl `pl' (pcspike y1 x1 y2 x2 if bin == `b' & w < 0, lwidth(`lw'pt) lpattern(dash) lcolor("228 70 71%80"))
    }
    * the circles: gray, then eight colors, which repeat from the ninth factor on
    local c0 82 81 78
    local c1 37 125 224
    local c2 244 114 48
    local c3 0 184 148
    local c4 242 166 0
    local c5 138 84 201
    local c6 222 84 156
    local c7 122 148 28
    local c8 134 92 62
    forvalues f = 0/`top' {
        quietly count if fs == `f'
        if !r(N) continue
        local c = cond(`f' == 0, 0, mod(`f' - 1, 8) + 1)
        local light 240 239 236
        if `f' {
            local light ""
            foreach v of local c`c' {
                local light `light' `=round(.38*`v' + .62*255)'
            }
        }
        local pl `pl' (area fy fx if fs == `f', nodropbase cmissing(n) fcolor("`light'") fintensity(100) lwidth(none))
        local pl `pl' (line oy ox if os == `f', cmissing(n) lcolor("`c`c''") lwidth(`=2*`sc''pt))
    }
    local pl `pl' (scatter ny nx, msymbol(none) mlabel(lab) mlabposition(0) mlabsize(`labsize'pt) mlabcolor(black))
    quietly count if let != ""
    if r(N) local pl `pl' (scatter ly nx, msymbol(none) mlabel(let) mlabposition(0) mlabsize(`letsize'pt) mlabcolor(black))
    local pl `pl' (scatter ty tx, msymbol(none) mlabel(tit) mlabposition(0) mlabsize(12pt) mlabcolor(black))
    local more ""
    if `"`note'"' != "" local more `"`more' note(`note')"'
    if `"`name'"' != "" local more `"`more' name(`name')"'
    if `"`saving'"' != "" local more `"`more' saving(`saving')"'
    local x0 = -`one'/2
    local y1 = `yhi' + .17
    twoway `pl', legend(off) xscale(off range(`x0' `=`x0' + `wide'')) yscale(off range(`=`y1' - `high'' `y1')) ///
        xlabel(none) ylabel(none, nogrid) xtitle("") ytitle("") plotregion(margin(zero) lstyle(none)) ///
        graphregion(color(white)) aspectratio(`asp') xsize(`xs') ysize(`ys') `more'

    local cs = subinstr(strtrim(string(`cutoff', "%9.0g")), "0.", ".", 1)
    if strpos("`cs'", ".") == strlen("`cs'") - 1 local cs `cs'0
    display as text _n "{p 0 2 2}Graph: an item has the color and letter of each factor on which its loading is `cs' or more in absolute value. An item below that on every factor is gray, without a letter. A circle with several colors is divided in proportion to those loadings, signs ignored: it shows their balance, not how large they are. The loadings with their signs are in r(loadings_#).{p_end}"
    local r 0
    foreach m of local ms {
        local ++r
        local w ""
        * in the order of the letters
        forvalues q = 1/`m' {
            forvalues k = 1/`m' {
                if el(`slots', `r', `k') == `q' {
                    mata: st_local("lt", dwlsmv_net_letters(`q'))
                    local w "`w', `lt' = F`k'"
                }
            }
        }
        display as text "{p 2 4 2}`m' factor`=cond(`m' == 1, "", "s")': `=substr("`w'", 3, .)'{p_end}"
    }
    if `: word count `ms'' > 1 {
        display as text "{p 0 2 2}A letter goes to the factor whose loadings are most like those of that letter in the panel before. F1, F2, ... are dwlsmv's names at that number of factors.{p_end}"
    }
    display as text "{p 0 2 2}The colors come from the loadings of each factor solution. The links are the same for every number of factors, and the network was not used to choose one.{p_end}"
    display as text "{p 0 2 2}The width of a line shows the size of a link, in 18 steps of .05; the widest is for .85 and above. Negative links are dashed. A thick line can mean similar wording or two very strong items. Position is only layout.{p_end}"
    local heavy ""
    foreach m of local ms {
        if el(`tab', `m', 14) == 1 local heavy `heavy' `m'
    }
    if "`heavy'" != "" {
        local heavy : subinstr local heavy " " ", ", all
        display as text "{p 0 2 2}An item's communality is above 1 at m = `heavy': inadmissible, so read the colors there with care.{p_end}"
    }
    local unl ""
    forvalues i = 1/`p' {
        local any 0
        forvalues j = 1/`p' {
            if el(`links', `i', `j') != 0 local any 1
        }
        if !`any' local unl "`unl', `: word `i' of `items''"
    }
    if "`unl'" != "" {
        display as text "{p 0 2 2}Warning: no links in the network, and removed from the graph: `=substr("`unl'", 3, .)'.{p_end}"
    }
    if `nbehind' {
        local w ""
        forvalues q = 1/`=min(3, `nbehind')' {
            local a : word `=3*`q' - 2' of `behind'
            local b : word `=3*`q' - 1' of `behind'
            local c : word `=3*`q'' of `behind'
            local w "`w'; `: word `a' of `items'' - `: word `b' of `items'' behind `: word `c' of `items''"
        }
        local tail = cond(`nbehind' > 3, "; and `=`nbehind' - 3' more", "")
        display as text "{p 0 2 2}A link passes behind the circle of an item it does not join: `=substr("`w'", 3, .)'`tail'.{p_end}"
    }
end
