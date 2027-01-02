*! version 0.11.0  dwlsmv -- SEM/CFA for ordinal indicators by DWLS with the WLSMV test
*!
*! Executed under StataMP 18 on 2026-10-04: tests/unit/test_dwlsmv.do;
*! standardized on 2026-10-05: tests/unit/test_standardized.do.
*!
*!   dwlsmv <sem paths> [if] [in] [, metric(marker|unitvariance) keepbound
*!                                   standardized level(#) mindices minchi2(#)
*!                                   <sem options>]
*!   dwlsmv (F1 F2 -> y1-y6) [if] [in], efa(F1 F2) [epsilon(#) rstarts(#)
*!                                   keepbound]           (EFA, 0.3.0)
*!   dwlsmv <sem paths>, efa(F1 F2 [, rotation(geomin) epsilon(#)]) [efa(F3 F4 [, ...]) ...]
*!                       [rotation(geomin) epsilon(#) rstarts(#)]   (several blocks, 0.10.0:
*!                       exogenous or predicted; release D, D13c: e(efa_role_b<k>), e(Psi_b<k>))
*!   dwlsmv [, standardized level(#) se ci sort thresholds nothresholds mindices minchi2(#)]   (replay)
*!
*! The group surface (spec principle 4; decisions 2026-10-10 and 2026-10-12;
*! build step 2, test_translate_groups.do): group() and invariance() go
*! together; partial(), ginvariant(), a missing or marker metric with
*! invariance(), and fewer than two groups are refused, rc 198; sem reads the
*! groups (ginvariant(none)) and _dwlsmv_translate returns the configural
*! text. Build step 3 (2026-10-12; test_invariance_flow.do): D9 per group,
*! the equal-categories and binary scalar refusals before any fit, Stage 1 per
*! group, dwlsmv_levelgen and the pooled fit. Build step 4 (2026-10-12;
*! test_invariance_post.do): posting under spec D5's multi-group convention
*! (S4-1, S4-2), e(K), e(canon), e(canon_configural), e(invariance), the
*! pooled e(bread_ratio); groupwise Stage 1 notes (S4-3); standardized
*! at G > 1 built 2026-11-01 (O17), at estimation and on replay.
*!
*! mindices and minchi2() (2026-12-02; spec Module 12, Modification indices): e(MI) from
*! dwlsmv_m11_mi, shown by dwlsmv_m11_mitab; tests/unit/test_mi_post.do.
*!
*! vce(cluster id [, jackknife nojackknife]) (spec Module 12, Clustered data): standard errors, T3 and
*! intervals for persons sampled in clusters. Any other vce() is refused. test_cluster.do, test_cluster_ref.do
*!
*! sort (0.11.0; spec Module 12, Sorted loadings): the printed loadings of an efa() fit by size,
*! dwlsmv_loadorder.mata; nothing stored changes; tests/unit/test_efa_sort.do.
*!
*! sem's estimation options (vce(), method(), ...) are refused, rc 198, and
*! level() is honoured (spec D10, 2026-10-05; test_dwlsmv_gaps.do G11, G12).
*! Help: dwlsmv.sthlp.
*!
*! standardized (D7 step 3, 2026-10-05; test_standardized.do): the table shows
*! g(theta) with delta-method SEs and the derived Theta rows, from e() alone
*! (dwlsmv_m11_std); nothing is stored.
*!
*! The coefficient table (release A, owner 2026-11-18) is the compact grouped table of
*! dwlsmv_m11_ctab.mata, for every fit but efa(): sections, the marker as "(marker)", user
*! constraints as "(constrained)", metric fixings and (at G > 1) level conventions omitted,
*! thresholds last; e() is never held or reposted; r(table) is returned (replay: the last
*! call). Run 2026-11-18 (tests/unit/test_ctab.do, suite).
*!
*! Spec Module 11, D1-D9. sem reads the model (D1, _dwlsmv_translate); dwlsmv
*! fits it. Return codes (D8a): Module 11's own refusals rc 198; a Stage 1
*! abort is caught under capture noisily, followed by the legend and the
*! pointer line, and rethrown as rc 3498; any later Mata abort is rethrown as
*! it is. A fit that does not converge (e(converged) = 0) is posted for inspection
*! without inference, whatever the fit (owner 2026-11-18; a covariate fit since
*! 2026-11-14): e(b), the last iterate, and e(Cns_b); no e(V), e(T3), e(p_T3) or fit
*! indices; the header and the table say so, the replay says the same, and
*! standardized is refused (rc 198).
*!
*! Release C, unit C6 (session 14, 2026-12-07): the interim refusal of a block inside a larger model is
*! lifted; e(rot), e(n_efa), the per-block names, the code-6 note, e(Cns) for the fixed outside parameters
*! and the display of the outside parameters (_dwlsmv_efaout), drafted by a read-only agent, executed under
*! StataMP 18 by the main session (tests/unit/test_esem_post.do, the suite).
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek
program dwlsmv, eclass
    version 16
    if replay() {
        if "`e(cmd)'" != "dwlsmv" error 301
        * a saved efa() fit from before 0.10.0 (owner, 2026-12-18, D11b): releases 0.3.0 to 0.9.0 all
        * post e(efa) and 0.10.0 never does, so it alone tells such a fit, whatever e(version) says.
        * The ONE deliberate read of a retired name: 0.10.0 cannot replay the 0.9.x layout correctly.
        if "`e(efa)'" != "" {
            display as error "These efa() results were made by dwlsmv `e(version)'."
            display as error "This version cannot read them: refit the model with the installed dwlsmv."
            exit 198
        }
        local zero `"`0'"'
        * nothresholds first: with THResholds declared in the same call, syntax takes nothresholds
        * as its negation and records neither (verified, StataMP 18, 2026-11-18)
        syntax [, NOTHResholds *]
        local 0 , `options'
        syntax [, STANDardized Level(cilevel) SE CI SORT THResholds MINDices MINChi2(string)]
        * an efa() fit posts e(n_efa) (0.10.0: e(efa) is retired, D11b)
        local isefa = !missing(e(n_efa))
        _dwlsmv_dispchk, isefa(`isefa') `se' `ci' `sort' `thresholds' `nothresholds'
        * standardized with efa() since release C, Gate H (2026-12-09; session 20): dwlsmv_m11_std
        * supplies the block's unposted psi_ff = 1 (derivation @sec-esem-std)
        if "`standardized'" != "" & "`e(covariates)'" != "" {
            display as error "standardized is not available with a covariate: the standardized solution of a model"
            display as error "conditional on `e(covariates)' has not been derived."
            exit 198
        }
        if "`standardized'" != "" & e(converged) == 0 {
            display as error "standardized is not available for a fit that did not converge: the estimates are"
            display as error "the last iterate, not a solution, and no inference is reported for them."
            exit 198
        }
        * modification indices (spec Module 12): the table is shown whenever e(MI) is posted
        local emats : e(matrices)
        local hasmi = (`: list posof "MI" in emats' > 0)
        * syntax also accepts "minchi2 (3)" and "level(90)minchi2(3)", so the pattern must too,
        * and the option's short forms minc(), minch() and minchi()
        local hasminchi = regexm(`"`zero'"', "[^a-zA-Z0-9_]minc(h|hi|hi2)?[ ]*\(")
        if !`hasmi' & ("`mindices'" != "" | `hasminchi') {
            local o = cond("`mindices'" != "", "mindices", "minchi2()")
            display as error "option `o' needs modification indices; the results in memory hold none (no e(MI))."
            display as error "Refit the model with the option mindices."
            exit 198
        }
        if `hasminchi' _dwlsmv_minchi `minchi2'
        _dwlsmv_header
        if `isefa' & "`standardized'" != "" {
            * the reason for a refusal (no e(V)) comes last, as at estimation
            capture noisily _dwlsmv_efastd, level(`level') `sort' `thresholds' `nothresholds'
            local tabrc = _rc
            if e(converged) != 0 _dwlsmv_nosereason
            if `tabrc' exit `tabrc'
        }
        else if `isefa' _dwlsmv_efatable, level(`level') `se' `ci' `sort' `thresholds' `nothresholds'
        else _dwlsmv_table, `standardized' level(`level') `thresholds' `nothresholds'
        _dwlsmv_clnote `standardized'
        if `hasmi' mata: dwlsmv_m11_mitab(strtoreal("`minchi2'"), `=c(linesize)')
        if `isefa' & "`standardized'" == "" _dwlsmv_nosereason
        exit
    }
    * the rotation-failure mark (owner 2026-11-18, option A; spec Module 12, Surface): a Mata external
    * dwlsmv_rotfail, set only on the geomin "no converged start" exit below, read by efacompare.
    * Dropped on entry to every estimation call (not on replay), so a mark never outlives the call
    * that set it
    capture mata: rmexternal("dwlsmv_rotfail")
    * the start-failure mark (0.10.0, D14e; owner 2026-12-25; spec Module 12, No usable start): 1 the start of
    * an efa() block cannot be computed, 2 Delta is rank deficient at it. The same rule; never both set
    capture mata: rmexternal("dwlsmv_startfail")
    * nothresholds is parsed on its own first (see the replay branch); `0' is kept for e(cmdline)
    local zero `"`0'"'
    syntax anything(name=paths equalok) [if] [in] [, NOTHResholds *]
    * several efa() blocks (release D, D10; spec Module 12, Surface (G-surface)): syntax keeps the
    * first efa() and passes the later ones through * in order (measured, StataMP 18, 2026-12-14 and
    * 2026-12-18; the Stata 16 milestone confirms it, D17), so the blocks are taken off one at a time
    * and numbered b1...bK in the order they appear. Each is namelist [, rotation() epsilon()]; an
    * unknown suboption is syntax's rc 198. What is left goes on to sem, which refuses an unknown
    * option at rc 198: no leftover option is silently accepted.
    * syntax clears if and in even when it does not declare them (measured, StataMP 18, 2026-12-18:
    * an if before the loop was empty after it), so both are kept aside first
    local ifq `"`if'"'
    local inq `"`in'"'
    local nefa 0
    local efalist
    local efau
    local rest `"`options'"'
    while 1 {
        local 0 , `rest'
        syntax [, EFA(string asis) *]
        local rest `"`options'"'
        if `"`efa'"' == "" continue, break
        local ++nefa
        local 0 `efa'
        * suboptions without names (efa(, epsilon(.001))) are syntax's rc 100: refused at 198
        capture syntax namelist(name=enames) [, ROTation(string) EPSilon(string)]
        if _rc == 100 {
            display as error "efa() needs the block's factor names, as in efa(F1 F2)."
            exit 198
        }
        syntax namelist(name=enames) [, ROTation(string) EPSilon(string)]
        local efarot`nefa' `"`rotation'"'
        local efaeps`nefa' `"`epsilon'"'
        local efalist = cond(`nefa' == 1, "`enames'", "`efalist' | `enames'")
        local efau `efau' `enames'
        local efanames`nefa' `enames'
    }
    local 0 `"`paths' `ifq' `inq' , `rest'"'
    syntax anything(name=paths equalok) [if] [in] ///
        [, METric(string) KEEPbound STANDardized Level(cilevel) ///
        VCE(string) METHod(string) ITERate(string) TECHnique(string) ///
        TOLerance(string) LTOLerance(string) NRTOLerance(string) NONRTOLerance ///
        FROM(string) STARTValues(string) STARTGrouping(string) NOIVSTart ///
        DIFficult GRoup(varname) INVariance(string) PARTIAL(string) ///
        GINVariant(string) ROTation(string) EPSilon(string) RSTarts(string) ///
        SE CI SORT THResholds MINDices MINChi2(string) *]
    local 0 `"`zero'"'
    * efa is the block list for Module 11 ("F1 F2 | F3 F4"; one block: its names, as before 0.10.0)
    local efa `"`efalist'"'

    * the values of metric() and invariance() can be shortened (spec Module 11, D2 and Short forms). The full name
    * replaces a short one here, before anything reads it: the checks below, _dwlsmv_translate, dwls_fit(),
    * e(metric) and e(invariance) see only full names. The numbers are the fewest letters accepted
    foreach m in marker unitvariance {
        if strlen("`metric'") >= 4 & strpos("`m'", "`metric'") == 1 local metric `m'
    }
    local i 0
    foreach m in configural thresholds metric scalar {
        local ++i
        local least : word `i' of 4 3 3 4
        if strlen(`"`invariance'"') >= `least' & strpos("`m'", `"`invariance'"') == 1 local invariance `m'
    }

    * display options (release A, owner 2026-11-17): se, ci and sort belong to efa(); thresholds and
    * nothresholds override the default for hiding or showing the threshold rows. rc 198, nothing run.
    local isefa = (`"`efa'"' != "")
    _dwlsmv_dispchk, isefa(`isefa') `se' `ci' `sort' `thresholds' `nothresholds'

    * modification indices (spec Module 12, Surface): every refusal rc 198 before anything is run
    local hasminchi = regexm(`"`0'"', "[^a-zA-Z0-9_]minc(h|hi|hi2)?[ ]*\(")
    if `hasminchi' & "`mindices'" == "" {
        display as error "minchi2() needs the option mindices; it filters the modification-index table."
        exit 198
    }
    if "`mindices'" != "" {
        if `hasminchi' _dwlsmv_minchi `minchi2'
        if `"`efa'"' != "" {
            display as error "mindices is not available with efa() in this version. No model was fitted."
            exit 198
        }
        if "`group'" != "" | `"`invariance'"' != "" {
            display as error "mindices is not available with group() or invariance() in this version."
            display as error "No model was fitted."
            exit 198
        }
    }

    * EFA with oblique geomin (0.3.0; spec section 5 Module 12, Surface,
    * 2026-10-29): one complete block, every refusal rc 198 before anything is
    * run. The block's own shape is checked on the canonical text below.
    if regexm(`"`0'"', "[, ]efa\( *\)") {
        display as error "efa() needs the block's factor names, as in efa(F1 F2)."
        exit 198
    }
    if `"`efa'"' == "" & `"`rotation'"' != "" {
        display as error "rotation() needs efa(); it sets the rotation of the efa() blocks."
        exit 198
    }
    if `"`efa'"' == "" & (`"`epsilon'"' != "" | `"`rstarts'"' != "") {
        display as error "epsilon() and rstarts() need efa(); they set the geomin rotation."
        exit 198
    }
    if `"`efa'"' != "" {
        * rotation() and epsilon() at top level and per block (G-surface): a block's value overrides
        * the top-level one, which is the default; rotation() absent at both levels is geomin, the only
        * rotation toward 1.0.0. efaeps is the epsilon each block uses, "." for release A's rule on the
        * block's own m; the rotation step takes the list (D12b).
        local efaeps
        forvalues k = 0/`nefa' {
            local r = cond(`k' == 0, `"`rotation'"', `"`efarot`k''"')
            if `"`r'"' != "" & `"`r'"' != "geomin" {
                display as error "rotation() must be geomin; it is the only rotation in this version."
                exit 198
            }
            local e = cond(`k' == 0, `"`epsilon'"', `"`efaeps`k''"')
            if `"`e'"' != "" {
                capture confirm number `e'
                if _rc | real(`"`e'"') <= 0 {
                    display as error "epsilon() must be a positive number."
                    exit 198
                }
            }
            if `k' > 0 {
                if `"`e'"' == "" local e = cond(`"`epsilon'"' == "", ".", `"`epsilon'"')
                local efaeps `efaeps' `e'
            }
        }
        * metric() is lifted (release C, Gate C B3): it scales outside factors only,
        * the block stays at unit variance (_dwlsmv_translate, efa())
        foreach o in group invariance partial ginvariant {
            if `"``o''"' != "" {
                display as error "option `o'() is not available with efa() in this version."
                display as error "No model was fitted."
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
    }

    * sem's estimation options would reach sem noestimate on dummy data and
    * change nothing, so a user asking for vce(cluster id) would get the DWLS
    * sandwich without a word: refused, rc 198 (decided 2026-10-05)
    * vce(cluster id [, jackknife nojackknife]) is dwlsmv's own; its parts come back as clustvar and cljk
    local clustvar
    local cljk -1
    if `"`vce'"' != "" {
        _dwlsmv_vce `vce'
        foreach o in keepbound mindices {
            if "``o''" != "" {
                display as error "`o' is not available with vce(cluster) in this version. No model was fitted."
                exit 198
            }
        }
    }
    foreach o in method iterate technique tolerance ltolerance nrtolerance ///
        nonrtolerance from startvalues startgrouping noivstart difficult {
        if `"``o''"' != "" {
            display as error "option `o' is not available with dwlsmv."
            display as error "It is a sem estimation option; dwlsmv estimates by DWLS and"
            display as error "does not use it."
            exit 198
        }
    }
    * the group surface (spec principle 4; decided 2026-10-10 and 2026-10-12),
    * every refusal rc 198 before anything is run, in this order
    if `"`partial'"' != "" {
        display as error "partial invariance is not available in this version."
        exit 198
    }
    if `"`ginvariant'"' != "" {
        display as error "option ginvariant() is not available with dwlsmv; use"
        display as error "invariance(configural|thresholds|metric|scalar). dwlsmv's invariance"
        display as error "levels are not sem's ginvariant() classes; see help dwlsmv."
        exit 198
    }
    if `"`invariance'"' != "" & "`group'" == "" {
        display as error "invariance() needs group(); it compares groups. No model was fitted."
        exit 198
    }
    if "`group'" != "" & `"`invariance'"' == "" {
        display as error "group() without invariance() is not available in this version."
        display as error "Specify invariance(configural), invariance(thresholds), invariance(metric)"
        display as error "or invariance(scalar). No model was fitted."
        exit 198
    }
    if `"`invariance'"' != "" {
        if !inlist(`"`invariance'"', "configural", "thresholds", "metric", "scalar") {
            display as error "invariance() must be configural, thresholds, metric or scalar."
            exit 198
        }
        if "`metric'" != "unitvariance" {
            display as error "invariance() requires metric(unitvariance) in this version; specify metric(unitvariance)."
            display as error "The invariance levels are defined with each factor's variance fixed at 1 in"
            display as error "group 1; the marker metric is not yet available with them. No model was fitted."
            exit 198
        }
    }
    if "`metric'" == "" local metric marker
    if !inlist("`metric'", "marker", "unitvariance") {
        display as error "metric() must be marker or unitvariance"
        exit 198
    }

    marksample touse, novarlist
    * a person without a cluster leaves the sample before anything is counted (CL13)
    if "`clustvar'" != "" markout `touse' `clustvar', strok
    local gvals
    if "`group'" != "" {
        * O13 (decided 2026-10-09, amended 2026-10-10): nonnegative integer
        * values; a string variable rc 109; missing values excluded listwise
        capture confirm numeric variable `group'
        if _rc {
            display as error "group variable `group' is a string variable; group() needs nonnegative"
            display as error "integer values. Create one with, e.g., egen newgrp = group(`group')"
            display as error "or encode `group', generate(newgrp)."
            exit 109
        }
        markout `touse' `group'
        capture assert `group' == floor(`group') & `group' >= 0 if `touse'
        if _rc {
            display as error "group variable `group' must take nonnegative integer values; recode it,"
            display as error "e.g. egen newgrp = group(`group')."
            exit 198
        }
        quietly levelsof `group' if `touse', local(gvals)
        if `: word count `gvals'' == 1 {
            display as error "group() has only one value in the estimation sample (`group' = `gvals')."
            display as error "No model was fitted."
            exit 198
        }
        local gopts group(`group') gvals(`gvals')
    }
    _dwlsmv_translate , paths(`paths') semopts(`options') metric(`metric') `gopts' efa(`efa')
    local canon    `"`r(canon)'"'
    local ind      `r(ind)'
    local semnames `r(semnames)'
    local cov      `r(cov)'
    local sofac    `r(sofac)'
    local endog    `r(endog)'
    if `"`efa'"' != "" & "`sofac'" != "" {
        * release B, B3.5: a second-order factor with efa() is refused before anything is built
        display as error "efa() is not available with a second-order factor (`sofac') in this version. No model was fitted."
        exit 198
    }
    if "`cov'" != "" {
        * a model conditional on a binary covariate (decisions 2026-11-13; owner's Stage 2 package 2026-11-14): standardized,
        * keepbound and efa() are refused (rc 198). keepbound is unavailable with a covariate: a boundary estimate (status 2)
        * is not treated as ordinary without a derivation of its consequences for estimation, admissibility, covariance and inference.
        if "`clustvar'" != "" {
            display as error "vce(cluster) is not available with a covariate (`cov') in this version. No model was fitted."
            exit 198
        }
        foreach o in standardized keepbound efa {
            if `"``o''"' != "" {
                display as error "`o' is not available with a covariate (`cov') in this version. No model was fitted."
                exit 198
            }
        }
    }
    * the metric the FIT runs under (dwlsmv_m11_fit): the user's, except with efa() (below)
    local fitmetric `metric'
    if `"`efa'"' != "" {
        mata: st_local("canon", dwlsmv_m11_efa_canon(`"`canon'"', `"`efa'"'))
        if `"`efamsg'"' != "" {
            display as error `"`efamsg'"'
            display as error "No model was fitted."
            exit 198
        }
        * release D, D13c: the role of each block, exogenous or predicted. sem's own reading decides: a block
        * whose every path is fixed at 0 has no beta line in the canonical text, yet its factors are endogenous
        * to sem and its covariances carry the names of disturbances, so it is predicted
        local efaroles
        forvalues k = 1/`nefa' {
            local bpred : list efanames`k' & endog
            local efaroles `efaroles' `=cond("`bpred'" != "", "predicted", "exogenous")'
        }
        * release C, unit C6 (session 14): a block inside a larger model (efaout 1) goes through the
        * rotation and the posting below, as a pure block does. The fit itself always runs at
        * unit variance (fitmetric): D11's marker recovery is never attempted with a block (spec
        * Gate C, Refusals), and metric() scales the OUTSIDE factors only, which _dwlsmv_translate has
        * already put into the canonical text. e(metric) is therefore unitvariance whatever metric()
        * says when every factor is in a block, for any number of blocks, also with a residual
        * covariance (which sets efaout 1; owner, 2026-12-20). With a factor outside the blocks it is
        * the user's metric(), and the header says which factors it scales.
        local fitmetric unitvariance
        if "`efaout'" != "1" local metric unitvariance
        * blocks that hold every factor: metric() has no outside factor to scale (D12b; K = 1, D15a)
        gettoken facline : canon, parse(";")
        if `: word count `facline'' == 1 + `: word count `efau'' local metric unitvariance
    }
    * a non-numeric indicator is Module 11's refusal, rc 198 (D8a; decided
    * 2026-10-05), not confirm's own rc
    capture confirm numeric variable `ind'
    if _rc {
        local crc = _rc
        local bad
        foreach v of local ind {
            capture confirm numeric variable `v'
            if _rc local bad `bad' `v'
        }
        display as error "indicators must be numeric; not numeric: `bad'"
        exit 198
    }
    markout `touse' `ind'
    * PROVISIONAL P5 (the owner has not confirmed): a covariate is numeric, takes only 0 and 1 in the
    * estimation sample, and takes both. The same listwise rule as the indicators (one complete-case
    * N). Stage 1 repeats the coding check at rc 3498 (dwlsmv_cx_check).
    if "`cov'" != "" {
        capture confirm numeric variable `cov'
        if _rc {
            display as error "the covariate `cov' must be numeric with the values 0 and 1. No model was fitted."
            exit 198
        }
        markout `touse' `cov'
        quietly count if `touse'
        local ncx = r(N)
        if `ncx' == 0 error 2000
        quietly count if `touse' & `cov' == 0
        local ncx0 = r(N)
        quietly count if `touse' & `cov' == 1
        local ncx1 = r(N)
        if `ncx0' + `ncx1' != `ncx' {
            display as error "the covariate `cov' must take only the values 0 and 1 (a binary covariate coded 0/1)."
            display as error "Recode it; the coding fixes the unit of its effect and the reported thresholds. No model was fitted."
            exit 198
        }
        if `ncx0' == 0 | `ncx1' == 0 {
            display as error "the covariate `cov' must take both the values 0 and 1 in the estimation sample; it is constant."
            display as error "A constant covariate has no estimable effect. No model was fitted."
            exit 198
        }
    }
    quietly count if `touse'
    if r(N) == 0 error 2000
    if "`group'" != "" {
        * the estimation sample is final only now: a group whose every
        * observation has a missing indicator is gone (O13 maps the values
        * in the estimation sample), so the values are read again
        quietly levelsof `group' if `touse', local(gvals2)
        if `: word count `gvals2'' == 1 {
            display as error "group() has only one value in the estimation sample (`group' = `gvals2')."
            display as error "No model was fitted."
            exit 198
        }
        if "`gvals2'" != "`gvals'" {
            local gvals `gvals2'
            _dwlsmv_translate , paths(`paths') semopts(`options') metric(`metric') ///
                group(`group') gvals(`gvals')
            local canon    `"`r(canon)'"'
            local semnames `r(semnames)'
        }
        if "`clustvar'" != "" mata: dwlsmv_cl_check("`touse'", "`clustvar'", "`group'", "`gvals'")
        * build step 3 (2026-10-12): D9 per group, the table checks before
        * any fit (F4 order), Stage 1 per group, the level and its fit
        local kb = ("`keepbound'" != "")
        mata: dwlsmv_m11_gsupport("`touse'", "`ind'", "`group'", "`gvals'")
        capture noisily mata: dwlsmv_m11_gcheck(`"`canon'"', "`invariance'", ///
            "`ind'", "`group'", "`gvals'")
        local rc = _rc
        if `rc' | "`gref'" == "1" {
            capture mata: dwlsmv_m11_clear()
            if `rc' exit `rc'
            exit 198
        }
        if "`clustvar'" == "" capture noisily mata: dwlsmv_m11_stage1_g(`kb')
        else capture noisily mata: dwlsmv_m11_stage1_g(0, "`touse'", "`clustvar'", "`group'", "`gvals'")
        local rc = _rc
        if `rc' {
            mata: dwlsmv_m11_legend("`ind'")
            display as error "dwlsmv's default differs from lavaan's and Mplus's here; see"
            display as error "help dwlsmv, section Comparison with lavaan and Mplus."
            if !`kb' {
                capture quietly mata: dwlsmv_m11_stage1_g(1)
                if !_rc {
                    if "`clustvar'" != "" _dwlsmv_clkb
                    else display as error "keep_bound = 1 above is the dwlsmv option keepbound."
                }
            }
            capture mata: dwlsmv_m11_clear()
            exit `rc'
        }
        if "`clustvar'" != "" {
            * the clusters left out one at a time, before the fit, so a failed deletion costs no wait
            capture noisily mata: dwlsmv_m11_cl_jack(`cljk', "`ind'", "`clustvar'", "`group'", "`gvals'")
            local rc = _rc
            if `rc' {
                capture mata: dwlsmv_m11_clear()
                exit `rc'
            }
        }
        * e(codes), the items' own values, which the fit recodes to 0, 1, ... (estat reliability, 0.11.0); after
        * Stage 1, which refuses an item with too many values
        tempname codes
        mata: dwlsmv_rel_codes("`touse'", "`ind'", "`group'", "`gvals'", "`codes'")
        mata: dwlsmv_m11_legend_note("`ind'", 1)
        capture noisily mata: dwlsmv_m11_fit_g(`"`canon'"', "`invariance'")
        local rc = _rc
        if `rc' {
            capture mata: dwlsmv_m11_clear()
            exit `rc'
        }
        * build step 4 (2026-10-12): posting (spec D5's multi-group
        * convention S4-1, S4-2; what each fit posts for the exemption; S4-3)
        tempname b V C K
        capture noisily mata: dwlsmv_m11_post_g(`"`canon'"', "`ind'", "`group'", ///
            "`gvals'", "`semnames'", "`b'", "`V'", "`C'", "`K'")
        local rc = _rc
        if `rc' {
            capture mata: dwlsmv_m11_clear()
            exit `rc'
        }
        * non-convergence is an inference boundary (owner 2026-11-18): the last iterate and the fixed
        * rows only (e(Cns_b); e(Cns) cannot be set without e(V)); no e(V), T3, p or fit indices
        if `converged' == 0 {
            ereturn post `b', esample(`touse') obs(`N')
            if `nfix' ereturn matrix Cns_b = `C'
        }
        else if `nfix' ereturn post `b' `V' `C', esample(`touse') obs(`N')
        else           ereturn post `b' `V', esample(`touse') obs(`N')
        ereturn matrix K = `K'
        ereturn matrix codes = `codes'
        ereturn scalar rank        = `rank'
        ereturn scalar df_T3       = `df'
        if `converged' != 0 {
            ereturn scalar T3          = `T3'
            ereturn scalar p_T3        = cond(`df' > 0, chi2tail(`df', `T3'), .)
            ereturn scalar rmsea_s     = `rmsea_s'
            ereturn scalar cfi_s       = `cfi_s'
            ereturn scalar tli_s       = `tli_s'
            ereturn scalar T3_b        = `T3_b'
            ereturn scalar df_T3_b     = `df_T3_b'
        }
        ereturn scalar converged   = `converged'
        ereturn scalar iterations  = `iterations'
        ereturn scalar bread_ratio = `bratio'
        if "`clustvar'" != "" {
            _dwlsmv_clpost, clustvar(`clustvar') jk(`cl_jk') eff(`cl_eff') j(`cl_J') jg(`cl_Jg') ///
                dfb(`cl_dfb') tunc(`cl_T3u') pu(`cl_pu')
        }
        ereturn local invariance "`invariance'"
        ereturn local metric     "`metric'"
        ereturn local recovery   "none"
        ereturn local indicators "`ind'"
        ereturn local cmdline    `"dwlsmv `0'"'
        ereturn local version    "0.11.0"
        // what difftest refits from at G > 1 (spec Module 12, 2026-10-31):
        // e(canon) and e(canon_configural) (dwlsmv_m11_post_g_e), the group
        // variable, keepbound, and the data signature over the indicators
        // and the group variable
        ereturn local groupvar   "`group'"
        ereturn local keepbound  "`keepbound'"
        signestimationsample `ind' `group' `clustvar'
        ereturn local estat_cmd  "dwlsmv_estat"
        ereturn local cmd        "dwlsmv"
        mata: dwlsmv_m11_post_g_e()

        _dwlsmv_header
        * a standardized refusal (O17) leaves the fit posted; notes and cleanup still run
        capture noisily _dwlsmv_table, `standardized' level(`level') `thresholds' `nothresholds'
        local tabrc = _rc
        _dwlsmv_clnote `standardized'
        mata: dwlsmv_m11_gnotes(`"`canon'"', "`ind'","`group'", "`gvals'")
        capture mata: dwlsmv_m11_clear()
        if `tabrc' exit `tabrc'
        exit
    }

    local kb = ("`keepbound'" != "")
    if "`clustvar'" != "" {
        mata: dwlsmv_cl_check("`touse'", "`clustvar'", "", "")
        capture noisily mata: dwlsmv_m11_stage1("`touse'", "`ind'", 0, "", "`clustvar'")
    }
    else capture noisily mata: dwlsmv_m11_stage1("`touse'", "`ind'", `kb', "`cov'")
    local rc = _rc
    if `rc' {
        mata: dwlsmv_m11_legend("`ind'")
        if "`cov'" == "" {
            display as error "dwlsmv's default differs from lavaan's and Mplus's here; see"
            display as error "help dwlsmv, section Comparison with lavaan and Mplus."
        }
        * only when keepbound would let the data through: Stage 1 rerun with
        * keep_bound = 1, quietly (decided 2026-10-04); not with a covariate
        if !`kb' & "`cov'" == "" {
            capture quietly mata: dwlsmv_m11_stage1("`touse'", "`ind'", 1)
            if !_rc {
                if "`clustvar'" != "" _dwlsmv_clkb
                else display as error "keep_bound = 1 above is the dwlsmv option keepbound."
            }
        }
        capture mata: dwlsmv_m11_clear()
        exit `rc'
    }

    if "`clustvar'" != "" {
        * the clusters left out one at a time, before the fit, so a failed deletion costs no wait
        capture noisily mata: dwlsmv_m11_cl_jack(`cljk', "`ind'", "`clustvar'", "", "")
        local rc = _rc
        if `rc' {
            capture mata: dwlsmv_m11_clear()
            exit `rc'
        }
    }

    * e(codes), as with several groups
    tempname codes
    mata: dwlsmv_rel_codes("`touse'", "`ind'", "", "", "`codes'")
    if "`cov'" == "" {
        mata: dwlsmv_m11_legend_note("`ind'", 0)
    }

    tempname b V C bnd
    local startfail
    capture noisily mata: dwlsmv_m11_fit(`"`canon'"', "`ind'", "`semnames'", ///
        "`b'", "`V'", "`C'", "`bnd'", "`fitmetric'", `=("`mindices'" != "")', `"`efa'"')
    local rc = _rc
    if `rc' & "`startfail'" != "" {
        * no usable start for the efa() loadings (spec 4.8, The start of an efa() block; owner, 2026-12-25):
        * nothing posted, no other start and no second attempt. Module 3 has already passed the model, so the
        * message is about the starting values only
        if `startfail' == 1 {
            display as error "No starting values could be computed for the efa() loadings from the items'"
            display as error "correlations."
        }
        else {
            display as error "The starting values computed for the efa() loadings cannot be used: at them"
            display as error "the model's parameters cannot be told apart (the Jacobian is rank deficient)."
            display as error "This can happen when an item, or every item, is uncorrelated with the others."
        }
        display as error "This concerns the starting values, not whether the model is identified."
        display as error "No results were posted."
        capture mata: dwlsmv_m11_clear()
        * the mark efacompare reads, set only here
        capture mata: dwlsmv_startfail = `startfail'
        exit 3498
    }
    if `rc' {
        * Module 3's message stays as it is (D8a); the remedy in the
        * command's terms for each factor left without a scale
        mata: st_local("unanc", dwlsmv_m11_unanchored(`"`canon'"'))
        while "`unanc'" != "" {
            gettoken one unanc : unanc, parse(";")
            if "`one'" == ";" continue
            gettoken fac y1 : one
            local y1 = strtrim("`y1'")
            if "`y1'" == "" {
                * a factor with no loading line (second-order): its scale is its variance
                display as error "Factor `fac' has no fixed scale: fix its variance with var(`fac'@1)."
                continue
            }
            display as error "Factor `fac' has no fixed scale: fix one of its loadings at 1,"
            display as error "e.g. (`fac' -> `y1'@1 ...), or specify metric(unitvariance)."
        }
        capture mata: dwlsmv_m11_clear()
        exit `rc'
    }

    if `"`efa'"' != "" {
        * rotated estimates; their covariance e(V) from release A (unit A5) unless withheld (A3.2, A3.4).
        * Release D, D12b: one path for every number of blocks K = nefa >= 1. efaeps holds each block's own
        * resolved epsilon ("." = Mplus's rule by that block's m); the Mata loop rotates the blocks in order
        * and fills lam<k>, phi<k> and info (rows b1...bK; column eps is the value each rotation used)
        tempname rb lam phi info
        capture mata: dwlsmv_m11_efa_rotate_mb("`b'", `"`canon'"', `"`efa'"', ///
            "`efaeps'", "`rstarts'", "`rb'", "`lam'", "`phi'", "`info'")
        local rc = _rc
        if `rc' & "`rot_stage'" != "rotate" {
            * not the rotation's non-convergence: show the real abort
            * (CLAUDE.md: capture hides it), rethrown as it is
            capture noisily mata: dwlsmv_m11_efa_rotate_mb("`b'", `"`canon'"', `"`efa'"', ///
                "`efaeps'", "`rstarts'", "`rb'", "`lam'", "`phi'", "`info'")
            _dwlsmv_efadrop, nblock(`nefa') stems(`lam' `phi')
            capture mata: dwlsmv_m11_clear()
            exit `rc'
        }
        if `rc' {
            * no converged start is an error (spec Module 12), explained in
            * the command's terms (the user's choice, 2026-10-29); nothing posted.
            * The failing block is rot_block; rot_inadm is a list, one 0/1 per block rotated so far, so
            * the failing block's entry is read, never the list (D12a)
            local ns = cond("`rstarts'" == "", 30, real("`rstarts'"))
            local iab : word `rot_block' of `rot_inadm'
            if `nefa' == 1 display as error "The geomin rotation did not converge from any of its `ns' starts."
            else {
                local bf = strtrim("`efanames`rot_block''")
                display as error "The geomin rotation of block b`rot_block' (`bf') did not converge"
                display as error "from any of its `ns' starts."
            }
            display as error "The unrotated fit " ///
                cond(`converged' == 1, "converged", "did not converge") ///
                cond("`iab'" == "1", " and is inadmissible (an indicator's communality exceeds 1)", "") "."
            display as error "This often means more factors than the data support: try fewer factors,"
            display as error "or more starts with rstarts(). No results were posted."
            _dwlsmv_efadrop, nblock(`nefa') stems(`lam' `phi')
            capture mata: dwlsmv_m11_clear()
            * option A (owner 2026-11-18): the mark efacompare reads, set after the clear (the clear
            * removes only the dwlsmv_m11_* externals, so the order is not load-bearing), only here
            capture mata: dwlsmv_rotfail = 1
            exit 3498
        }
        * through %21.0g text, as 0.9.x passed these numbers (locals), so one block's e(rot), e(crit) and the
        * epsilon its standard errors read are bit-identical to before (the K = 1 gate; without it gpnorm
        * differs in its last bits)
        mata: st_replacematrix("`info'", strtoreal(strofreal(st_matrix("`info'"), "%21.0g")))
        * release A (unit A5, spec Module 12 A3.2-A3.5, A3.13-A3.15): the covariance of the rotated
        * estimates, J ACOV_u J' at the GPA stall point, over every rotated e(b) column. No e(V) (the
        * rotated e(b) alone, A3.4) for an unrotated fit that did not converge or is inadmissible, for
        * the section 4.8 rank cut (A3.2), and for a degenerate critical point or a missing value.
        * nosec holds one numeric code per block, in block order (0 no problem in the block, 1 unconverged,
        * 2 inadmissible, 3 rank, 4 critical, 5 acov, 6 chart); hasnose is 1 when any is not 0, and then the
        * whole e(V) is withheld (G-degen). 1, 3 and 5 are the fit's and stand in every row; 2, 4 and 6 are
        * the block's own (owner, 2026-12-19, D12a)
        tempname Vr
        local nosec
        local rot_cond .
        forvalues k = 1/`nefa' {
            local iab : word `k' of `rot_inadm'
            if !inlist("`iab'", "0", "1") {
                display as error "dwlsmv: internal error, no admissibility entry for block b`k'."
                _dwlsmv_efadrop, nblock(`nefa') stems(`lam' `phi')
                capture mata: dwlsmv_m11_clear()
                exit 3498
            }
            local nosec `nosec' `=cond(`converged' == 0, 1, cond(`iab' == 1, 2, 0))'
        }
        local hasnose = (strtrim(subinstr("`nosec'", "0", "", .)) != "")
        if !`hasnose' {
            capture noisily mata: st_local("sest", strofreal(dwlsmv_m11_efa_se_mb("`b'", "`V'", ///
                `"`canon'"', "`rb'", "`lam'", "`phi'", "`Vr'", `"`efa'"', "`info'")))
            local rc = _rc
            * the statuses of dwlsmv_m11_efa_se_mb(), one per block, as e(rot)'s codes
            local nosec
            if !`rc' {
                forvalues k = 1/`nefa' {
                    local st : word `k' of `rot_se_status'
                    if "`st'" == "0" local nosec `nosec' 0
                    else if "`st'" == "1" local nosec `nosec' 3
                    else if "`st'" == "2" local nosec `nosec' 4
                    else if "`st'" == "3" local nosec `nosec' 5
                    else if "`st'" == "6" local nosec `nosec' 6
                    else {
                        display as error "dwlsmv: internal error, dwlsmv_m11_efa_se_mb() returned status `st' for block b`k'."
                        local rc 3498
                    }
                }
            }
            if `rc' {
                _dwlsmv_efadrop, nblock(`nefa') stems(`lam' `phi')
                capture mata: dwlsmv_m11_clear()
                exit `rc'
            }
            local hasnose = (strtrim(subinstr("`nosec'", "0", "", .)) != "")
        }
        if "`clustvar'" != "" & !`hasnose' {
            * vce(cluster): the same map applied to the person-level covariance gives the denominators of the
            * rotated estimates' design effects, and those their degrees of freedom (CL12, CL15)
            tempname Vu clnu
            capture noisily mata: st_local("sest", strofreal(dwlsmv_m11_efa_se_mb("`b'", "`cl_u'", ///
                `"`canon'"', "`rb'", "`lam'", "`phi'", "`Vu'", `"`efa'"', "`info'")))
            local rc = _rc
            if !`rc' & "`sest'" != "0" {
                display as error "dwlsmv: internal error, no person-level covariance of the rotated estimates."
                local rc 3498
            }
            if !`rc' {
                capture noisily mata: dwlsmv_m11_cl_df("`Vr'", "`Vu'", "`clnu'")
                local rc = _rc
            }
            if `rc' {
                _dwlsmv_efadrop, nblock(`nefa') stems(`lam' `phi')
                capture mata: dwlsmv_m11_clear()
                exit `rc'
            }
            local cl_dfb `clnu'
        }
        else local cl_dfb
        * rot_cond is not set when the status was decided before the bordered system
        if "`rot_cond'" == "" local rot_cond .
        * the fixed outside parameters (a marker at 1, an outside factor's variance at 1, a user
        * value) have exact zeros in e(V): their e(Cns) rows, in the ROTATED e(b)'s order, as the
        * non-efa branch posts them. None for a pure block, whose rotated e(b) has no fixed row.
        * Not posted without e(V) (e(Cns) cannot be set without it; the efa() table needs no e(Cns_b)).
        tempname Cr
        local ncr 0
        if !`hasnose' {
            _dwlsmv_efacns, bmat(`rb') vmat(`Vr') cmat(`Cr')
            local ncr = r(n)
        }
        * e(Ev) (release A, owner 2026-11-17): the eigenvalues of the sample polychoric/tetrachoric
        * correlation matrix, descending, 1 x p; read from Stage 1's s before dwlsmv_m11_clear(); properties(... eigen) is what screeplot checks (has_eprop)
        tempname ev
        capture noisily mata: dwlsmv_m11_efa_ev("`ev'")
        if _rc {
            local rc = _rc
            _dwlsmv_efadrop, nblock(`nefa') stems(`lam' `phi')
            capture mata: dwlsmv_m11_clear()
            exit `rc'
        }
        * release D, D13c: for a predicted block, psi<k> is the disturbance correlation matrix the rotation and
        * the standard errors used (e(Psi_b<k>)), and phi<k> becomes the derived total-factor matrix (e(Phi_b<k>)).
        * After dwlsmv_m11_efa_se_mb(), which reads phi<k> as the disturbance matrix
        tempname psi
        capture noisily mata: dwlsmv_m11_efa_total("`rb'", `"`canon'"', `"`efa'"', "`efaroles'", "`phi'", "`psi'")
        if _rc {
            local rc = _rc
            _dwlsmv_efadrop, nblock(`nefa') stems(`lam' `phi' `psi')
            capture mata: dwlsmv_m11_clear()
            exit `rc'
        }
        * e(rot) and e(crit): one row per (block, group), rows b1...bK, blank equation (one group). 0.10.0
        * names (spec Module 12, Names (G-api, P-a); D11b, D12b). cond is the one joint bordered matrix's
        * condition number, the same in every row (owner, 2026-12-19). e(crit): one column per scalar
        * criterion argument named for its option (geomin: epsilon), each block's own.
        tempname rotm critm onev nosev
        local rows
        local ncode : subinstr local nosec " " "\", all
        matrix `nosev' = (`ncode')
        matrix `onev' = J(`nefa', 1, `rot_cond')
        matrix `rotm' = `info'[1..., 1..6], `info'[1..., 8], `onev', `nosev'
        matrix `critm' = `info'[1..., 7]
        forvalues k = 1/`nefa' {
            local rows `rows' b`k'
            * block k's items, shared items included, in the item list's order: the rows of its rotated Lambda
            local blkitems`k' : rownames `lam'`k'
        }
        matrix colnames `rotm' = starts converged minima atbest Q gpnorm gap cond nose
        matrix rownames `rotm' = `rows'
        matrix colnames `critm' = epsilon
        matrix rownames `critm' = `rows'
        if !`hasnose' {
            if `ncr' ereturn post `rb' `Vr' `Cr', esample(`touse') obs(`N') properties(b V eigen)
            else         ereturn post `rb' `Vr', esample(`touse') obs(`N') properties(b V eigen)
        }
        else               ereturn post `rb', esample(`touse') obs(`N') properties(b eigen)
        ereturn matrix Ev        = `ev'
        ereturn matrix rot       = `rotm'
        ereturn matrix crit      = `critm'
        ereturn scalar n_efa = `nefa'
        forvalues k = 1/`nefa' {
            ereturn matrix Lambda_b`k' = `lam'`k'
            ereturn matrix Phi_b`k'    = `phi'`k'
            local role : word `k' of `efaroles'
            if "`role'" == "predicted" ereturn matrix Psi_b`k' = `psi'`k'
            ereturn local efa_b`k'        "`efanames`k''"
            ereturn local efa_items_b`k'  "`blkitems`k''"
            ereturn local efa_role_b`k'   "`role'"
            ereturn local criterion_b`k'  "geomin"
            ereturn local rotation_b`k'   "oblique"
            ereturn local crit_input_b`k' "raw"
            ereturn local rot_common_b`k' "common"
        }
    }
    else {
        if `converged' == 0 {
            // non-convergence is an inference boundary (owner 2026-11-18; covariate fits since 2026-11-14):
            // the last iterate as point estimates only. No e(V) (the sandwich at a non-solution is not
            // inference), as the EFA block posts e(b) only; e(Cns_b) (e(Cns) cannot be set without e(V))
            // is kept so that the table can mark the fixed parameters
            ereturn post `b', esample(`touse') obs(`N')
            if `nfix' ereturn matrix Cns_b = `C'   // e(Cns) is reserved: ereturn matrix refuses the name (rc 198, probed 2026-11-14)
        }
        else {
            if `nfix' ereturn post `b' `V' `C', esample(`touse') obs(`N')
            else      ereturn post `b' `V', esample(`touse') obs(`N')
        }
    }
    if "`cov'" == "" ereturn matrix bound = `bnd'
    ereturn matrix codes = `codes'
    // modification indices: only with mindices, and only for a converged fit (dwlsmv_m11_mi)
    local hasmi = ("`mi_m'" != "")
    if `hasmi' ereturn matrix MI = `mi_m'
    ereturn scalar rank       = `rank'
    ereturn scalar df_T3      = `df'
    // T3, p and the fit indices only for a converged fit (owner 2026-11-18), CFA or efa()
    if `converged' != 0 {
        ereturn scalar T3     = `T3'
        ereturn scalar p_T3   = cond(`df' > 0, chi2tail(`df', `T3'), .)
    }
    // fit indices, option A (family S, frozen 2026-10-21); printed by _dwlsmv_header.
    // Omitted, not posted as missing, for a conditional fit (decision 2026-11-13 (a)) and for a
    // fit that did not converge, with the baseline's T3 and df (2026-11-18): the header prints
    // them only when posted
    if "`cov'" == "" & `converged' != 0 {
        ereturn scalar rmsea_s    = `rmsea_s'
        ereturn scalar cfi_s      = `cfi_s'
        ereturn scalar tli_s      = `tli_s'
        ereturn scalar T3_b       = `T3_b'
        ereturn scalar df_T3_b    = `df_T3_b'
        // residual diagnostics, under the same rule (@sec-resid-diag SR5, 2026-11-22): SRMR and the
        // signed and normalized residual matrices; set by dwlsmv_m11_fit for a converged fit
        ereturn scalar srmr       = `srmr'
        ereturn matrix Resid      = `resid_m'
        ereturn matrix Nresid     = `nresid_m'
    }
    ereturn scalar converged  = `converged'
    ereturn scalar iterations = `iterations'
    // Module 10's ratios, stored and not printed (2026-10-07); no cutoff. A conditional fit posts all four,
    // as an ordinary one does (2026-11-15: Gamma's three, and the bread's once measured on production's
    // conditional Delta, "Yes, both"); posted whether or not the fit converged
    ereturn scalar gamma_ratio     = `gratio'
    ereturn scalar gamma_ratio_raw = `gratior'
    ereturn scalar gamma_rank      = `grank'
    ereturn scalar bread_ratio     = `bratio'
    if "`clustvar'" != "" {
        _dwlsmv_clpost, clustvar(`clustvar') jk(`cl_jk') eff(`cl_eff') j(`cl_J') jg(`cl_Jg') ///
            dfb(`cl_dfb') tunc(`cl_T3u') pu(`cl_pu')
    }
    ereturn local metric   "`metric'"
    ereturn local recovery "`recovery'"
    ereturn local indicators "`ind'"
    if "`cov'" != "" ereturn local covariates "`cov'"
    ereturn local cmdline  `"dwlsmv `0'"'
    // the release; must equal line 1 (test_dwlsmv_gaps.do G14, stage_release.ps1)
    ereturn local version  "0.11.0"
    // what difftest refits from (spec Module 12, D8d addition, 2026-10-23):
    // the canonical text as dwlsmv_m11_fit received it, keepbound, and the
    // data signature that check 2 tests with checkestimationsample
    ereturn local canon     `"`canon'"'
    ereturn local keepbound "`keepbound'"
    signestimationsample `ind' `cov' `clustvar'
    ereturn local estat_cmd "dwlsmv_estat"
    ereturn local cmd      "dwlsmv"

    _dwlsmv_header
    local tabrc 0
    if `"`efa'"' != "" & "`standardized'" != "" {
        * a refusal (no e(V)) leaves the fit posted; notes and cleanup still run
        capture noisily _dwlsmv_efastd, level(`level') `sort' `thresholds' `nothresholds'
        local tabrc = _rc
    }
    else if `"`efa'"' != "" _dwlsmv_efatable, level(`level') `se' `ci' `sort' `thresholds' `nothresholds'
    else {
        * standardized on a fit that did not converge is refused (rc 198); the fit stays posted and
        * the notes and cleanup still run, as at G > 1 (O17)
        capture noisily _dwlsmv_table, `standardized' level(`level') `thresholds' `nothresholds'
        local tabrc = _rc
    }
    _dwlsmv_clnote `standardized'
    if `hasmi' mata: dwlsmv_m11_mitab(strtoreal("`minchi2'"), `=c(linesize)')
    else if "`mindices'" != "" {
        if `converged' == 0 {
            display as text "Modification indices are not computed for a fit that did not converge;"
            display as text "e(MI) is not posted."
        }
        else if "`mi_why'" == "dim" {
            display as text "There are more modification-index candidates than a Stata matrix can have rows"
            display as text "(c(max_matdim) = " c(max_matdim) "); e(MI) is not posted."
        }
        else display as text "The model has no candidate for a modification index; e(MI) is not posted."
    }
    mata: dwlsmv_m11_notes()
    capture mata: dwlsmv_m11_clear()
    * why e(V) is withheld, after the category counts (owner, 2026-12-19); standardized on a fit that did
    * not converge has given its own reason
    if `"`efa'"' != "" & !("`standardized'" != "" & `converged' == 0) _dwlsmv_nosereason
    if `tabrc' exit `tabrc'
end

* vce(cluster id [, jackknife nojackknife]): puts the variable in the caller's clustvar and the choice in cljk (1, 0,
* or -1 when neither is given). nojackknife is parsed first: with both declared in one syntax call, nojackknife
* alone is recorded as neither (tools/probe_cluster_host.do, P4). Every other vce() is refused.
program _dwlsmv_vce
    gettoken type rest : 0, parse(" ,")
    local n = strlen(`"`type'"')
    if `n' < 2 | `"`type'"' != substr("cluster", 1, `n') {
        display as error `"vce(`0') is not available with dwlsmv."'
        display as error "Standard errors are the robust (sandwich) DWLS ones; for persons in clusters use"
        display as error "vce(cluster id). Sampling weights are planned for a later version."
        exit 198
    }
    local 0 `"`rest'"'
    syntax varname [, NOJACKknife *]
    * the next syntax call empties varlist
    local cv `varlist'
    local 0 , `options'
    syntax [, JACKknife]
    if "`jackknife'" != "" & "`nojackknife'" != "" {
        display as error "jackknife and nojackknife contradict each other; specify one."
        exit 198
    }
    c_local clustvar `cv'
    local j = cond("`jackknife'" != "", 1, cond("`nojackknife'" != "", 0, -1))
    c_local cljk `j'
end

* after a Stage 1 refusal with vce(cluster) that keepbound would avoid without it
program _dwlsmv_clkb
    display as error "keep_bound = 1 above is the dwlsmv option keepbound, which is not available with vce(cluster)."
end

* the stored results of vce(cluster) (spec Module 12, Output and stored results). dfb is empty for a fit without
* e(V); then e(df_b) and e(df_r) are not posted. T3 without the correction only for a converged fit
program _dwlsmv_clpost, eclass
    syntax , CLUSTVAR(varname) JK(integer) EFF(string) J(integer) JG(numlist) [DFB(string) TUNC(string) PU(string)]
    ereturn scalar N_clust     = `j'
    ereturn scalar N_clust_eff = `eff'
    ereturn scalar jackknife   = `jk'
    if `: word count `jg'' > 1 {
        tempname G K
        matrix `K' = e(K)
        matrix `G' = J(1, `: word count `jg'', .)
        local k 0
        foreach x of local jg {
            local ++k
            matrix `G'[1, `k'] = `x'
        }
        local gn : rownames `K'
        matrix colnames `G' = `gn'
        ereturn matrix N_clust_g = `G'
    }
    if e(converged) != 0 {
        ereturn scalar T3_unc   = `tunc'
        ereturn scalar p_T3_unc = `pu'
    }
    if "`dfb'" != "" {
        tempname m
        mata: st_numscalar("`m'", min(st_matrix("`dfb'")))
        ereturn scalar df_r = `m'
        ereturn matrix df_b = `dfb'
    }
    ereturn local vcetype  "Robust"
    ereturn local clustvar "`clustvar'"
    ereturn local vce      "cluster"
end

* _dwlsmv_cleff lname: puts e(N_clust_eff) as the output shows it in the caller's local lname; a number below 20
* that would be rounded to 20 is said in words, so that it never contradicts the warning
program _dwlsmv_cleff
    args lname
    local eff = strtrim("`: display %9.4g e(N_clust_eff)'")
    if e(N_clust_eff) < 20 - 1e-8 & real("`eff'") >= 20 local eff "just under 20"
    if e(N_clust_eff) >= 1000 local eff = strofreal(e(N_clust_eff), "%12.0fc")
    c_local `lname' "`eff'"
end

* the line above the tables of a fit with vce(cluster) and standard errors: the clusters and their effective
* number (owner, 2026-12-31). Right-aligned to column 78; what does not fit there goes on a second line. Widths in
* display columns, not bytes: a name may hold letters outside ASCII
program _dwlsmv_clhead
    local cln = strofreal(e(N_clust), "%12.0fc")
    _dwlsmv_cleff eff
    local is = cond("`eff'" == "just under 20", "", "= ")
    local a "(Std. err. adjusted for `cln' clusters in `e(clustvar)'"
    local b "effective number `is'`eff')"
    display
    if udstrlen("`a'; `b'") <= 78 {
        display as text _col(`=79 - udstrlen("`a'; `b'")') "(Std. err. adjusted for " as result "`cln'" ///
            as text " clusters in `e(clustvar)'; effective number `is'" as result "`eff'" as text ")"
    }
    else {
        display as text _col(`=max(1, 78 - udstrlen("`a'"))') "(Std. err. adjusted for " as result "`cln'" ///
            as text " clusters in `e(clustvar)';"
        display as text _col(`=79 - udstrlen("`b'")') "effective number `is'" as result "`eff'" as text ")"
    }
end

* the lines under the tables of a fit with vce(cluster); nothing for any other fit. From e() alone. Without
* standard errors there is no line above the tables, so the clusters are named here
program _dwlsmv_clnote
    args std
    if "`e(vce)'" != "cluster" exit
    local jk = e(jackknife)
    _dwlsmv_cleff eff
    local few = (e(N_clust_eff) < 20 - 1e-8)
    local how "from the sums over clusters, without the jackknife"
    if `jk' local how "by the jackknife, leaving out one cluster at a time"
    local tx
    local td "Each parameter has its own degrees of freedom (e(df_b))."
    if "`std'" != "" local td "The standardized estimates' t uses the smallest degrees of freedom, `=strtrim("`: display %9.4g e(df_r)'")' (e(df_r))."
    if e(df_r) < . local tx " Standard errors: `how'. `td'"
    if e(converged) != 0 & e(df_T3) > 0 local tx "`tx' T3 includes a correction for few clusters."
    local cl "The effective number of clusters is computed from the cluster sizes"
    if e(df_r) >= . local cl "Clusters: `=e(N_clust)' in `e(clustvar)'; effective number `eff', from the cluster sizes"
    if "`e(N_clust_g)'" != "" local cl "`cl' in the group where it is smallest"
    display
    _dwlsmv_para text "`cl'.`tx'"
    if `few' & e(converged) != 0 {
        local w "Warning: the effective number of clusters is below 20, so `=cond(e(df_r) < ., "standard errors and tests are", "T3 is")' less reliable."
        if !`jk' & e(df_r) < . local w "`w' Without the jackknife, standard errors are probably too small and difftest probably rejects too often."
        _dwlsmv_para text "`w'"
    }
    * at most sum(J_g - 1) restrictions can be tested at once (CL5)
    local g 1
    if "`e(invariance)'" != "" {
        tempname K
        matrix `K' = e(K)
        local g = rowsof(`K')
    }
    local m = e(N_clust) - `g'
    if e(df_r) < . & e(rank) > `m' {
        _dwlsmv_para text "Note: the model has `=e(rank)' free parameters and only `m' degrees of freedom between clusters, so test can check at most `m' restriction`=cond(`m' == 1, "", "s")' at once."
    }
end

* minchi2(#), the display filter of the modification-index table: one number, 0 or larger
program _dwlsmv_minchi
    capture confirm number `0'
    local bad = (_rc != 0)
    if !`bad' {
        local x = real("`0'")
        if `x' < 0 | `x' >= . local bad 1
    }
    if `bad' {
        display as error "minchi2() must be a number that is 0 or larger."
        exit 198
    }
end

* EFA (0.3.0, Unit 6; standard errors from release A, unit A5): rotated loadings and factor
* correlations; from e() alone, so replay works. Release A display (owner 2026-11-17, revising
* A3.6's SE/z/p/CI columns): by default the two matrices only, no standard errors, intervals or
* threshold rows, and one line saying e(V) is posted. Option se adds the standard-error matrices;
* option ci puts a bracketed Wald interval at level() beside each estimate (a grouped long table
* when m is too wide for the line); either prints the caveat of A3.1. thresholds / nothresholds:
* the threshold rows of e(b), hidden by default. Without e(V) (a nose code in e(rot), A3.2, A3.4): the two
* matrices and no standard errors; one line in the header says so and the reason comes last (_dwlsmv_nosereason).
* The wording of the caveat, the minima and tie notes and the no-SE reasons is A7's (owner 2026-11-18).
* standardized with efa() (release C, Gate H, session 20): the standardized table replaces the
* rotated matrices, as it replaces the coefficient table of any other fit, under the rotation line.
* It needs e(V): without it (a nose code in e(rot); a fit that did not converge) it is refused, rc 198.
* 0.10.0 (D11b, D12b; spec Module 12, Names (G-api, P-a)): the rotation results of every block, read by
* row name b<k> and column name from e(rot) and e(crit), never by position. Release A's aliases (e(rot_*),
* e(rot_nose), e(efa), e(rotation), e(Lambda), e(Phi)) are retired. With several blocks, every title and
* note names its block. The owner's display review of 2026-12-19 changed the one-block output too: docs/decisions.md.
* _dwlsmv_rotget lname k col: puts e(rot)'s entry (row b<k>, column col) in the caller's local lname; with
* col epsilon, e(crit)'s. An absent row or column is an internal error (el() and colnumb() would give
* missing, with no error).
program _dwlsmv_rotget
    args lname k col
    tempname R
    local src = cond("`col'" == "epsilon", "crit", "rot")
    matrix `R' = e(`src')
    local i = rownumb(`R', "b`k'")
    local j = colnumb(`R', "`col'")
    if missing(`i') | missing(`j') {
        display as error "dwlsmv: e(`src') has no entry `col' for block b`k'."
        exit 3498
    }
    local v = `R'[`i', `j']
    c_local `lname' `v'
end

* _dwlsmv_noseword lname [k]: the word of block k's numeric nose code in e(rot) (0: empty; 1 unconverged,
* 2 inadmissible, 3 rank, 4 critical, 5 acov, 6 chart). Without k, the FIT's: empty only when every block's
* code is 0, else the first nonzero block's word. No reader takes one block's code for the fit's: any
* nonzero code withholds the whole e(V).
program _dwlsmv_noseword
    args lname k
    local w ""
    local k1 = cond("`k'" == "", 1, real("`k'"))
    local k2 = cond("`k'" == "", e(n_efa), real("`k'"))
    forvalues i = `k1'/`k2' {
        _dwlsmv_rotget c `i' nose
        if `c' != 0 & "`w'" == "" local w : word `c' of unconverged inadmissible rank critical acov chart
    }
    c_local `lname' `w'
end

* the rotation settings, from e(crit) and e(rot), after the caller's lead-in (lead, e.g. "Rotation")
program _dwlsmv_rotline
    args k lead
    foreach s in epsilon starts converged {
        _dwlsmv_rotget `s' `k' `s'
    }
    display as text "`lead': geomin, oblique (epsilon = " as result `epsilon' ///
        as text ", " as result `starts' as text " starts, " ///
        as result `converged' as text " converged)"
end

* _dwlsmv_rotsame lname kname: lname is 1 when every block with m >= 2 has the same epsilon, starts and
* converged starts, so one line says it for all (owner, 2026-12-19, display review 1), else 0. kname: the
* blocks with m >= 2, a list of numbers (empty when every block has one factor)
program _dwlsmv_rotsame
    args lname kname
    local same 1
    local ks
    forvalues k = 1/`=e(n_efa)' {
        if `: word count `e(efa_b`k')'' < 2 continue
        foreach s in epsilon starts converged {
            _dwlsmv_rotget `s' `k' `s'
            if "`ks'" == "" local `s'0 ``s''
            else if ``s'' != ``s'0' local same 0
        }
        local ks `ks' `k'
    }
    c_local `lname' `same'
    c_local `kname' `ks'
end

* the matrices lam<k>, phi<k> that the rotation loop creates under a tempname stem are not temporary
* names themselves: dropped here on every exit that does not post them
program _dwlsmv_efadrop
    syntax , NBLOCK(integer) STEMS(string)
    foreach s of local stems {
        forvalues k = 1/`nblock' {
            capture matrix drop `s'`k'
        }
    }
end

* a paragraph at most 80 columns wide (narrower on a narrower line), color text or error
program _dwlsmv_para
    args color txt
    display as `color' "{p 0 4 0 `=min(80, c(linesize))'}" `"`txt'"' "{p_end}"
end

program _dwlsmv_efastd
    syntax [, NOTHResholds *]
    local 0 , `options'
    syntax [, Level(cilevel) SORT THResholds]
    local K = e(n_efa)
    display
    if `K' == 1 _dwlsmv_rotline 1 "Rotation"
    else {
        * the table has no block headings, so the blocks and their factors are listed once here
        local bl
        forvalues k = 1/`K' {
            local fk "`e(efa_b`k')'"
            local one = cond("`e(efa_role_b`k')'" == "predicted", "; predicted", "") + cond(`: word count `fk'' == 1, "; one factor, no rotation", "")
            local bl "`bl'`=cond(`k' > 1, ", ", "")'b`k' (`fk'`one')"
        }
        _dwlsmv_para text "Blocks: `bl'"
        _dwlsmv_rotsame same ks
        if `same' & `: word count `ks'' > 1 _dwlsmv_rotline `: word 1 of `ks'' "Rotation per block"
        else {
            foreach k of local ks {
                _dwlsmv_rotline `k' "Rotation, block b`k'"
            }
        }
    }
    _dwlsmv_noseword nosew
    if "`nosew'" != "" & e(converged) != 0 {
        * the reason follows, in plain words, from _dwlsmv_nosereason (the last thing printed)
        display as error "standardized is not available for this fit: it needs standard errors, and"
        display as error "they could not be computed."
        exit 198
    }
    _dwlsmv_table, standardized level(`level') `sort' `thresholds' `nothresholds'
    if e(converged) != 0 {
        display as text "Standard errors are conditional on the selected rotation;"
        display as text "see help dwlsmv##esemstd."
        _dwlsmv_minnote 1
    }
end

* The multiple-minima note of every affected block (A3.3; one per block and naming it, never one joint
* count, since the joint solutions are the product of the blocks' minima: owner, 2026-12-14). hasv: 1 when
* standard errors exist. Shared by the rotated matrices and the standardized table (owner, 2026-12-19). A
* one-factor block has nothing to select; with several blocks its heading says so.
program _dwlsmv_minnote
    args hasv
    local K = e(n_efa)
    local any 0
    forvalues k = 1/`K' {
        * read by name; a missing count would read as > 1, so it is refused, not displayed
        _dwlsmv_rotget minima `k' minima
        if missing(`minima') {
            display as error "dwlsmv: e(rot) has no minima count for block b`k'."
            exit 3498
        }
        if `minima' <= 1 continue
        local any 1
        _dwlsmv_rotget atbest `k' atbest
        _dwlsmv_rotget gap `k' gap
        local lead = cond(`K' > 1, "Block b`k': the rotation", "The rotation")
        display as text "`lead' found " as result `minima' as text " distinct minima; " ///
            as result `atbest' as text " of the converged starts"
        display as text "reached the reported one (criterion gap to the next " ///
            as result strtrim("`: display %9.2e `gap''") as text ")."
    }
    if `any' & `hasv' {
        if `K' == 1 display as text "Standard errors are conditional on the reported minimum and differ between"
        else        display as text "Standard errors are conditional on the reported minima and differ between"
        display as text "minima."
    }
end

program _dwlsmv_efatable
    syntax [, NOTHResholds *]
    local 0 , `options'
    syntax [, Level(cilevel) SE CI SORT THResholds]
    _dwlsmv_thrshow, `thresholds' `nothresholds'
    local showthr = r(show)
    tempname L P SL SP b V VD DL DP LS SS
    local dl
    local dp
    local st = cond("`sort'" != "", ", sorted", "")
    local K = e(n_efa)
    _dwlsmv_noseword nosew
    capture confirm matrix e(V)
    * no e(V) to use when the fit did not converge (owner 2026-11-18), also when e(converged) is set by hand
    local hasv = (_rc == 0 & "`nosew'" == "" & e(converged) != 0)
    local wantse = ("`se'" != "")
    local wantci = ("`ci'" != "")
    if `hasv' & (`wantse' | `wantci') {
        * plain copies, so the Mata routine reads names it can rely on
        matrix `b' = e(b)
        matrix `V' = e(V)
    }
    * Layout with several blocks (owner, 2026-12-19, display review): one rotation line when the blocks with
    * m >= 2 share their settings, else one under each block's heading. The heading has the block's factors,
    * says "one factor, no rotation" (then no settings and no 1 x 1 correlation table), and carries a short
    * flag when the block's own code withholds the standard errors. With one block there is no heading
    local same 1
    local ks 1
    if `K' > 1 _dwlsmv_rotsame same ks
    local shared = (`K' > 1 & `same' & `: word count `ks'' > 1)
    if `shared' {
        display
        _dwlsmv_rotline `: word 1 of `ks'' "Rotation per block"
    }
    forvalues k = 1/`K' {
        local ib = cond(`K' > 1, ", block b`k'", "")
        matrix `L' = e(Lambda_b`k')
        * a predicted block (release D, D13c): the matrix shown, with its standard errors, is that of the
        * disturbances, which its rotation sets; the derived total-factor matrix is in e(Phi_b<k>) only
        local pred = ("`e(efa_role_b`k')'" == "predicted")
        if `pred' matrix `P' = e(Psi_b`k')
        else      matrix `P' = e(Phi_b`k')
        local ptl = cond(`pred', "Disturbance correlations", "Factor correlations")
        local psl = cond(`pred', "disturbance correlations", "factor correlations")
        local onef = (`K' > 1 & colsof(`L') == 1)
        local tl = cond(`onef', "Loadings", "Rotated loadings")
        local sl = cond(`onef', "loadings", "rotated loadings")
        display
        if `K' > 1 _dwlsmv_blkhead `k'
        if !`shared' & !`onef' _dwlsmv_rotline `k' "Rotation"
        if `hasv' & (`wantse' | `wantci') {
            mata: dwlsmv_m11_efa_semat("`b'", "`V'", "`L'", "`SL'", "`SP'")
            if "`e(vce)'" == "cluster" {
                * each entry's df, laid out by the same routine, which takes the root of a diagonal
                mata: st_matrix("`VD'", diag(st_matrix("e(df_b)"):^2))
                mata: dwlsmv_m11_efa_semat("`b'", "`VD'", "`L'", "`DL'", "`DP'")
                local dl df(`DL')
                local dp df(`DP')
            }
        }
        * sort (0.11.0): sorted copies for matlist; _dwlsmv_efaci orders its own rows, from the unsorted ones
        matrix `LS' = `L'
        local ssn
        if `hasv' & `wantse' {
            matrix `SS' = `SL'
            local ssn `SS'
        }
        if "`sort'" != "" mata: dwlsmv_loadsort("`LS'", "`ssn'")
        if `hasv' & `wantci' {
            _dwlsmv_efaci `L', se(`SL') `dl' level(`level') title("`tl'`ib'`st'") `sort'
            if !`onef' _dwlsmv_efaci `P', se(`SP') `dp' level(`level') title("`ptl'`ib'") phi `=cond(`pred', "disturbance", "")'
        }
        else {
            matlist `LS', title("`tl'`ib'`st'") format(%9.3f) border(rows) lines(oneline)
            if !`onef' matlist `P', title("`ptl'`ib'") format(%9.3f) border(rows) lines(oneline)
        }
        if `hasv' & `wantse' {
            matlist `SS', title("Standard errors of the `sl'`ib'`st'") format(%9.3f) border(rows) lines(oneline)
            if !`onef' matlist `SP', title("Standard errors of the `psl'`ib'") format(%9.3f) border(rows) lines(oneline)
        }
        if `pred' {
            if `K' == 1 local who "The block"
            else        local who "Block b`k'"
            if `onef' _dwlsmv_para text "`who' is predicted: its factor's disturbance variance is fixed at 1; its total variance is in e(Phi_b`k')."
            else      _dwlsmv_para text "`who' is predicted: its disturbance variances are fixed at 1, and the correlations shown are those of the disturbances. The total variances and covariances of its factors are in e(Phi_b`k')."
        }
    }
    if `hasv' & (`wantse' | `wantci') {
        * A3.1 and A3.6: one caveat for every rotated estimate (A7 wording, owner 2026-11-18, variant S)
        display as text "Standard errors of the rotated estimates are a local first-order approximation,"
        display as text "conditional on the selected rotation. Their accuracy depends on how far a"
        display as text "loading is from zero relative to sqrt(epsilon), and on N. In simulation,"
        display as text "intervals for some loadings near zero covered well below the nominal level."
        display as text "See {help dwlsmv##efase:help dwlsmv}, Remarks on rotated standard errors."
    }
    else if `hasv' {
        display as text "The covariance of the rotated estimates is posted in e(V), so lincom and test"
        display as text "can use it; options se and ci display standard errors and Wald intervals."
        * the caveat also where e(V) is offered without se or ci (owner 2026-11-18)
        display as text "They are approximate, least accurate near zero; see {help dwlsmv##efase:help dwlsmv}."
    }
    else if `wantse' | `wantci' {
        display as text "Options se and ci need e(V), which is not posted for this fit."
    }
    * release C, unit C6: the parameters that are neither a block loading (above), a block-block
    * covariance (above) nor a threshold; nothing for a pure block
    _dwlsmv_efaout, level(`level')
    if `showthr' _dwlsmv_efathr, level(`level')
    * no threshold note on efa() output (owner veto, 2026-11-18): thresholds alone adds the table.
    _dwlsmv_minnote `hasv'
    * A3.7 revisited (owner 2026-11-18): name a tie on the column-ordering statistic and the key that
    * decided it (spec Module 12), block by block. Computed from e(Lambda_b<k>) and e(Phi_b<k>), for a predicted
    * block e(Psi_b<k>): its keys read the disturbance correlations (D13b, D13c). A7 wording
    * (owner 2026-11-18); the pointer to the help once, after the last tying pair.
    local anytie 0
    tempname tk
    forvalues k = 1/`K' {
        local nt = colsof(e(Lambda_b`k')) - 1
        if `nt' == 0 continue
        local pred = ("`e(efa_role_b`k')'" == "predicted")
        local pm = cond(`pred', "Psi", "Phi")
        mata: st_matrix("`tk'", dwlsmv_geomin_tiekeys(st_matrix("e(Lambda_b`k')"), st_matrix("e(`pm'_b`k')")))
        local fn : colnames e(Lambda_b`k')
        local fac = cond(`K' > 1, "Block b`k': factors", "Factors")
        forvalues j = 1/`nt' {
            local key = `tk'[1, `j']
            if `key' != 1 {
                local anytie 1
                local a : word `j' of `fn'
                local b2 : word `=`j'+1' of `fn'
                display as text "`fac' `a' and `b2' tie on the statistic that orders the factors."
                if `key' == 2 display as text "They are ordered by the sum of squared loadings, larger first."
                else if `key' == 3 display as text "They are ordered by their loadings item by item, larger first."
                else if `key' == 4 display as text "They are ordered by their `=cond(`pred', "disturbance", "factor")' correlations; their loadings are identical."
                else if `pred' display as text "Their loadings and disturbance correlations are identical."
                else {
                    * with paths or covariances to factors outside the block the order is not immaterial (owner, 2026-12-22)
                    _dwlsmv_blkout bo `k'
                    if `bo' {
                        display as text "Their loadings and correlations are identical. The order decides which of the"
                        display as text "two names carries which path or covariance with factors outside the block."
                    }
                    else display as text "Their loadings and correlations are identical, so the order changes no estimate."
                }
            }
        }
    }
    if `anytie' {
        display as text "See {help dwlsmv##efaorder:help dwlsmv}, Remarks on the order of the factors."
    }
    if `K' > 1 {
        * one bordered matrix for all blocks, so one number, said to be joint (owner, 2026-12-19, D12a)
        _dwlsmv_rotget cnd 1 cond
        if !missing(`cnd') {
            display as text "Condition number of the bordered matrix, joint for all blocks: " as result strtrim("`: display %9.2e `cnd''") as text "."
        }
    }
    if e(df_T3) == 0 {
        display as text "With df = 0 the model fits exactly; T3 and the fit indices are not informative."
    }
end

* c_local `name' = 1 when a factor of exogenous block k has a path or covariance with a factor outside the block, else 0.
* Read from e(b): a path is [to]from with a factor as its equation, a covariance /cov(a,b). One fixed at zero (blocks or
* factors declared uncorrelated) has no entry in e(b), and it is the same whichever name carries it, so it does not count.
program _dwlsmv_blkout
    args name k
    local fk "`e(efa_b`k')'"
    local ind "`e(indicators)'"
    tempname b
    matrix `b' = e(b)
    local eqs : coleq `b'
    local nms : colnames `b'
    local out 0
    forvalues j = 1/`=colsof(`b')' {
        local x : word `j' of `eqs'
        local z : word `j' of `nms'
        if "`x'" == "/" {
            if !regexm("`z'", "^cov\(([^,]+),([^)]+)\)$") continue
            local x = regexs(1)
            local z = regexs(2)
        }
        else if substr("`x'", 1, 1) == "/" continue
        else if `: list x in ind' continue
        if `: list x in fk' + `: list z in fk' == 1 local out 1
    }
    c_local `name' `out'
end

* the heading of block k (several blocks only): its factors, "one factor, no rotation", and the flag of the
* block's OWN code (2, 4, 6); a fit-level code (1, 3, 5) is in every row and flags no block
program _dwlsmv_blkhead
    args k
    local fk "`e(efa_b`k')'"
    local t
    if "`e(efa_role_b`k')'" == "predicted" local t "predicted"
    if `: word count `fk'' == 1 local t "`t'`=cond("`t'" != "", "; ", "")'one factor, no rotation"
    _dwlsmv_noseword w `k'
    local flag
    if "`w'" == "inadmissible" local flag "a communality exceeds 1 (see the end)"
    else if "`w'" == "critical" local flag "degenerate rotation (see the end)"
    else if "`w'" == "chart" local flag "singular anchor items (see the end)"
    if "`flag'" != "" & "`t'" != "" local t "`t'; "
    local color = cond("`flag'" == "" | "`w'" == "chart", "text", "error")
    _dwlsmv_para `color' "Block b`k' (`fk')`=cond("`t'`flag'" != "", ": ", "")'`t'`flag'"
end

* Display options (release A, owner 2026-11-17). se and ci belong to efa(): an ordinary fit's
* coefficient table already carries standard errors and intervals. thresholds and nothresholds
* contradict each other. Every refusal is rc 198, as Module 11's (D8a).
program _dwlsmv_dispchk
    syntax [, NOTHResholds *]
    local 0 , `options'
    syntax , ISEFA(integer) [SE CI SORT THResholds]
    if "`thresholds'" != "" & "`nothresholds'" != "" {
        display as error "thresholds and nothresholds contradict each other; specify one."
        exit 198
    }
    if `isefa' == 0 & ("`se'" != "" | "`ci'" != "") {
        display as error "options se and ci belong to efa(): the coefficient table already shows"
        display as error "standard errors and intervals for an ordinary fit."
        exit 198
    }
    if `isefa' == 0 & "`sort'" != "" {
        display as error "option sort belongs to efa(): it orders the rotated loadings by size."
        exit 198
    }
end

* Whether the threshold rows are shown (r(show)): thresholds shows, nothresholds hides; with neither,
* shown only when invariance() constrains them across groups (thresholds, metric, scalar), hidden
* otherwise. An EFA fit never has e(invariance), so its default is hidden.
program _dwlsmv_thrshow, rclass
    syntax [, NOTHResholds *]
    local 0 , `options'
    syntax [, THResholds]
    if "`thresholds'" != "" & "`nothresholds'" != "" {
        display as error "thresholds and nothresholds contradict each other; specify one."
        exit 198
    }
    local show 0
    if "`thresholds'" != "" local show 1
    else if "`nothresholds'" == "" & inlist("`e(invariance)'", "thresholds", "metric", "scalar") local show 1
    return scalar show = `show'
end

program _dwlsmv_thrnote
    display as text "Thresholds are not shown; the option thresholds shows them (they are in e(b))."
end

* Release C, unit C6: the e(Cns) rows of the fixed parameters of a matrix pair. A fixed parameter has an exact
* zero on its diagonal of V (dwlsmv_m11_efa_se(): "V rows are zero"), so the rows are read from V, in b's own
* order; each row is a unit vector with the parameter's value in the last column, the layout dwlsmv_m11_fit()
* gives the non-efa branch. Creates cmat only when there is a row. r(n): the number of rows.
program _dwlsmv_efacns, rclass
    syntax , BMAT(name) VMAT(name) CMAT(name)
    local kr = colsof(`bmat')
    local kc = `kr' + 1
    local zl
    forvalues j = 1/`kr' {
        if `vmat'[`j', `j'] == 0 local zl `zl' `j'
    }
    local n : word count `zl'
    if `n' {
        matrix `cmat' = J(`n', `kc', 0)
        local i 0
        foreach j of local zl {
            local ++i
            matrix `cmat'[`i', `j'] = 1
            matrix `cmat'[`i', `kc'] = `bmat'[1, `j']
        }
        mata: st_matrixcolstripe("`cmat'", st_matrixcolstripe("`bmat'") \ ("", "_r"))
    }
    return scalar n = `n'
end

* Release C, unit C6: the parameters of an efa() fit that e(Lambda_b<k>), e(Phi_b<k>) and the threshold table do not show:
* every loading of an outside item or factor (a shared item's outside loading included), every path from or
* between factors, the covariances of a block with outside factors or with another block, the outside variances and covariances,
* the residual covariances. Chosen by name from e(b): a threshold (equation "/y:" ...), a loading of a block
* factor on an item (the rows of e(Lambda_b<k>)) and a covariance of two factors of ONE block (e(Phi_b<k>)) are not shown here.
* A pure block has no other column, so nothing is printed. With e(V): a coefficient table through
* ereturn display, a fixed parameter marked by its e(Cns) row; without: point estimates only. Display only.
program _dwlsmv_efaout
    syntax [, Level(cilevel)]
    tempname b V ob oV oC oD hold
    local clus = ("`e(vce)'" == "cluster")
    matrix `b' = e(b)
    local eqs : coleq `b'
    local nms : colnames `b'
    local ind "`e(indicators)'"
    local K = e(n_efa)
    local blk
    forvalues i = 1/`K' {
        local blk `blk' `e(efa_b`i')'
    }
    local k = colsof(`b')
    local sel
    forvalues j = 1/`k' {
        local eq : word `j' of `eqs'
        local nm : word `j' of `nms'
        if substr("`eq'", 1, 1) == "/" & "`eq'" != "/" continue
        if `: list eq in ind' & `: list nm in blk' continue
        if "`eq'" == "/" {
            if regexm("`nm'", "^cov\(([^,]+),([^)]+)\)$") {
                local ca = regexs(1)
                local cz = regexs(2)
                * two disturbances, cov(e.F3,e.F4) (a predicted block, or an endogenous outside factor)
                if substr("`ca'", 1, 2) == "e." local ca = substr("`ca'", 3, .)
                if substr("`cz'", 1, 2) == "e." local cz = substr("`cz'", 3, .)
                * a covariance inside one block is in its e(Phi_b<k>) or e(Psi_b<k>); one between two blocks is shown here
                local within 0
                forvalues i = 1/`K' {
                    local bi "`e(efa_b`i')'"
                    if `: list ca in bi' & `: list cz in bi' local within 1
                }
                if `within' continue
            }
        }
        local sel `sel' `j'
    }
    local nsel : word count `sel'
    if `nsel' == 0 exit
    local ttl "Parameters outside the block"
    if `K' > 1 local ttl "Parameters outside the blocks"
    local ttx "(paths, outside loadings, covariances, residual covariances)"
    local jl = subinstr(strtrim("`sel'"), " ", ",", .)
    mata: st_matrix("`ob'", st_matrix("`b'")[1, (`jl')])
    mata: st_matrixcolstripe("`ob'", st_matrixcolstripe("`b'")[(`jl'), .])
    _dwlsmv_noseword nosew
    capture confirm matrix e(V)
    local hasv = (_rc == 0 & "`nosew'" == "" & e(converged) != 0)
    if `hasv' {
        matrix `V' = e(V)
        mata: st_matrix("`oV'", st_matrix("`V'")[(`jl'), (`jl')])
        mata: st_matrixcolstripe("`oV'", st_matrixcolstripe("`b'")[(`jl'), .])
        mata: st_matrixrowstripe("`oV'", st_matrixcolstripe("`b'")[(`jl'), .])
        _dwlsmv_efacns, bmat(`ob') vmat(`oV') cmat(`oC')
        local nc = r(n)
        * vce(cluster): one df per row, taken before e() is held
        if `clus' {
            mata: st_matrix("`oD'", st_matrix("e(df_b)")[1, (`jl')])
            mata: st_matrixcolstripe("`oD'", st_matrixcolstripe("`b'")[(`jl'), .])
        }
        _estimates hold `hold', copy restore
        if `nc' ereturn post `ob' `oV' `oC'
        else    ereturn post `ob' `oV'
        display _n as text "`ttl'" _n "`ttx'"
        if `clus' _coef_table, level(`level') dfmatrix(`oD')
        else ereturn display, level(`level')
    }
    else {
        matrix `ob' = `ob''
        matrix colnames `ob' = Estimate
        matlist `ob', title("`ttl' (no standard errors)") format(%9.3f) border(rows) lines(oneline)
    }
end

* The thresholds of an EFA fit, from e(b) and e(V), as a coefficient table (or point estimates only
* without e(V)). Its own program, so that _estimates restore runs before the caller shows anything else.
program _dwlsmv_efathr
    syntax [, Level(cilevel)]
    tempname b V tb tV D tD hold
    local clus = ("`e(vce)'" == "cluster")
    matrix `b' = e(b)
    _dwlsmv_noseword nosew
    capture confirm matrix e(V)
    local hasv = (_rc == 0 & "`nosew'" == "" & e(converged) != 0)
    if `hasv' {
        matrix `V' = e(V)
        mata: st_local("nk", strofreal(dwlsmv_m11_dispsub("`b'", "`V'", "`tb'", "`tV'")))
        if `nk' == 0 exit
        if `clus' {
            matrix `D' = e(df_b)
            mata: (void) dwlsmv_m11_dispsub("`D'", "", "`tD'", "")
        }
        _estimates hold `hold', copy restore
        ereturn post `tb' `tV'
        display _n as text "Thresholds"
        if `clus' _coef_table, level(`level') dfmatrix(`tD')
        else ereturn display, level(`level')
    }
    else {
        mata: st_local("nk", strofreal(dwlsmv_m11_dispsub("`b'", "", "`tb'", "")))
        if `nk' == 0 exit
        matrix `tb' = `tb''
        matrix colnames `tb' = Estimate
        matlist `tb', title("Thresholds (no standard errors)") format(%9.3f) border(rows) lines(oneline)
    }
end

* One estimate matrix with a bracketed Wald interval beside each entry: est [lo, hi], the interval
* est -/+ z se at level(), z the normal quantile, printed as computed (a correlation's interval
* is not clipped to [-1, 1]; a note says so when it crosses). Wide form when the m columns fit
* c(linesize); otherwise a long table grouped by factor. phi: the matrix is the factor correlations,
* so only the strict lower triangle carries an interval (the diagonal is fixed at 1).
program _dwlsmv_efaci
    syntax namelist(max=1), SE(name) Level(cilevel) TItle(string) [PHI DISTurbance SORT DF(name)]
    tempname E S
    matrix `E' = `namelist'
    matrix `S' = `se'
    local p = rowsof(`E')
    local m = colsof(`E')
    local rn : rownames `E'
    local cn : colnames `E'
    local z = invnormal(.5 + `level'/200)
    * vce(cluster): t's quantile at each entry's own df, in place of z (df: a matrix shaped as se)
    local rw 12
    local cw 28
    local wide = (`rw' + 2 + `m' * `cw' <= c(linesize))
    local clip 0
    * sort: side by side, one row order for all factors; as lists, each factor's own
    if "`sort'" != "" & `wide' mata: st_local("ro", invtokens(strofreal(dwlsmv_loadorder(st_matrix("`E'"))')))
    display _n as text "`title'" " (estimate and " `level' "% Wald interval)"
    if `wide' {
        display as text %-`rw's "" " {c |}" _continue
        forvalues k = 1/`m' {
            local f : word `k' of `cn'
            local hd = "   " + abbrev("`f'", `=`cw' - 4')
            display as text %-`cw's "`hd'" _continue
        }
        display
        display as text "{hline `=`rw' + 1'}{c +}{hline `=`m' * `cw''}"
        forvalues i = 1/`p' {
            local j = `i'
            if "`sort'" != "" local j : word `i' of `ro'
            local r : word `j' of `rn'
            display as text %-`rw's abbrev("`r'", `rw') " {c |}" _continue
            forvalues k = 1/`m' {
                local est = `E'[`j', `k']
                local sev = `S'[`j', `k']
                if "`phi'" != "" & `j' < `k' {
                    display as text %-`cw's "" _continue
                }
                else if "`phi'" != "" & `j' == `k' {
                    * the estimate right-aligned in at least 6 characters (owner 2026-11-18), so signs line up; never cut
                    local cell = max(0, 6 - strlen(strofreal(`est', "%6.3f"))) * " " + strofreal(`est', "%6.3f")
                    display as result %-`cw's "  `cell'" _continue
                }
                else {
                    if "`df'" != "" local z = invttail(`df'[`j', `k'], .5 - `level'/200)
                    local lo = `est' - `z' * `sev'
                    local hi = `est' + `z' * `sev'
                    if "`phi'" != "" & `sev' < . {
                        if `lo' < -1 | `hi' > 1 local clip 1
                    }
                    local cell = max(0, 6 - strlen(strofreal(`est', "%6.3f"))) * " " + strofreal(`est', "%6.3f") + " [" + strofreal(`lo', "%7.3f") + ", " + strofreal(`hi', "%7.3f") + "]"
                    display as result %-`cw's "  `cell'" _continue
                }
            }
            display
        }
    }
    else {
        forvalues k = 1/`m' {
            local f : word `k' of `cn'
            local j0 = cond("`phi'" != "", `k' + 1, 1)
            if `j0' > `p' continue
            if "`phi'" != "" display _n as text "Correlations with `f'"
            else display _n as text "Loadings on `f'"
            display as text %-`rw's "" " {c |}" %9s "Estimate" "   [" `level' "% Wald interval]"
            display as text "{hline `=`rw' + 1'}{c +}{hline 38}"
            if "`sort'" != "" mata: st_local("ro", invtokens(strofreal(dwlsmv_listorder(st_matrix("`E'")[., `k'])')))
            forvalues i = `j0'/`p' {
                local j = `i'
                if "`sort'" != "" local j : word `i' of `ro'
                local r : word `j' of `rn'
                local est = `E'[`j', `k']
                local sev = `S'[`j', `k']
                if "`df'" != "" local z = invttail(`df'[`j', `k'], .5 - `level'/200)
                local lo = `est' - `z' * `sev'
                local hi = `est' + `z' * `sev'
                if "`phi'" != "" & `sev' < . {
                    if `lo' < -1 | `hi' > 1 local clip 1
                }
                local iv = "[" + strofreal(`lo', "%8.3f") + ", " + strofreal(`hi', "%8.3f") + "]"
                display as text %-`rw's abbrev("`r'", `rw') " {c |} " as result %9.3f `est' ///
                    "   `iv'"
            }
        }
    }
    if `clip' {
        display as text "The Wald interval of a `=cond("`disturbance'" != "", "disturbance", "factor")' correlation is printed as computed;"
        display as text "at least one crosses -1 or 1."
        display as text "A transformed interval is not offered in this version."
    }
end

* A model with a covariate that did not converge: the last iterate as a plain table, from e(b) and
* e(Cns_b) alone (replay works). No standard errors, z, p or interval exist to show: e(V) is not posted.
*
* Release A, owner 2026-11-18 (compact table; dwlsmv_m11_ctab.mata): an Estimate column only, the marker
* as "(marker)" and any other fixed parameter as "(constrained)", sections as in the coefficient table.
* Optional level() and rtab(name): the level of r(table)'s crit row, and the Stata matrix that
* receives the full r(table) (one column per e(b) column, hidden rows included).
program _dwlsmv_nctable
    syntax , SHOW(integer) [Level(cilevel) RTAB(name)]
    tempname b C T
    matrix `b' = e(b)
    * a hand-set e(converged) = 0 on a fit posted with e(V) carries e(Cns), not e(Cns_b). Looked up in
    * e(matrices): "matrix C = e(Cns_b)" does not fail when there is none, it gives a 1 x 1 missing
    * (rc 0; found 2026-11-18 by test_ctab.do 5g)
    local emats : e(matrices)
    local cn ""
    if `: list posof "Cns_b" in emats' {
        matrix `C' = e(Cns_b)
        local cn "`C'"
    }
    else if `: list posof "Cns" in emats' {
        matrix `C' = e(Cns)
        local cn "`C'"
    }
    display as text "Last iterate, not a solution; no standard errors"
    * the threshold rows are hidden unless thresholds was given (release A, owner 2026-11-17)
    mata: dwlsmv_m11_ctab("`b'", "", "`cn'", `show', 0, `level', `=c(linesize)', "`T'")
    if "`rtab'" != "" matrix `rtab' = `T'
    _dwlsmv_ctnote, nlev(`ct_nlev')
    if !`show' _dwlsmv_thrnote
end

* The line under the table at G > 1 when level conventions were left out (C1 (a), owner 2026-11-18)
program _dwlsmv_ctnote
    syntax , NLEV(integer)
    if `nlev' > 0 {
        display as text "Fixed by the level, not shown: variances 1, intercepts 0, scales 1, means 0."
    }
end

* D7 step (3): standardized replaces the coefficient table; Theta rows appear
* only here; nothing is stored (D8d). Computed from e() alone, so replay
* works. Release A (owner 2026-11-18): one compact table, printed by dwlsmv_m11_ctab; e() is never
* held, reposted or restored, so lincom and test are untouched. r(table) is returned, one column
* per e(b) column (or per standardized row), rows b se z pvalue ll ul df crit eform.
program _dwlsmv_table, rclass
    syntax [, NOTHResholds *]
    local 0 , `options'
    syntax [, STANDardized Level(cilevel) SORT THResholds]
    * the threshold rows (release A, owner 2026-11-17): hidden by default, shown by default only
    * when invariance() constrains them, thresholds / nothresholds override either default.
    * Display only: e(b) and its order are unchanged. A one-line note says when they are hidden.
    _dwlsmv_thrshow, `thresholds' `nothresholds'
    local show = r(show)
    * a fit that did not converge (owner 2026-11-18; a covariate fit since 2026-11-14): point
    * estimates only, no e(V) to display; standardized needs e(V) for its standard errors
    if e(converged) == 0 {
        if "`standardized'" != "" {
            display as error "standardized is not available for a fit that did not converge: the estimates are"
            display as error "the last iterate, not a solution, and no inference is reported for them."
            exit 198
        }
        tempname T0
        _dwlsmv_nctable, show(`show') level(`level') rtab(`T0')
        return matrix table = `T0'
        exit
    }
    tempname bs Vs Cs T
    local inv "`e(invariance)'"
    local nfixs 0
    if "`standardized'" == "" {
        matrix `bs' = e(b)
        matrix `Vs' = e(V)
        * e(matrices), not capture: "matrix Cs = e(Cns)" gives a 1 x 1 missing, rc 0, when there is none
        local emats : e(matrices)
        local nfixs = (`: list posof "Cns" in emats' > 0)
        if `nfixs' matrix `Cs' = e(Cns)
    }
    else {
        * at G > 1 the group routine fails closed before anything is shown (O17)
        if "`inv'" != "" mata: dwlsmv_m11_std_g("`bs'", "`Vs'", "`Cs'")
        else             mata: dwlsmv_m11_std("`bs'", "`Vs'", "`Cs'")
        display as text "Standardized (std.all); /var(e.y) rows are the derived residual variances"
        * C2 (a), owner 2026-11-18: the constant rows are not shown, at every G, and the title says so
        display as text "Constant rows (fixed by the level or by the standardization) are not shown."
        * sort reaches this table only from an efa() fit (_dwlsmv_dispchk)
        if "`sort'" != "" display as text "Loadings are sorted by absolute size within each factor."
    }
    local cn = cond(`nfixs', "`Cs'", "")
    mata: dwlsmv_m11_ctab("`bs'", "`Vs'", "`cn'", `show', ("`standardized'" != ""), `level', `=c(linesize)', "`T'", ("`sort'" != ""))
    * the level conventions of a group fit are said once, under the table (C1 (a)); the standardized
    * title has said it
    if "`standardized'" == "" _dwlsmv_ctnote, nlev(`ct_nlev')
    if !`show' _dwlsmv_thrnote
    return matrix table = `T'
    if "`standardized'" == "" exit
    * Q-C (a), user 2026-11-01: one note where parameters are tied
    if !inlist("`inv'", "", "configural") {
        display as text "Note: equal raw parameters can have different standardized values across groups."
    }
end

program _dwlsmv_header
    display _n as text "DWLS estimation, WLSMV test (ordinal indicators)" ///
        _col(51) "Number of obs" _col(67) "= " as result %9.0f e(N)
    * a fit that did not converge (owner 2026-11-18, every fit; a covariate fit since 2026-11-14): said
    * first, in error colour
    if e(converged) == 0 {
        display as error "convergence not achieved: the optimizer stopped after " e(iterations) " iterations."
        display as error "The estimates below are the last iterate, not a solution."
        display as error "No standard errors, T3 or p-value are reported for them."
        * every efa() fit (owner, 2026-12-25, D15c): some fits with too many factors stop here, before the
        * rotation, whose own message has this advice. Two lines, since one would be 80 characters
        if !missing(e(n_efa)) {
            display as error "With efa(), this can mean more factors than the data support:"
            display as error "try fewer factors."
        }
        if "`e(metric)'" == "marker" {
            * recovery (D11) now runs for a conditional marker fit, so a fit still not converged here is
            * one whose recovery was ineligible or failed (a fit that converged after it is not in this block)
            if "`e(recovery)'" == "ineligible" {
                display as error "Refit with metric(unitvariance). No recovery refit was attempted:"
                display as error "the model is not eligible for it (see the notes)."
            }
            else if "`e(recovery)'" == "failed" {
                display as error "Refit with metric(unitvariance). A recovery refit was attempted"
                display as error "and failed (see the notes)."
            }
            else {
                display as error "Refit with metric(unitvariance)."
            }
        }
        else if "`e(covariates)'" != "" {
            display as error "No further remedy is built for a model with a covariate;"
            display as error "dwlsmv has no option for other starting values."
        }
        else {
            display as error "dwlsmv has no option for other starting values."
        }
    }
    if "`e(invariance)'" != "" {
        * build step 4 (2026-10-12); wording (a), approved by the user the same day
        tempname k
        matrix `k' = e(K)
        display as text "Invariance: `e(invariance)', " rowsof(`k') " groups;" ///
            " factor variances fixed at 1 in the first group (the reference group)"
    }
    else if "`e(metric)'" == "marker" & !missing(e(n_efa)) {
        * release C, unit C6: a block inside a larger model, outside factors by marker
        local anyp 0
        forvalues i = 1/`=e(n_efa)' {
            if "`e(efa_role_b`i')'" == "predicted" local anyp 1
        }
        if `anyp' display as text "Metric: block factors at unit variance (predicted: residual); others: marker"
        else      display as text "Metric: block factors at unit variance; others: marker (first-listed indicator)"
    }
    else if "`e(metric)'" == "marker" {
        display as text "Metric: marker (first-listed indicator)"
    }
    else if !missing(e(n_efa)) {
        * the text below within 80 columns (owner, 2026-12-19); an ordinary fit's line is unchanged
        display as text "Metric: factor variances fixed at 1 (a predicted factor: its residual variance)"
    }
    else {
        * H-1 (a), decided 2026-10-12 (user): plain terms; psi_ff is the
        * disturbance variance for an endogenous factor, never its total
        display as text "Metric: factor variances fixed at 1 (for a factor predicted by other factors, its residual variance)"
    }
    if "`e(covariates)'" != "" {
        display as text "Conditional on covariate: " as result "`e(covariates)'" as text ///
            " (binary 0/1); thresholds are those at " "`e(covariates)'" " = 0, and (y <- " "`e(covariates)'" ") is minus a threshold shift"
    }
    if e(converged) == 0 {
        display as text "Scaled-and-shifted test (T3): not reported (not a solution); df = " as result e(df_T3)
    }
    else {
        display as text "Scaled-and-shifted test (T3):" _col(51) "chi2(" as result e(df_T3) ///
            as text ")" _col(67) "= " as result %9.3f e(T3)
        display as text _col(51) "Prob > chi2" _col(67) "= " as result %9.4f e(p_T3)
    }
    * fit indices, option A (family S; F1-F6 frozen 2026-10-21); shown only
    * when posted, so a replay of results without them prints nothing; a
    * missing value (F3, F4) prints as "."
    if "`e(rmsea_s)'" != "" & e(converged) != 0 {
        display as text _col(51) "RMSEA (scaled)" _col(67) "= " as result %9.4f e(rmsea_s)
        display as text _col(51) "CFI (scaled)"   _col(67) "= " as result %9.4f e(cfi_s)
        display as text _col(51) "TLI (scaled)"   _col(67) "= " as result %9.4f e(tli_s)
    }
    * SRMR (@sec-resid-diag, owner decision 2 of 2026-11-21): under the indices, only when posted
    if "`e(srmr)'" != "" & e(converged) != 0 {
        display as text _col(51) "SRMR"           _col(67) "= " as result %9.4f e(srmr)
    }
    if "`e(covariates)'" != "" {
        display as text "Note: no CFI or TLI is defined for a model with a covariate, and RMSEA is not reported in this version."
    }
    if "`e(vce)'" == "cluster" & e(df_r) < . {
        _dwlsmv_clhead
    }
    * release A, A3.2 and A3.4: one line here, the reason last (_dwlsmv_nosereason, called by the caller after
    * the tables and notes; owner, 2026-12-19)
    if !missing(e(n_efa)) _dwlsmv_nosetop
end

* The one line under the header when e(V) is withheld: that there are no standard errors, the blocks that
* caused it, and that the reason comes last (owner, 2026-12-19, display review 2 and 3). Not for a fit that
* did not converge: the header has said it, in red. Colour (owner, 2026-12-19): red when the estimates
* themselves are in question, text when only the standard errors are affected (every code chart or acov).
program _dwlsmv_nosetop
    local K = e(n_efa)
    _dwlsmv_noseword nosew
    if "`nosew'" == "" | e(converged) == 0 exit
    local color text
    local bl
    local n 0
    forvalues k = 1/`K' {
        _dwlsmv_noseword w `k'
        if !inlist("`w'", "", "chart", "acov") local color error
        if inlist("`w'", "inadmissible", "critical", "chart") {
            local ++n
            local bl "`bl'`=cond(`n' > 1, ", ", "")'b`k'"
        }
    }
    if `K' == 1 display as `color' "No standard errors are reported for the rotated estimates (reason at the end)."
    else if `n' == 0 display as `color' "No standard errors for any block (reason at the end)."
    else _dwlsmv_para `color' "No standard errors for any block, because of `=cond(`n' > 1, "blocks", "block")' `bl' (`=cond(`n' > 1, "reasons", "reason")' at the end)."
end

* Why e(V) is withheld, the last thing printed (owner, 2026-12-19, display review 2 and 3; the wording
* replaces A7's of 2026-11-18). Fit-level codes (unconverged, rank, acov) are in every row and said once,
* without a block; a block's own (inadmissible, critical, chart) in block order, naming it. Each says what it
* means for the estimates. In error colour, except where only the standard errors are affected (owner,
* 2026-12-19): acov, and the singular-anchor note (chart; Gate C), which does not say that the model is
* unidentified or that the estimates are wrong. Its anchor items are the first m items of e(efa_items_b<k>) (the echelon's anchors are the block's items in item-list order), so a replay says the
* same. critical is status 2, which also covers a missing value; acov is status 3 (dwlsmv_m11_efa_se_mb).
program _dwlsmv_nosereason
    local K = e(n_efa)
    _dwlsmv_noseword nosew
    if "`nosew'" == "" exit
    display
    if inlist("`nosew'", "unconverged", "rank", "acov") {
        local all = cond(`K' > 1, " for all blocks", "")
        if "`nosew'" == "unconverged" {
            _dwlsmv_para error "Standard errors are withheld`all': the unrotated fit did not converge. The estimates are its last iterate after rotation, not a solution."
        }
        else if "`nosew'" == "rank" {
            _dwlsmv_para error "Standard errors are withheld`all': at these estimates the model does not determine every parameter (the weighted Jacobian of the unrotated model is rank deficient: smallest to largest singular value below 1e-8). The estimates are a converged solution, but other values may fit equally well."
        }
        else {
            _dwlsmv_para text "Standard errors are withheld`all': the covariance of the unrotated estimates is not available (it holds a missing value). The estimates do not depend on it and are reported as usual."
        }
        exit
    }
    forvalues k = 1/`K' {
        _dwlsmv_noseword w `k'
        if "`w'" == "" continue
        local ld "Standard errors are withheld"
        local of ""
        if `K' > 1 {
            local ld "Block b`k' (`e(efa_b`k')'): standard errors are withheld for all blocks"
            local of " of this block"
        }
        if "`w'" == "inadmissible" {
            _dwlsmv_para error "`ld' because the unrotated fit is inadmissible: the communality of an item`of' exceeds 1, so its residual variance is negative. The estimates, T3 and the fit indices are shown, but they belong to an inadmissible solution."
        }
        else if "`w'" == "critical" {
            _dwlsmv_para error "`ld' because the geomin criterion is degenerate at the rotated solution, or a matrix they need has a missing value. If the criterion is degenerate, nearby rotations may be almost as good, so read the rotated loadings and `=cond("`e(efa_role_b`k')'" == "predicted", "disturbance", "factor")' correlations`of' with caution. T3 and the fit indices do not depend on the rotation."
        }
        else {
            local nfac : word count `e(efa_b`k')'
            local anch
            forvalues i = 1/`nfac' {
                local a : word `i' of `e(efa_items_b`k')'
                local anch `anch' `a'
            }
            * one factor: the 1 x 1 matrix is singular only when that loading is 0
            if `nfac' == 1 local wh "anchored at the item `anch', whose unrotated loading on the block's factor is zero at the estimate"
            else local wh "anchored at the items `anch', and the matrix of the unrotated loadings of those items on the block's factors is singular at the estimate"
            _dwlsmv_para text "`ld' because of the coordinates the fit was computed in. They are `wh' (the echelon chart is degenerate there). The covariance of the unrotated estimates, from which the standard errors are computed, does not exist in those coordinates. The estimates, T3 and the fit indices are reported as usual."
        }
    }
end
