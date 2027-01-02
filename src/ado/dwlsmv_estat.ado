*! version 0.11.0  dwlsmv_estat -- estat after dwlsmv: estat reliability, and everything estat did before
*!
*!   estat reliability [, items(varlist) total reverse(varlist) level(#)]
*!
*! Spec Module 12, "Reliability of a sum score"; mathematics in spec/derivations/reliability.qmd. estat calls
*! this program because dwlsmv posts its name in e(estat_cmd) (tools/probe_estat_host.do). Any other
*! subcommand goes to estat_default unchanged. The numbers and the notes come from dwlsmv_rel_post(); this
*! file parses, refuses and displays. Nothing in e() or the data changes.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

program dwlsmv_estat, rclass
    version 16
    gettoken sub rest : 0, parse(" ,")
    * rel is the shortest form (spec Module 11, Short forms)
    if strlen(`"`sub'"') >= 3 & strpos("reliability", `"`sub'"') == 1 {
        _dwlsmv_reliability `rest'
        return add
        exit
    }
    estat_default `0'
    return add
end

* names in items() or reverse(), checked against the fit. With the variables in memory, Stata's own shorthand
* works (x1-x5, x*); without them each name must be written out
program _dwlsmv_relnames, rclass
    args opt names
    local ind `"`e(indicators)'"'
    local full `"`names'"'
    if !`: list full in ind' {
        capture unab full : `names'
        if _rc local full `"`names'"'
    }
    foreach v of local full {
        if !`: list posof `"`v'"' in ind' {
            display as error `"`opt'(): `v' is not an indicator of this model."'
            display as error "Its indicators are: `ind'"
            exit 198
        }
    }
    local dup : list dups full
    if "`dup'" != "" {
        display as error "`opt'(): `: word 1 of `dup'' is named more than once."
        exit 198
    }
    return local names "`full'"
end

program _dwlsmv_reliability, rclass
    syntax [, ITEMs(string) TOTal REVerse(string) Level(cilevel)]
    if "`e(cmd)'" != "dwlsmv" {
        error 301
    }
    if "`e(covariates)'" != "" {
        display as error "estat reliability is not available with a covariate: the model describes the items at"
        display as error "given values of `e(covariates)', and the reliability of their sum also depends on how"
        display as error "`e(covariates)' is distributed."
        exit 198
    }
    if e(converged) == 0 {
        display as error "estat reliability is not available for a fit that did not converge: the estimates are"
        display as error "the last ones the optimizer reached, not a solution."
        exit 198
    }
    if `"`items'"' != "" {
        _dwlsmv_relnames items `"`items'"'
        local items `r(names)'
        if `: word count `items'' < 2 {
            display as error "items() needs at least two items: the reliability is that of their sum."
            exit 198
        }
    }
    if `"`reverse'"' != "" {
        _dwlsmv_relnames reverse `"`reverse'"'
        local reverse `r(names)'
    }

    tempname T S
    mata: dwlsmv_rel_post("`items'", `=("`total'" != "")', "`reverse'", `level', "`T'", "`S'")

    display
    display as text "Reliability of sum scores (omega)" _col(52) "Number of obs = " as result %10.0fc e(N)
    if `rel_ns' > 0 {
        local z = 0
        forvalues g = 1/`rel_ng' {
            if `rel_ng' > 1 {
                local gv : word `=(`g' - 1) * `rel_ns' + 1' of `: roweq `T''
                display
                display as text "Group: " as result "`e(groupvar)' = `gv'"
            }
            display as text "{hline 18}{c TT}{hline 59}"
            display as text "Sum of items" _col(19) "{c |}" _col(23) "Items" _col(33) "Omega" ///
                _col(42) "Std. err." _col(`=61 - strlen("`level'")') "[`level'% conf. interval]"
            display as text "{hline 18}{c +}{hline 59}"
            forvalues s = 1/`rel_ns' {
                local ++z
                display as text abbrev(`"`rel_lab`s''"', 17) _col(19) "{c |}" as result ///
                    _col(22) %6.0f `T'[`z', 1] _continue
                foreach c in 2 3 4 5 {
                    local at : word `=`c' - 1' of 30 43 58 71
                    if !missing(`T'[`z', `c']) display as result _col(`at') %8.3f `T'[`z', `c'] _continue
                    else                       display as result _col(`at') %8s "." _continue
                }
                display
            }
            display as text "{hline 18}{c BT}{hline 59}"
        }
        _dwlsmv_relpara "Omega is the reliability of the plain sum of the items (Green & Yang, 2009). All factors in the model count as true score; residual covariances count as error. It says how repeatable the sum is, not how well it measures one factor. The interval is not symmetric around omega."
    }
    else display as text "No score to show."
    forvalues i = 1/`rel_nn' {
        _dwlsmv_relpara `"Note: `rel_note`i''"'
    }

    return scalar N     = e(N)
    return scalar level = `level'
    if `rel_ns' > 0 {
        return matrix table = `T'
        return matrix sets  = `S'
    }
    return local reversed "`reverse'"
    return local against  "`rel_against'"
end

* a paragraph at most 80 columns wide
program _dwlsmv_relpara
    args txt
    display as text "{p 0 4 0 `=min(80, c(linesize))'}" `"`txt'"' "{p_end}"
end
