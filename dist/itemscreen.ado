*! version 0.11.0  itemscreen -- overlap between pairs of items, before any factor analysis
*!
*!   itemscreen varlist [if] [in] [, graph labels(string) labsize(#) note(string) name(string) saving(string)]
*!
*! Lists the pairs of items that overlap most and can draw the network behind the list. It names pairs to read,
*! gives no verdict and drops nothing. It is not EGA: no groups of items, no number of dimensions.
*! The calculation is dwlsmv_scr_run() (Mata): Stage 1's polychoric correlations, smoothed only if they are not
*! positive definite; a graphical lasso at 100 penalties; the network with the smallest EBIC; the overlap scores.
*! The settings are fixed and are not options. The caller's e(), data, sort order and random-number state are
*! unchanged on every exit.
*!
*! Private subprograms: _itemscreen_show, the table and its notes; _itemscreen_graph, the graph.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

program itemscreen, rclass
    version 16
    syntax varlist [if] [in] [, GRaph LABELs(string asis) LABSize(string) NOTE(string asis) NAME(string asis) ///
        SAVING(string asis)]
    local items `varlist'
    local p : word count `items'

    * refusals, rc 198, before anything is estimated
    if `p' < 3 {
        display as error "itemscreen needs at least 3 items."
        exit 198
    }
    local dups : list dups items
    if "`dups'" != "" {
        display as error "item `: word 1 of `dups'' is listed twice."
        exit 198
    }
    foreach v of local items {
        capture confirm numeric variable `v'
        if _rc {
            display as error "item `v' is a string variable; the items must be numeric."
            exit 198
        }
    }
    if "`graph'" == "" {
        foreach o in labels labsize note name saving {
            if `"``o''"' != "" {
                display as error "`o'() is an option of the graph: add the option graph."
                exit 198
            }
        }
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

    * the sample: if and in, then listwise over the items
    marksample touse, novarlist
    quietly count if `touse'
    local all = r(N)
    markout `touse' `items'
    quietly count if `touse'
    local N = r(N)
    if `N' == 0 error 2000
    local one ""
    foreach v of local items {
        quietly summarize `v' if `touse', meanonly
        if r(min) == r(max) local one `one' `v'
    }
    if "`one'" != "" {
        display as error "only one category is observed in the sample for: `one'."
        display as error "Leave out these items."
        exit 198
    }

    tempname R S T A O P I E
    capture noisily mata: dwlsmv_scr_run("`items'", "`touse'", ///
        ("`R'", "`S'", "`T'", "`A'", "`O'", "`P'", "`I'", "`E'"))
    if _rc exit _rc

    * the items without links, from the unrounded links
    local unl ""
    forvalues i = 1/`p' {
        local any 0
        forvalues j = 1/`p' {
            if el(`A', `i', `j') != 0 local any 1
        }
        if !`any' local unl `unl' `: word `i' of `items''
    }

    * the counts: a pair at the bound counts in no level
    local n0 0
    local n1 0
    local n2 0
    local n3 0
    local nb 0
    capture confirm matrix `P'
    local listed = (_rc == 0)
    if `listed' {
        forvalues r = 1/`=rowsof(`P')' {
            if el(`P', `r', 6) == 1 local ++nb
            else local ++n`=el(`P', `r', 5)'
        }
    }

    _itemscreen_show, items(`items') n(`N') dropped(`=`all' - `N'') s(`S') o(`O') i(`I') e(`E') ///
        pairs(`P') listed(`listed') unlinked(`unl') `graph'
    if "`graph'" != "" {
        _itemscreen_graph, items(`items') links(`A') labels(`labels') labsize(`labsize') note(`note') ///
            name(`name') saving(`saving')
    }

    return scalar N = `N'
    return scalar p = `p'
    return scalar N_missing = `all' - `N'
    return scalar n_high = `n3'
    return scalar n_moderate = `n2'
    return scalar n_some = `n1'
    return scalar n_bound = `nb'
    return scalar lambda = el(`I', 1, 1)
    return scalar level = el(`I', 1, 2)
    return scalar gamma = el(`I', 1, 3)
    return scalar ebic = el(`I', 1, 4)
    return scalar delta = el(`I', 1, 5)
    return scalar eigmin = el(`I', 1, 6)
    return scalar smoothed = el(`I', 1, 7)
    return scalar smooth_steps = el(`I', 1, 8)
    return local items `items'
    return local unlinked `unl'
    if `listed' return matrix pairs = `P'
    return matrix overlap = `O'
    return matrix links = `A'
    if el(`I', 1, 7) == 1 return matrix R_smooth = `T'
    return matrix Rstatus = `S'
    return matrix R = `R'
end

* a number between -1 and 1 with three decimals and no leading zero
program _itemscreen_num
    version 16
    gettoken lname x : 0
    local v = subinstr(string(`x', "%6.3f"), "0.", ".", 1)
    c_local `lname' `"`v'"'
end

* the table (78 columns) and the notes that apply. pairs() is read only when listed(1)
program _itemscreen_show
    version 16
    syntax, ITEMS(string) N(integer) DROPPED(integer) S(name) O(name) I(name) E(name) PAIRS(name) ///
        LISTED(integer) [UNLINKED(string) GRAPH]
    local p : word count `items'

    display as text _n "Item screening: overlap between pairs of items" _col(56) "Number of obs   =" ///
        as result %6s strtrim("`: display %12.0fc `n''")
    display as text _col(56) "Number of items =" as result %6.0f `p'
    display as text "{hline 78}"
    if `listed' {
        display as text _col(59) "More strongly"
        display as text "Pair" _col(30) "Overlap score" _col(46) "Correlation" _col(59) "tied to the rest"
    }
    else display as text "Pair" _col(30) "Overlap score" _col(46) "Correlation"
    display as text "{hline 78}"

    * pairs at the bound first, then the three levels, in the order of r(pairs)
    local head ""
    local nlist 0
    local bpairs ""
    local bkeep ""
    local nbound 0
    local nkeep 0
    if `listed' {
        forvalues r = 1/`=rowsof(`pairs')' {
            local i1 = el(`pairs', `r', 1)
            local i2 = el(`pairs', `r', 2)
            local a = abbrev("`: word `i1' of `items''", 24)
            local b = abbrev("`: word `i2' of `items''", 24)
            if el(`pairs', `r', 6) == 1 {
                local h "At the bound (correlation at or beyond ±.999)"
                local ++nbound
                local bpairs "`bpairs', `a' - `b'"
                if el(`e', `i1', `i2') == 1 {
                    local ++nkeep
                    local bkeep "`bkeep', `a' - `b'"
                }
            }
            else {
                local ++nlist
                local lev = el(`pairs', `r', 5)
                local h : word `lev' of "Some overlap (.20 up to .25)" "Moderate overlap (.25 up to .30)" ///
                    "High overlap (.30 or more)"
            }
            if `"`h'"' != `"`head'"' display as text "`h'"
            local head `"`h'"'
            _itemscreen_num sc el(`pairs', `r', 3)
            _itemscreen_num co el(`pairs', `r', 4)
            * 20 columns are left for the item named
            local k = el(`pairs', `r', 7)
            local tied "(about equal)"
            * in a block: on one line the item would be looked up, with an error message, when k is 0
            if `k' > 0 {
                local j = cond(`k' == `i1', `i2', `i1')
                local tied : word `k' of `items'
                local other : word `j' of `items'
                local tied = abbrev("`tied'", 20)
                local other = abbrev("`other'", 20)
                * two long names can have the same short form
                if "`tied'" == "`other'" local tied = cond(`k' == `i1', "(the first)", "(the second)")
            }
            * two long names leave no room for the numbers: these go on the next line
            if strlen("`a' - `b'") > 33 {
                display as text "  `a' - `b'"
                display as result _col(37) %6s "`sc'" _col(51) %6s "`co'" as text _col(59) "`tied'"
            }
            else display as text "  `a' - `b'" as result _col(37) %6s "`sc'" _col(51) %6s "`co'" as text _col(59) "`tied'"
        }
    }
    if !`nlist' {
        local i1 = el(`i', 1, 9)
        local i2 = el(`i', 1, 10)
        if `i1' > 0 {
            local other = cond(`nbound', " other", "")
            local top = el(`o', `i1', `i2')
            if `top' == 0 display as text "No`other' pair has a score of .20 or more: all`other' scores are 0."
            else {
                _itemscreen_num sc `top'
                display as text "{p 0 2 2}No`other' pair has a score of .20 or more. The highest is `=strtrim("`sc'")' (`=abbrev("`: word `i1' of `items''", 24)' - `=abbrev("`: word `i2' of `items''", 24)').{p_end}"
            }
        }
    }
    display as text "{hline 78}"
    display as text "A high score can mean similar wording. It can also mean two very strong items,"
    display as text "a short scale, or two items that form a factor of their own. The scores cannot"
    display as text "tell these apart, so read the items before deciding. Many pairs at one level"
    display as text "point to the scale. One pair far above the rest points to its two items."
    if `listed' {
        display as text _n "Last column: the item that the other items predict better. It often measures"
        display as text "the scale better. What the other item does not share may be content of its own"
        display as text "or noise, so read both before choosing. See the help for lists with several"
        display as text "scales."
    }

    * the settings
    if el(`i', 1, 2) < . {
        local lam = subinstr(strtrim(string(el(`i', 1, 1), "%9.4f")), "0.", ".", 1)
        local gam = subinstr(strtrim(string(el(`i', 1, 3), "%9.0g")), "0.", ".", 1)
        display as text _n "{p 0 2 2}Network: penalty `lam' (number `=el(`i', 1, 2)' of 100, from the largest correlation down to a tenth of it), chosen by EBIC with gamma = `gam' and N = `=strtrim("`: display %12.0fc `n''")'.{p_end}"
    }
    else display as text _n "Network: every correlation is 0, so none was fitted."

    * the notes, in the spec's order, each only when it applies
    if `nbound' {
        local bpairs = substr("`bpairs'", 3, .)
        local bkeep = substr("`bkeep'", 3, .)
        if `nkeep' == `nbound' local fit "A model with both items will be refused, or needs keepbound."
        else if `nkeep' == 0 local fit "A model with both items will be refused."
        else local fit "A model with both items will be refused; only for `bkeep' does keepbound admit it."
        display as text _n "{p 0 2 2}At the bound: `bpairs'. The correlation of these pairs is at or beyond ±.999, so it has no exact estimate. ±.999 was used. `fit' Such a pair can hide weaker ones: run the screen again without one of the two items.{p_end}"
    }
    if el(`i', 1, 7) == 1 {
        local eig = el(`i', 1, 6)
        if `eig' <= -.0005 _itemscreen_num eg `eig'
        else local eg = strtrim(string(`eig', "%9.1e"))
        display as text _n "{p 0 2 2}The correlation matrix is not positive definite (smallest eigenvalue `=strtrim("`eg'")'). It was smoothed for this screening. The overlap scores come from the smoothed matrix; the correlations shown are the original ones.{p_end}"
    }
    if "`unlinked'" != "" {
        local many = (`: word count `unlinked'' > 1)
        local list : subinstr local unlinked " " ", ", all
        local drawn = ("`graph'" != "" & `: word count `unlinked'' < `p')
        if !`many' {
            local t "`list' has no links in the network. Its overlap scores are all 0."
            if `drawn' local t "`t' It was removed from the graph."
        }
        else {
            local t "These items have no links in the network: `list'. Their overlap scores are all 0."
            if `drawn' local t "`t' They were removed from the graph."
        }
        display as text _n "{p 0 2 2}Warning: `t'{p_end}"
    }
    local rlist ""
    forvalues j = 1/`p' {
        forvalues k = `=`j' + 1'/`p' {
            if el(`s', `j', `k') == 1 {
                local rlist "`rlist', `=abbrev("`: word `j' of `items''", 24)' - `=abbrev("`: word `k' of `items''", 24)'"
            }
        }
    }
    if "`rlist'" != "" {
        display as text _n "{p 0 2 2}One cell of the 2 x 2 table was empty and .5 was added to it, as in a model fit: `=substr("`rlist'", 3, .)'. See {help itemscreen##repaired:help itemscreen}.{p_end}"
    }
    if `dropped' {
        display as text _n "{p 0 2 2}`=strtrim("`: display %12.0fc `dropped''")' observation`=cond(`dropped' == 1, " was", "s were")' left out because of missing values.{p_end}"
    }
end

* the graph. The data in memory are preserved, and the random-number state is put back on every exit
program _itemscreen_graph
    version 16
    syntax, ITEMS(string) LINKS(name) [LABELS(string asis) LABSIZE(string) NOTE(string asis) NAME(string asis) ///
        SAVING(string asis)]
    local p : word count `items'
    forvalues i = 1/`p' {
        if `"`labels'"' == "" local lb`i' : word `i' of `items'
        else local lb`i' : word `i' of `labels'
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

    * the lines, thin to thick. The width in points of a step is that of its middle: 19.5 times the link
    local pl
    forvalues b = 1/18 {
        local lw = 19.5*(`b' - .5)*.05
        local op = round(25 + 60*min(1, (`b' - .5)/6))
        quietly count if bin == `b' & w > 0 & w < .
        if r(N) local pl `pl' (pcspike y1 x1 y2 x2 if bin == `b' & w > 0 & w < ., lwidth(`lw'pt) lcolor("107 106 102%`op'"))
        quietly count if bin == `b' & w < 0
        if r(N) local pl `pl' (pcspike y1 x1 y2 x2 if bin == `b' & w < 0, lwidth(`lw'pt) lpattern(dash) lcolor("228 70 71%80"))
    }
    local pl `pl' (area py px, nodropbase cmissing(n) fcolor("240 239 236") lwidth(none))
    local pl `pl' (line py px, cmissing(n) lcolor("82 81 78") lwidth(1.4pt))
    if "`labsize'" == "" local labsize `size'
    local pl `pl' (scatter ny nx, msymbol(none) mlabel(lab) mlabposition(0) mlabsize(`labsize'pt) mlabcolor(black))
    local xr = 2*(1 + 1.5*`rad')
    local asp = (`yhi' - `ylo')/`xr'
    local more ""
    if `"`note'"' != "" local more `"`more' note(`note')"'
    if `"`name'"' != "" local more `"`more' name(`name')"'
    if `"`saving'"' != "" local more `"`more' saving(`saving')"'
    twoway `pl', legend(off) xscale(off range(`=-`xr'/2' `=`xr'/2')) yscale(off range(`ylo' `yhi')) ///
        xlabel(none) ylabel(none, nogrid) xtitle("") ytitle("") plotregion(margin(zero) lstyle(none)) ///
        graphregion(color(white)) aspectratio(`asp') xsize(9) ysize(`=9*`asp' + .4') `more'

    display as text _n "{p 0 2 2}Graph: the width of a line shows the size of a link, in 18 steps of .05; the widest is for .85 and above. Negative links are dashed. A thick line can mean similar wording or two very strong items. Position is only layout.{p_end}"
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
