*! itemscreen's graph: layout, what is drawn, what is said (spec Module 12, The graph, and Checks, Graph).
*!
*! How the graph looks is judged by the owner, not here.
*!   1  the layout repeats, at the present number of processors and at one
*!   2  each axis: the first item with the largest absolute coordinate is on the positive side, for several networks
*!   3  a single linked pair; two groups without a link between them, each at least a third of the width
*!   4  items without links: absent, and the rest drawn exactly as the linked items alone; one item and two
*!   5  no item with a link: a warning, no graph, rc 0
*!   6  links that pass behind a circle, on constructed coordinates; the note in the output window (stub layout)
*!   7  the width steps, at the limits
*!   6b circles that would overlap are drawn smaller
*!   8  no text on the graph but the labels, without note(); labels(), note(), name(), saving(); negative links dashed
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16
clear all
set more off
set linesize 80

quietly do tools/build_mlib.do
local here `c(pwd)'
adopath ++ "`here'/build"
adopath ++ "`here'/src/ado"
mata: mata mlib index
* the private subprograms
quietly run src/ado/itemscreen.ado

global TIG_NF 0
tempfile lg svg gph
global TIG_LG "`lg'"
global TIG_SVG "`svg'.svg"

program tig_ck
    gettoken ok what : 0
    if `ok' == 1 display as text `"ok:`what'"'
    else {
        display as error `"FAIL:`what'"'
        global TIG_NF = $TIG_NF + 1
    }
end
program tig_log
    capture log close tig
    quietly log using "$TIG_LG", replace text name(tig)
    capture noisily `0'
    local rc = _rc
    quietly log close tig
    global TIG_RC `rc'
end

mata:
real scalar tig_has(string scalar what)
{
    string colvector L
    string scalar all
    real scalar i
    L = cat(st_global("TIG_LG"))
    all = ""
    for (i = 1; i <= rows(L); i++) {
        all = all + (substr(L[i], 1, 2) == "> " ? substr(L[i], 3, .) : L[i])
    }
    return(strpos(subinstr(all, " ", ""), subinstr(what, " ", "")) > 0)
}
// how often a text occurs in the exported graph
real scalar tig_svg(string scalar what)
{
    string colvector L
    real scalar i, n
    string scalar s
    L = cat(st_global("TIG_SVG"))
    n = 0
    for (i = 1; i <= rows(L); i++) {
        s = L[i]
        n = n + (strlen(s) - strlen(subinstr(s, what, ""))) / strlen(what)
    }
    return(n)
}
// links of a one-factor or two-factor network, u the strengths, x the link between factors
real matrix tig_net(real colvector u, real colvector f, real scalar x)
{
    real matrix A
    A = (u * u') :* (J(1, rows(f), f) :== J(1, rows(f), f)') + x * (u * u') :* (J(1, rows(f), f) :!= J(1, rows(f), f)')
    return(A - diag(diagonal(A)))
}
real matrix tig_lay(real matrix A)
{
    rseed(1)
    return(dwlsmv_netlayout(A, 12, 300))
}
real scalar tig_sides(real matrix B)
{
    real scalar j, ok
    real colvector a
    ok = 1
    for (j = 1; j <= 2; j++) {
        a = abs(B[., j])
        ok = ok & B[selectindex(a :>= max(a) - 1e-9)[1], j] >= 0
    }
    return(ok)
}
void tig_pure()
{
    real matrix A, B, C, bh
    real colvector u, f
    real scalar q, neg1, neg2

    u = (.5 \ .4 \ .45 \ .3 \ .5 \ .35 \ .4 \ .55 \ .3 \ .45)
    f = (1 \ 1 \ 1 \ 1 \ 1 \ 2 \ 2 \ 2 \ 2 \ 2)
    A = tig_net(u, f, .3)
    B = tig_lay(A)
    st_matrix("TIG_B", B)
    st_local("rep", strofreal(tig_lay(A) == B))
    st_local("size", strofreal(abs(max(abs(B)) - 1) <= 1e-15 & max(abs(colsum(B))) <= 1e-12 & quadsum(B[., 1]:^2) > quadsum(B[., 2]:^2)))
    st_local("digits", strofreal(max(abs(tig_lay(A :* (1 + 1e-7)) - B)) == 0))
    // 2
    neg1 = tig_sides(B)
    for (q = 1; q <= 6; q++) {
        neg1 = neg1 & tig_sides(tig_lay(tig_net(u[(q::10) \ (1::q)][|1 \ 7|], f[|1 \ 7|], .2)))
    }
    st_local("sides", strofreal(neg1))
    // 3
    B = tig_lay((0, .4 \ .4, 0))
    st_local("two", strofreal(max(abs(B - (1, 0 \ -1, 0))) <= 1e-9))
    B = tig_lay(tig_net(u, f, 0))
    neg2 = min((max(colmax(B[|1, 1 \ 5, 2|]) - colmin(B[|1, 1 \ 5, 2|])), max(colmax(B[|6, 1 \ 10, 2|]) - colmin(B[|6, 1 \ 10, 2|]))))
    st_local("apart", strofreal(neg2))
    st_local("conn", strofreal(dwlsmv_net_connected(A) == 1 & dwlsmv_net_connected(tig_net(u, f, 0)) == 0 & dwlsmv_net_connected((0, 1, 0, 0 \ 1, 0, 1, 0 \ 0, 1, 0, 1 \ 0, 0, 1, 0)) == 1))
    // 6: items 1, 2, 3 on a line, 4 off it by .05, 5 far; links 1-3 and 1-5 only
    B  = (-1, 0 \ 0, 0 \ 1, 0 \ .5, .05 \ -1, 1)
    C  = J(5, 5, 0)
    C[1, 3] = C[3, 1] = .3
    C[1, 5] = C[5, 1] = -.2
    bh = dwlsmv_net_behind(B, C, .1)
    st_local("behind", strofreal(bh == (1, 3, 2 \ 1, 3, 4)))
    st_local("clear", strofreal(rows(dwlsmv_net_behind(B, C, .04)) == 1))
    C[1, 3] = C[3, 1] = 0
    st_local("none", strofreal(rows(dwlsmv_net_behind(B, C, .1)) == 0))
    // beyond the end of a link the distance is to its end
    st_local("ends", strofreal(abs(dwlsmv_net_passing((0, 0 \ 1, 0 \ 2, 0 \ -3, 4), 1, 2)[3] - 1) <= 1e-15 & abs(dwlsmv_net_passing((0, 0 \ 1, 0 \ 2, 0 \ -3, 4), 1, 2)[4] - 5) <= 1e-15))
    // 7
    st_local("bins", strofreal((dwlsmv_net_bin(.0001), dwlsmv_net_bin(.0499), dwlsmv_net_bin(.0501), dwlsmv_net_bin(-.62), dwlsmv_net_bin(.8499), dwlsmv_net_bin(.85), dwlsmv_net_bin(.99)) == (1, 1, 2, 13, 17, 18, 18)))
}
end

mata: tig_pure()
tig_ck `rep' the layout repeats
tig_ck `size' largest coordinate 1, centered, the wider axis first
tig_ck `digits' links that differ in the 7th digit give the same layout
tig_ck `sides' the item farthest out is on the positive side of each axis
tig_ck `two' a single linked pair lies at 1 and -1
tig_ck `=`apart' >= 2/3' two unconnected groups: the smaller takes `apart' of 2
tig_ck `conn' connected and unconnected networks are told apart
tig_ck `behind' links behind a circle, the closest first
tig_ck `clear' the radius counts
tig_ck `none' no link behind a circle
tig_ck `ends' distance to the end of a link
tig_ck `bins' width steps, .85 the widest
if c(MP) {
    local np = c(processors)
    foreach n in 1 2 4 {
        if `n' <= `np' {
            set processors `n'
            matrix TIG_0 = TIG_B
            mata: tig_pure()
            tig_ck `=mreldif(TIG_0, TIG_B) == 0' the same layout at `n' and at `np' processors
        }
    }
    set processors `np'
}

* ---- 4, 8: through the command, one item without links ------------------------
quietly import delimited using "fixtures/data/itemscreen_unlinked.csv", clear delimiters(",") varnames(1)
tig_log itemscreen q1-q9, graph name(tig1, replace)
tig_ck `=$TIG_RC == 0' graph with an item without links: rc $TIG_RC
mata: st_local("a", strofreal(tig_has("q9 has no links in the network. Its overlap scores are all 0. It was removed from the graph.")))
tig_ck `a' the warning says that q9 was removed
mata: st_local("a", strofreal(tig_has("in 18 steps of .05; the widest is for .85 and above") & tig_has("Position is only layout.")))
tig_ck `a' the width scale and the caution are in the output window
quietly graph export "$TIG_SVG", name(tig1) as(svg) replace
mata: st_local("a", strofreal(tig_svg("<text")))
tig_ck `=`a' == 8' eight texts on the graph, the labels: `a'
mata: st_local("a", strofreal(tig_svg(">q9<") == 0 & tig_svg(">q1<") == 1 & tig_svg(">q8<") == 1))
tig_ck `a' q1 and q8 are there, q9 is not

* the positions of the linked items are those of the linked items alone
program tig_pos
    args links pos p
    forvalues i = 1/`p' {
        local lb`i' v`i'
    }
    preserve
    quietly drop _all
    set seed 1
    mata: dwlsmv_netdraw("`links'", "`pos'", "lb")
    c_local nd `nd'
end
quietly itemscreen q1-q9
matrix TIG_A = r(links)
matrix TIG_L = TIG_A[1..8, 1..8]
tig_pos TIG_A TIG_P 9
tig_ck `=`nd' == 8' eight items drawn
tig_pos TIG_L TIG_Q 8
tig_ck `=mreldif(TIG_P, TIG_Q) == 0' drawn exactly as the linked items alone
* two items without links, one of them first
matrix TIG_A = J(10, 10, 0)
matrix TIG_A[2, 2] = TIG_L
tig_pos TIG_A TIG_P 10
matrix TIG_P1 = TIG_P[1..., 2..3]
matrix TIG_Q1 = TIG_Q[1..., 2..3]
tig_ck `=(`nd' == 8) & (mreldif(TIG_P1, TIG_Q1) == 0) & (el(TIG_P, 1, 1) == 2) & (el(TIG_P, 8, 1) == 9)' two items without links: the rest as alone, under their own numbers

* the same through the command: q10 has nothing to do with the others
quietly generate byte q10 = mod(_n - 1, 3)
tig_log itemscreen q1-q10, graph name(tig1, replace)
mata: st_local("a", strofreal(tig_has("These items have no links in the network: q9, q10. Their overlap scores are all 0. They were removed from the graph.")))
tig_ck `a' the warning names both items without links
quietly drop q10

* ---- 8 -----------------------------------------------------------------------
quietly itemscreen q1-q9, graph labels(a "two words" c d e f g h i) note("My own note") name(tig2, replace) saving(`"`gph'"', replace) labsize(7)
quietly graph export "$TIG_SVG", name(tig2) as(svg) replace
mata: st_local("a", strofreal(tig_svg("<text") == 9 & tig_svg(">two words<") == 1 & tig_svg(">My own note<") == 1 & tig_svg(">i<") == 0))
tig_ck `a' labels() in the order of the items, and note()
capture confirm file "`gph'"
if _rc capture confirm file "`gph'.gph"
tig_ck `=_rc == 0' saving() writes the graph
quietly itemscreen q1-q9, graph name(tig3, replace)
quietly graph export "$TIG_SVG", name(tig3) as(svg) replace
* Stata's SVG has a <line> per dash and no dasharray: a solid line would be one <line> per link
mata: st_local("a", strofreal(tig_svg("stroke:#E44647")))
tig_ck `=`a' == 0' no line in the color of negative links without one
quietly replace q2 = 4 - q2
quietly itemscreen q1-q9, graph name(tig3, replace)
mata: st_local("n", strofreal(sum(st_matrix("r(links)") :< 0) / 2))
quietly graph export "$TIG_SVG", name(tig3) as(svg) replace
mata: st_local("a", strofreal(tig_svg("stroke:#E44647")))
tig_ck `=(`n' > 0) & (`a' > `n')' negative links are dashed: `a' dashes for `n' links
capture itemscreen q1-q9, graph name(tig3)
tig_ck `=_rc == 110' a graph name in use: Stata's own rc, `=_rc'

* ---- 5 -----------------------------------------------------------------------
clear
quietly set obs 80
generate byte a = mod(_n, 2)
generate byte b = mod(floor(_n/2), 2)
generate byte c = mod(floor(_n/4), 2)
capture graph drop tig4
tig_log itemscreen a b c, graph name(tig4)
mata: st_local("a", strofreal(tig_has("no item has a link in the network, so no graph was drawn")))
tig_ck `=($TIG_RC == 0) & `a'' no item with a link: rc $TIG_RC and a warning
capture graph describe tig4
tig_ck `=_rc != 0' and no graph

* ---- 6, last: it replaces the layout -----------------------------------------
capture mata: mata drop dwlsmv_netlayout()
mata:
real matrix dwlsmv_netlayout(real matrix A, | real scalar starts, real scalar iters)
{
    return(((0::(rows(A) - 1)) :/ (rows(A) - 1) :* 2 :- 1, J(rows(A), 1, 0)))
}
end
matrix TIG_A = (0, .1, .2, .1 \ .1, 0, .1, .2 \ .2, .1, 0, .1 \ .1, .2, .1, 0)
tig_log _itemscreen_graph, items(w x y z) links(TIG_A)
mata: st_local("a", strofreal(tig_has("A link passes behind the circle of an item it does not join: w - y behind x; w - z behind x; w - z behind y; and 1 more.")))
tig_ck `=($TIG_RC == 0) & `a'' the note names up to three links that pass behind a circle

* circles that would overlap are drawn smaller, by up to half. The layout puts the items on a line of length 2
program tig_rad
    args p
    matrix TIG_A = J(`p', `p', .1) - .1*I(`p')
    forvalues i = 1/`p' {
        local lb`i' v`i'
    }
    preserve
    quietly drop _all
    mata: dwlsmv_netdraw("TIG_A", "TIG_P", "lb")
    c_local rad `rad'
end
tig_rad 4
tig_ck `=reldif(`rad', .12) < 1e-12' four items with room: the usual radius
tig_rad 12
tig_ck `=reldif(`rad', .48*2/11) < 1e-12' twelve items .18 apart: smaller, so that no two circles meet
tig_rad 40
tig_ck `=reldif(`rad', .046*sqrt(14/40)) < 1e-12' forty: not below half the usual radius

if $TIG_NF {
    display as error "test_itemscreen_graph: $TIG_NF check(s) failed"
    exit 9
}
display as result "test_itemscreen_graph: all checks passed"
exit 0
