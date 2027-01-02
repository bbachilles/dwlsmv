*! Run 2026-12-30, StataMP 18: all checks passed.
*! efacompare's colored graph (spec Module 12, The colored graph of efacompare, Checks).
*!
*! How the graph looks is judged by the owner, not here.
*!   1  matching: factors reordered, a sign reversed, a new factor between old ones, a tie, a factor without
*!      loadings, fewer factors than before, three matrices in a row
*!   2  colors: at, just above and just below the cutoff, negative, on three factors, on none; the letters
*!   3  the panels: the positions of dwlsmv_netdraw(), shifted; parts of circles; how many panels in a row
*!   4  through the command: r(links) as itemscreen's, r(loadings_#) as the standalone fit's, r(letters), r(cutoff);
*!      the table and the other results as without graph()
*!   5  the caller's data, sort order, e() and random-number state, on success and on an error
*!   6  texts on the graph and in the output; an item without links; one m alone; options
*!   7  an m that failed, all failed, a communality above 1, a smoothed matrix, by the private subprogram
*!   8  error paths, exact rc, before anything is fitted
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
quietly run src/ado/efacompare.ado

global TEG_NF 0
tempfile lg svg gph
global TEG_LG "`lg'"
global TEG_SVG "`svg'.svg"

program teg_ck
    gettoken ok what : 0
    if `ok' == 1 display as text `"ok:`what'"'
    else {
        display as error `"FAIL:`what'"'
        global TEG_NF = $TEG_NF + 1
    }
end
program teg_log
    capture log close teg
    quietly log using "$TEG_LG", replace text name(teg)
    capture noisily `0'
    * log close replaces r(), so the command's r() is put aside meanwhile
    local rc = _rc
    tempname rh
    _return hold `rh'
    quietly log close teg
    _return restore `rh'
    global TEG_RC `rc'
end
* want (0/1), then the text looked for in the log
program teg_in
    gettoken want rest : 0
    gettoken what : rest
    mata: st_local("got", strofreal(teg_has(st_local("what"))))
    teg_ck `=`got' == `want'' `=cond(`want', "says", "does not say")': `what'
end
* a command that must stop with exactly rc, with want in its message
program teg_rc
    gettoken rc 0 : 0
    gettoken what 0 : 0
    teg_log `0'
    mata: st_local("got", strofreal(teg_has(st_local("what"))))
    teg_ck `=($TEG_RC == `rc') & `got'' rc `rc' (found $TEG_RC), says "`what'"
    mata: st_local("got", strofreal(teg_has("Fitting m = 1")))
    teg_ck `=`got' == 0' nothing was fitted
end
program teg_stamp
    args g
    quietly datasignature
    local sig `r(datasignature)'
    local srt : sortedby
    tempname b
    local e none
    if "`e(cmd)'" != "" {
        matrix `b' = e(b)
        mata: st_local("e", invtokens(strofreal(st_matrix("`b'"), "%21x")))
    }
    global `g' "`sig'|`srt'|`e(cmd)'|`e'|`c(rng)'|`c(rngstate)'|`c(N)'|`c(k)'"
end

mata:
real scalar teg_has(string scalar what)
{
    string colvector L
    string scalar all
    real scalar i
    L = cat(st_global("TEG_LG"))
    all = ""
    for (i = 1; i <= rows(L); i++) {
        all = all + (substr(L[i], 1, 2) == "> " ? substr(L[i], 3, .) : L[i])
    }
    return(strpos(subinstr(all, " ", ""), subinstr(what, " ", "")) > 0)
}
real scalar teg_wide()
{
    return(max(udstrlen(cat(st_global("TEG_LG")))))
}
// how often a text occurs in the exported graph
real scalar teg_svg(string scalar what)
{
    string colvector L
    real scalar i, n
    L = cat(st_global("TEG_SVG"))
    n = 0
    for (i = 1; i <= rows(L); i++) {
        n = n + (strlen(L[i]) - strlen(subinstr(L[i], what, ""))) / strlen(what)
    }
    return(n)
}
void teg_say(real scalar ok, string scalar what)
{
    stata("teg_ck " + strofreal(ok) + " " + what)
}
void teg_pure()
{
    real matrix L, M, S
    real rowvector f

    // 1
    L = (.8, 0, .1 \ .7, .1, 0 \ .1, .8, 0 \ 0, .7, .1 \ 0, .1, .8 \ .1, 0, .7)
    teg_say(dwlsmv_net_match(L, L, (1, 2, 3)) == (1, 2, 3), "the same factors keep their letters")
    teg_say(dwlsmv_net_match(L[., (3, 1, 2)], L, (1, 2, 3)) == (3, 1, 2), "factors in another order")
    // the reversed factor is not an exact copy: its congruence is not -1
    teg_say(dwlsmv_net_match((-.8, .7 \ -.6, .3), (.8, .1 \ .7, .9), (1, 2)) == (1, 2), "a reversed factor is matched by the size of its congruence")
    M = L[., (3, 1, 2)]
    M[., 1] = -M[., 1]
    teg_say(dwlsmv_net_match(M, L, (1, 2, 3)) == (3, 1, 2), "a reversed sign does not matter")
    teg_say(dwlsmv_net_match(L, L[., (1, 3)], (1, 2)) == (1, 3, 2), "a new factor between old ones gets the next letter")
    teg_say(dwlsmv_net_match(L, L[., (1, 3)], (2, 1)) == (2, 3, 1), "letters are carried on, not numbered anew")
    teg_say(dwlsmv_net_match((1, 1 \ 1, 1), (1 \ 1), 1) == (1, 2), "a tie goes to the lower factor of the later panel")
    teg_say(dwlsmv_net_match((1 \ 1), (1, 1 \ 1, 1), (2, 1)) == 2, "and then to the lower factor of the earlier one")
    teg_say(dwlsmv_net_match((0, .5 \ 0, .6), (.5 \ .6), 1) == (2, 1), "a factor without loadings matches nothing")
    // the largest first: factor 2 fits old 1 best, although factor 1 comes first and fits old 1 better than old 2
    M = (.9, 1 \ .5, 0 \ .1, 0)
    teg_say(dwlsmv_net_match(M, (1, 0 \ 0, .2 \ 0, 1), (1, 2)) == (2, 1), "the largest congruence is matched first")
    // congruence, not the sum of products: old 2 has large loadings, old 1 the same pattern
    teg_say(dwlsmv_net_match((.3 \ .1), (.3, .9 \ .1, .9), (1, 2)) == 1, "similar pattern, not size, decides")
    st_matrix("TEG_1", L[., (1, 2)])
    st_matrix("TEG_2", L[., (2, 1, 3)])
    st_matrix("TEG_3", L[., (3, 1, 2)])
    S = dwlsmv_net_slots(("TEG_1", "TEG_2", "TEG_3"))
    teg_say(S == (1, 2, . \ 2, 1, 3 \ 3, 1, 2), "three panels in a row, each matched to the one before")

    // 2
    f = (1, 2, 3)
    teg_say(dwlsmv_net_colors((.3, .29999, .30001), f, .3) == (1, 3), "at the cutoff counts, just below does not")
    teg_say(dwlsmv_net_colors((-.4, .1, .2), f, .3) == 1, "a negative loading counts by its size")
    teg_say(dwlsmv_net_colors((.4, .5, -.6), (3, 1, 2), .3) == (1, 2, 3), "three factors, in the order of the letters")
    teg_say(cols(dwlsmv_net_colors((.1, -.2, .29), f, .3)) == 0, "none")
    teg_say(cols(dwlsmv_net_colors((., .1, .), f, .3)) == 0, "a missing loading is not a large one")
    teg_say(dwlsmv_net_colors((.1, -.2, .29), f, .2) == (2, 3), "another cutoff")
    teg_say(max(abs(dwlsmv_net_shares((.7, .3), (1, 2), (1, 2)) - (.7, .3))) < 1e-15, "loadings of .7 and .3: 70 and 30 percent of the circle")
    teg_say(max(abs(dwlsmv_net_shares((.7, -.3, .2), f, (1, 2)) - (.7, .3))) < 1e-15, "the sign is ignored and a loading below the cutoff has no part")
    teg_say(max(abs(dwlsmv_net_shares((.3, .5, -.8), (3, 1, 2), f) - (5, 8, 3) / 16)) < 1e-15, "shares on three factors, in the order of the letters")
    teg_say(dwlsmv_net_shares((.4, .4), (1, 2), (1, 2)) == (.5, .5) & dwlsmv_net_shares((.6, .6), (1, 2), (1, 2)) == (.5, .5), "equal loadings: halves, whatever their size")
    teg_say(dwlsmv_net_shares((.1, -.8), (1, 2), 2) == 1, "one factor: the whole circle")
    teg_say(dwlsmv_net_letters(J(1, 0, .)) == "" & dwlsmv_net_letters(2) == "B" & dwlsmv_net_letters((1, 3)) == "AC", "letters")
    teg_say(dwlsmv_net_letters((1, 2, 3)) == "ABC" & dwlsmv_net_letters((1, 2, 3, 4, 5)) == "ABCDE", "letters without plus signs")
    teg_say(dwlsmv_net_letters(26) == "Z" & dwlsmv_net_letters(27) == "AA" & dwlsmv_net_letters(53) == "BA", "beyond Z")
}
// 3, on the dataset dwlsmv_netpanels() made
void teg_panel(string scalar pos, real scalar K)
{
    real matrix XY, N, F, c, E, A
    string colvector lab
    real colvector at
    real scalar p, k, ok, rad, one, nc, i, high, tall, x, y, q, j
    real rowvector off

    XY  = st_matrix(pos)[., (2, 3)]
    p   = rows(XY)
    rad = strtoreal(st_local("rad"))
    one = strtoreal(st_local("one"))
    nc  = strtoreal(st_local("ncol"))
    high = strtoreal(st_local("high"))
    N   = st_data((1, K * p), ("nx", "ny", "ly"))
    ok  = 1
    for (k = 1; k <= K; k++) {
        for (i = 1; i <= p; i++) {
            off = N[(k - 1) * p + i, .]
            ok  = ok & abs(off[1] - XY[i, 1] - mod(k - 1, nc) * (one + .1)) < 1e-12
            if (k > 1 & k <= nc) {
                ok = ok & abs(off[2] - N[i, 2]) <= .2 * rad + 1e-12
            }
        }
    }
    teg_say(ok, "every panel has the items in the same places, " + strofreal(K) + " panels")
    // from the coordinates of dwlsmv_netdraw(): labels, their height, and the links
    tall = strtoreal(st_local("yhi")) - strtoreal(st_local("ylo")) + .17
    lab  = st_sdata((1, K * p), "lab")
    E    = st_data(., ("x1", "y1", "x2", "y2", "w"))
    E    = select(E, E[., 5] :< .)
    A    = st_matrix("TEG_A")
    at   = st_matrix(pos)[., 1]
    ok   = 1
    for (k = 1; k <= K; k++) {
        x = mod(k - 1, nc) * (one + .1)
        y = -floor((k - 1) / nc) * (tall + .1)
        for (i = 1; i <= p; i++) {
            q  = (k - 1) * p + i
            ok = ok & abs(N[q, 2] - (N[q, 3] < .) * .2 * rad - XY[i, 2] - y) < 1e-12 & lab[q] == "v" + strofreal(at[i])
            for (j = i + 1; j <= p; j++) {
                if (A[at[i], at[j]] != 0) {
                    c  = (XY[i, 1] + x, XY[i, 2] + y, XY[j, 1] + x, XY[j, 2] + y, A[at[i], at[j]])
                    ok = ok & min(rowmax(abs(E :- c))) < 1e-12
                }
            }
        }
    }
    teg_say(ok, "labels on their circles and links between them, in every panel")
    // every outline point is rad from a label's circle: compare with the centers of all panels
    F = st_data(., ("ox", "oy"))
    F = select(F, F[., 1] :< .)
    c = N[., 1], N[., 2] - (N[., 3] :< .) * .2 * rad
    ok = 1
    for (i = 1; i <= rows(F); i++) {
        ok = ok & min(abs(sqrt((c[., 1] :- F[i, 1]):^2 + (c[., 2] :- F[i, 2]):^2) :- rad)) < 1e-10
    }
    teg_say(ok, "the outlines are circles around the items")
    F = st_data(., ("fx", "fy", "tx", "ty"))
    teg_say(min(F[., 2]) >= strtoreal(st_local("yhi")) + .17 - high & max(F[., 1]) <= strtoreal(st_local("wide")) - one / 2 & max(F[., 4]) < strtoreal(st_local("yhi")) + .17, "all of it is inside the frame")
}
end

mata: teg_pure()

mata:
// the parts of the circle of item i (its row in the drawing) in panel k, from the coordinates (vx, vy) and slots vs:
// slot, where the part starts and how much it covers, as shares of the circle, counterclockwise from the top
real matrix teg_parts(string rowvector v, real scalar i, real scalar k, real scalar p)
{
    real matrix D, out
    real rowvector c, was
    real scalar q, r, rad, t, fresh

    c    = st_data((k - 1) * p + i, ("nx", "ny", "ly"))
    rad  = strtoreal(st_local("rad"))
    c    = (c[1], c[2] - (c[3] < .) * .2 * rad)
    D    = st_data(., v)
    out  = J(0, 3, .)
    fresh  = 1
    was  = c
    for (r = 1; r <= rows(D); r++) {
        if (D[r, 1] >= .) {
            fresh = 1
            continue
        }
        q = sqrt((D[r, 1] - c[1])^2 + (D[r, 2] - c[2])^2)
        // other circles, and the center of a filled part
        if (abs(q - rad) > 1e-9) {
            continue
        }
        if (fresh) {
            t   = arg(C(D[r, 2] - c[2], c[1] - D[r, 1])) / (2 * pi())
            t   = (t < -1e-9 ? t + 1 : t)
            out = out \ (D[r, 3], t, 0)
            fresh = 0
        }
        else {
            t = arg(C((D[r, 1] - c[1]) * (was[1] - c[1]) + (D[r, 2] - c[2]) * (was[2] - c[2]),
                      (was[1] - c[1]) * (D[r, 2] - c[2]) - (was[2] - c[2]) * (D[r, 1] - c[1])))
            out[rows(out), 3] = out[rows(out), 3] + t / (2 * pi())
        }
        was = D[r, (1, 2)]
    }
    return(out)
}
void teg_split(real scalar i, real scalar k, real matrix want, string scalar what)
{
    real matrix A, B

    A = teg_parts(("ox", "oy", "os"), i, k, 4)
    B = teg_parts(("fx", "fy", "fs"), i, k, 4)
    teg_say(rows(A) == rows(want) ? max(abs(A - want)) < 1e-9 : 0, "outline: " + what)
    teg_say(rows(B) == rows(want) ? max(abs(B - want)) < 1e-9 : 0, "filled: " + what)
}
end

* ---- 3 ------------------------------------------------------------------------
matrix TEG_A = (0, .4, .3, 0 \ .4, 0, .2, .1 \ .3, .2, 0, .3 \ 0, .1, .3, 0)
matrix TEG_1 = (.7, .1 \ .6, .4 \ .1, .1 \ 0, -.8)
matrix TEG_2 = (.1, .7, 0 \ .4, .6, .3 \ .1, .1, .2 \ .8, 0, 0)
program teg_draw
    args names titles plain
    forvalues i = 1/5 {
        local lb`i' v`i'
    }
    quietly drop _all
    set seed 1
    mata: dwlsmv_netdraw("TEG_A", "TEG_P", "lb")
    mata: st_matrix("TEG_S", dwlsmv_net_slots(tokens("`names'")))
    mata: dwlsmv_netpanels("TEG_P", "`names'", "TEG_S", "`titles'", .3, `plain')
    local K = `: word count `names'' + `plain'
    mata: teg_panel("TEG_P", `K')
    c_local ncol `ncol'
    c_local top `top'
    c_local rad `rad'
end
teg_draw "TEG_1 TEG_2" "a b" 0
teg_ck `=(`ncol' == 2) & (`top' == 3)' two panels side by side, three colors
teg_ck `=(let[1] == "A") & (let[2] == "AB") & (let[3] == "") & (let[4] == "B")' letters of the first panel
teg_ck `=(let[5] == "A") & (let[6] == "ABC") & (let[7] == "") & (let[8] == "B")' letters of the second, factors in another order
teg_ck `=(ly[3] == .) & (ly[7] == .) & (ly[1] < ny[1])' the gray item has no second line
quietly count if bin < .
teg_ck `=r(N) == 10' five links in each panel
quietly count if fs == 0 & fx < .
teg_ck `=r(N) == 2*73' the gray circle once in each panel
mata: teg_split(2, 1, (1, 0, .6 \ 2, .6, .4), "two factors, .6 and .4, from the top")
* the factors of panel 2 are in another order: .4 is on B, .6 on A, .3 on C
mata: teg_split(2, 2, (1, 0, 6/13 \ 2, 6/13, 4/13 \ 3, 10/13, 3/13), "three factors, in the order of the letters")
mata: teg_split(4, 1, (2, 0, 1), "one factor, negative: a whole circle")
mata: teg_split(3, 2, (0, 0, 1), "gray: a whole circle")
teg_draw "TEG_1" "a b" 1
teg_ck `=(`ncol' == 2) & (let[1] == "") & (let[4] == "") & (let[5] == "A") & (let[8] == "B")' the panel without colors comes first
teg_draw "TEG_1 TEG_1 TEG_1" "a b c" 0
teg_ck `=`ncol' == 3' three in a row
teg_draw "TEG_1 TEG_1 TEG_1 TEG_1" "a b c d" 0
teg_ck `=`ncol' == 2' four in two rows
teg_draw "TEG_1 TEG_1 TEG_1 TEG_1 TEG_1" "a b c d e" 0
teg_ck `=`ncol' == 3' five in two rows

* an item without links before the others: colors and labels go by the item's own row
matrix TEG_B = TEG_A
matrix TEG_A = J(5, 5, 0)
matrix TEG_A[2, 2] = TEG_B
matrix TEG_3 = (.9, .9) \ TEG_1
teg_draw "TEG_3" "a" 0
teg_ck `=(lab[1] == "v2") & (let[1] == "A") & (let[2] == "AB") & (let[3] == "") & (let[4] == "B")' the first item has no links: the others keep their own colors
mata: teg_split(2, 1, (1, 0, .6 \ 2, .6, .4), "and their own shares")
matrix TEG_A = TEG_B

* ---- 4, 5 ----------------------------------------------------------------------
quietly import delimited using "fixtures/data/itemscreen_clean.csv", clear delimiters(",") varnames(1)
* sorted first: another order of the observations moves the loadings by about 1e-10
gsort -q2 q3
quietly itemscreen q1-q12
matrix TEG_L = r(links)
forvalues m = 2/3 {
    local fl = cond(`m' == 2, "F1 F2", "F1 F2 F3")
    quietly dwlsmv (`fl' -> q1-q12), efa(`fl')
    teg_ck `=e(converged) == 1' premise: the standalone fit at m = `m' converged
    matrix TEG_F`m' = e(Lambda_b1)
}
set seed 4711
quietly dwlsmv (F1 -> q1 q2 q3 q4)
teg_stamp TEG_X
quietly efacompare q1-q12, maxfactors(3)
matrix TEG_T0 = r(table)
matrix TEG_R0 = r(R)
local names0 : r(matrices)
teg_ck `="`names0'" != "" & `: list sizeof names0' == 4 & `: list posof "links" in names0' == 0' without graph() the four matrices of 0.10.0: `names0'
teg_log efacompare q1-q12, maxfactors(3) graph(3 2) name(teg1, replace)
local rc $TEG_RC
matrix TEG_T1 = r(table)
matrix TEG_R1 = r(R)
matrix TEG_L1 = r(links)
matrix TEG_G2 = r(loadings_2)
matrix TEG_G3 = r(loadings_3)
matrix TEG_S = r(letters)
local cut = r(cutoff)
local names1 : r(matrices)
teg_ck `=`rc' == 0' graph(3 2): rc `rc'
teg_stamp TEG_Y
teg_ck `=`"$TEG_X"' == `"$TEG_Y"'' data, sort order, e() and random-number state are as before
teg_ck `=mreldif(TEG_L, TEG_L1) == 0' r(links) is itemscreen's, exactly
teg_ck `=(mreldif(TEG_F2, TEG_G2) == 0) & (mreldif(TEG_F3, TEG_G3) == 0)' r(loadings_#) is the standalone fit's, exactly
teg_ck `=(mreldif(TEG_T0, TEG_T1) == 0) & (mreldif(TEG_R0, TEG_R1) == 0)' the table and r(R) are as without graph()
mata: st_local("a", strofreal(st_matrix("TEG_S") == dwlsmv_net_slots(("TEG_F2", "TEG_F3"))))
local rn : rownames TEG_S
local cn : colnames TEG_S
teg_ck `=`a' & ("`rn'" == "m2 m3") & ("`cn'" == "F1 F2 F3")' r(letters), rows `rn', columns `cn'
teg_ck `=(`cut' == .3) & (`: list sizeof names1' == 8)' r(cutoff) `cut'; matrices `names1'
teg_in 1 "2 factors: A = F1, B = F2"
teg_in 1 "its loading is .30 or more in absolute value"
teg_in 1 "is divided in proportion to those loadings, signs ignored"
teg_in 1 "The loadings with their signs are in r(loadings_#)"
teg_in 1 "the network was not used to choose one"
teg_in 1 "in 18 steps of .05"
teg_in 0 "Warning"
teg_in 0 "smoothed"
teg_in 0 "communality is above 1"
mata: st_local("w", strofreal(teg_wide()))
teg_ck `=`w' <= 80' no line over 80 columns: `w'
quietly graph export "$TEG_SVG", name(teg1) as(svg) replace
mata: st_local("a", strofreal(teg_svg(">q1<") == 2 & teg_svg(">EFA: 2 factors<") == 1 & teg_svg(">EFA: 3 factors<") == 1 & teg_svg(">No colors<") == 0))
teg_ck `a' two panels with their titles
quietly efacompare q1-q12, maxfactors(3) graph(2) name(teg1, replace)
quietly graph export "$TEG_SVG", name(teg1) as(svg) replace
mata: st_local("a", strofreal(teg_svg(">q1<") == 2 & teg_svg(">EFA: 2 factors<") == 1 & teg_svg(">No colors<") == 1))
teg_ck `a' one number of factors: the graph without colors beside it
mata: st_local("a", strofreal(teg_svg("<text")))
quietly graph describe teg1
* 24 labels, 2 titles and at most 12 letters
teg_ck `=(`a' > 26) & (`a' <= 38)' no other text on the graph: `a' texts
capture noisily efacompare q1-q12, maxfactors(3) graph(1 2) name(teg1, replace) note("My own note") labsize(5) ///
    labels(a b c d e f g h i j k "two words") cutoff(.5) saving(`"`gph'"', replace)
teg_ck `=_rc == 0' m = 1 in the list, and all the options
teg_ck `=r(cutoff) == .5' r(cutoff) with cutoff(.5)
quietly graph export "$TEG_SVG", name(teg1) as(svg) replace
mata: st_local("a", strofreal(teg_svg(">EFA: 1 factor<") == 1 & teg_svg(">two words<") == 2 & teg_svg(">My own note<") == 1 & teg_svg(">q1<") == 0))
teg_ck `a' labels(), note() and a title in the singular
capture confirm file "`gph'"
if _rc capture confirm file "`gph'.gph"
teg_ck `=_rc == 0' saving() writes the graph

* a graph that fails after the fits: the message, and the results are there
capture graph drop teg5
teg_stamp TEG_X
teg_log efacompare q1-q12, maxfactors(2) graph(1 2) name(teg5) note("x", nosuchoption)
matrix TEG_T1 = r(table)
matrix TEG_L1 = r(links)
teg_ck `=($TEG_RC == 0) & (rowsof(TEG_T1) == 2) & (mreldif(TEG_L, TEG_L1) == 0)' a graph that fails keeps the results: rc $TEG_RC
teg_in 1 "The graph was not drawn, or not saved"
teg_stamp TEG_Y
teg_ck `=`"$TEG_X"' == `"$TEG_Y"'' and the state is as before
* a number of factors skipped
quietly efacompare q1-q12, maxfactors(3) graph(1 3) name(teg1, replace)
matrix TEG_S = r(letters)
teg_ck `=(rowsof(TEG_S) == 2) & (el(TEG_S, 1, 1) == 1) & (el(TEG_S, 1, 2) == .) & (el(TEG_S, 2, 1) + el(TEG_S, 2, 2) + el(TEG_S, 2, 3) == 6)' graph(1 3): letters for m = 1 and m = 3

* ---- 6: an item without links --------------------------------------------------
quietly import delimited using "fixtures/data/itemscreen_unlinked.csv", clear delimiters(",") varnames(1)
teg_log efacompare q1-q9, maxfactors(2) graph(2) name(teg2, replace)
teg_ck `=$TEG_RC == 0' an item without links: rc $TEG_RC
teg_in 1 "no links in the network, and removed from the graph: q9."
quietly graph export "$TEG_SVG", name(teg2) as(svg) replace
mata: st_local("a", strofreal(teg_svg(">q9<") == 0 & teg_svg(">q8<") == 2))
teg_ck `a' q9 is in no panel

* ---- 7: by the private subprogram ----------------------------------------------
matrix TEG_I = (.1, 50, .5, 1, 0, .5, 0, 0, 1, 2)
matrix TEG_T = (1, 2, 1 \ 2, 2, 1 \ 3, 1, 2 \ 4, 1, 3 \ 5, 0, 4), J(5, 13, 0)
mata: st_matrix("TEG_S", dwlsmv_net_slots(("TEG_1")))
capture graph drop teg3
teg_log _efacompare_graph, items(w x y z) links(TEG_A) info(TEG_I) tab(TEG_T) slots(TEG_S) cutoff(.25) ms(2) bad(3 4 5) lnames(TEG_1) name(teg3)
teg_ck `=$TEG_RC == 0' some numbers of factors failed: rc $TEG_RC
teg_in 1 "no panel for m = 3, because the fit did not converge."
teg_in 1 "no panel for m = 4, because the rotation failed."
teg_in 1 "no panel for m = 5, because there were no usable starting values."
teg_in 1 "its loading is .25 or more"
teg_in 0 "A letter goes to the factor whose loadings"
quietly graph export "$TEG_SVG", name(teg3) as(svg) replace
mata: st_local("a", strofreal(teg_svg(">No colors<") == 1 & teg_svg(">EFA: 2 factors<") == 1))
teg_ck `a' the one that is left has the graph without colors beside it
* letters that differ from the factors' numbers, and the colors
mata: st_matrix("TEG_S", dwlsmv_net_slots(("TEG_1", "TEG_2")))
teg_log _efacompare_graph, items(w x y z) links(TEG_A) info(TEG_I) tab(TEG_T) slots(TEG_S) cutoff(.3) ms(2 3) lnames(TEG_1 TEG_2) name(teg3, replace)
teg_in 1 "3 factors: A = F2, B = F1, C = F3"
teg_in 1 "A letter goes to the factor whose loadings"
quietly graph export "$TEG_SVG", name(teg3) as(svg) replace
mata: st_local("a", strofreal(teg_svg("#257DE0") > 0 & teg_svg("#F47230") > 0 & teg_svg("#00B894") > 0 & teg_svg("#F2A600") == 0))
teg_ck `a' A, B and C have the first three colors, and no other is used
matrix TEG_N = J(4, 9, 0)
matrix TEG_TT = TEG_T \ TEG_T
matrix TEG_N[1, 9] = .8
mata: st_matrix("TEG_S", (1..9))
quietly _efacompare_graph, items(w x y z) links(TEG_A) info(TEG_I) tab(TEG_TT) slots(TEG_S) cutoff(.3) ms(9) lnames(TEG_N) name(teg3, replace)
quietly graph export "$TEG_SVG", name(teg3) as(svg) replace
mata: st_local("a", strofreal(teg_svg("#257DE0") > 0 & teg_svg("#F47230") == 0 & teg_svg(">I<") == 1))
teg_ck `a' the ninth factor has the first color again, and the letter I
mata: st_matrix("TEG_S", dwlsmv_net_slots(("TEG_1")))
matrix TEG_I[1, 7] = 1
matrix TEG_T[2, 14] = 1
teg_log _efacompare_graph, items(w x y z) links(TEG_A) info(TEG_I) tab(TEG_T) slots(TEG_S) cutoff(.3) ms(2) lnames(TEG_1) name(teg3, replace)
teg_in 1 "communality is above 1 at m = 2"
teg_in 1 "It was smoothed for the network only"
capture graph drop teg3
teg_log _efacompare_graph, items(w x y z) links(TEG_A) info(TEG_I) tab(TEG_T) slots(none) cutoff(.3) bad(3 4) name(teg3)
teg_ck `=$TEG_RC == 0' all failed: rc $TEG_RC
teg_in 1 "so no graph was drawn"
teg_in 1 "It was smoothed for the network only"
quietly graph dir, memory
local have `r(list)'
teg_ck `=`: list posof "teg3" in have' == 0' and no graph
matrix TEG_0 = J(4, 4, 0)
teg_log _efacompare_graph, items(w x y z) links(TEG_0) info(TEG_I) tab(TEG_T) slots(TEG_S) cutoff(.3) ms(2) lnames(TEG_1) name(teg3)
teg_ck `=$TEG_RC == 0' no item with a link: rc $TEG_RC
teg_in 1 "no item has a link in the network, so no graph was drawn"
* the whole command when the one m asked for fails: Case F's m = 4 at N = 500, a not-converged fit if any
quietly import delimited using "fixtures/data/case_F.csv", clear delimiters(",") varnames(1)
quietly ds
local its `r(varlist)'
quietly efacompare `its' in 1/500
matrix TEG_T = r(table)
local bad 0
forvalues m = 1/`=rowsof(TEG_T)' {
    if el(TEG_T, `m', 3) != 1 local bad `m'
}
teg_ck `=`bad' > 0' premise: a number of factors fails (m = `bad')
capture graph drop teg4
teg_log efacompare `its' in 1/500, graph(`bad') name(teg4)
local names2 : r(matrices)
matrix TEG_T2 = r(table)
teg_ck `=($TEG_RC == 0) & (mreldif(TEG_T, TEG_T2) == 0)' the only number of factors asked for failed: rc $TEG_RC, the table as usual
teg_in 1 "no panel for m = `bad'"
local a : list posof "links" in names2
local b : list posof "letters" in names2
teg_ck `=(`a' > 0) & (`b' == 0)' r(links) but no r(letters)

* ---- 8, 5 ----------------------------------------------------------------------
quietly import delimited using "fixtures/data/itemscreen_clean.csv", clear delimiters(",") varnames(1)
quietly generate str1 s = "a"
gsort -q2 q3
quietly dwlsmv (F1 -> q1 q2 q3 q4)
set seed 99
teg_stamp TEG_X
teg_rc 198 "graph() must list whole numbers" efacompare q1-q4, graph(1.5)
teg_rc 198 "graph() must list whole numbers" efacompare q1-q4, graph(0 1)
teg_rc 198 "graph() must list whole numbers" efacompare q1-q4, graph(two)
teg_rc 198 "graph() lists 2 twice" efacompare q1-q8, graph(2 1 2)
teg_rc 198 "graph(4) is above the largest number of factors fitted, 3" efacompare q1-q12, maxfactors(3) graph(2 4)
teg_rc 198 "graph(2) is above the largest number of factors fitted, 1" efacompare q1-q4, graph(2)
foreach c in 0 1 -.3 . big {
    teg_rc 198 "cutoff() must be a number above 0 and below 1" efacompare q1-q4, graph(1) cutoff(`c')
}
teg_rc 198 "labels() has 3 labels for 4 items" efacompare q1-q4, graph(1) labels(a b c)
teg_rc 198 "labsize() must be a positive number" efacompare q1-q4, graph(1) labsize(0)
foreach o in "cutoff(.4)" "labels(a b c d)" "labsize(5)" "note(x)" "name(x)" "saving(x)" {
    teg_rc 198 "is an option of the graph" efacompare q1-q4, `o'
}
teg_rc 110 "graph teg1 already exists" efacompare q1-q4, graph(1) name(teg1)
tempfile there
* without its .tmp (Windows), which saving() would take as the file type
mata: st_local("there", pathrmsuffix(st_local("there")))
quietly save "`there'.gph"
teg_rc 602 "already exists; use saving(, replace)" efacompare q1-q4, graph(1) saving("`there'")
foreach o in ", replace" " ,replace" {
    capture efacompare q1-q4, graph(1) saving("`there'"`o') name(teg6, replace)
    teg_ck `=_rc == 0' saving(`o') overwrites, rc `=_rc'
}
erase "`there'.gph"
teg_rc 198 "invalid name" efacompare q1-q4, graph(1) name(1st)
teg_rc 198 "name() takes one name" efacompare q1-q4, graph(1) name(a b, replace)
* a constant item is refused by the fit at m = 1, as without graph()
teg_stamp TEG_Y
teg_ck `=`"$TEG_X"' == `"$TEG_Y"'' data, sort order, e() and random-number state are as before, after errors
quietly replace q4 = 1
capture efacompare q1-q4
local rc = _rc
teg_log efacompare q1-q4, graph(1)
teg_ck `=($TEG_RC == 3498) & (`rc' == 3498)' a constant item: rc $TEG_RC, without graph() `rc'
teg_in 0 "the network for graph()"

if $TEG_NF {
    display as error "test_efacompare_graph: $TEG_NF check(s) failed"
    exit 9
}
display as result "test_efacompare_graph: all checks passed"
exit 0
