*! dwlsmv -- build the help file's example datasets, build/dwlsmv_example.dta and
*! build/dwlsmv_example_mg.dta (the invariance example, 2026-10-12) and
*! build/dwlsmv_example_so.dta (the second-order example, 0.6.0) and
*! build/dwlsmv_example_mb.dta (the several-blocks example, 0.10.0) and
*! build/dwlsmv_example_anxiety.dta (the itemscreen example, 0.11.0)
*!
*! Decided 2026-10-05 (the user's): the help file's examples use a
*! distributed dataset, dwlsmv_example.dta, not a test fixture. It is the
*! data of fixtures/data/case_E.csv (fixtures/generate/10_fixtures.R),
*! unchanged, with labels: six three-category indicators y1-y6, 5,000
*! observations, generated from two factors with loadings 0.7 and factor
*! correlation 0.5. fixtures/ is only read. The file goes to build/, like the
*! library, and is not committed.
*!
*! Run from the repository root:
*!     StataMP-64.exe /e do tools/build_example.do
*! test_dwlsmv_gaps.do runs it and checks that the fit on the dataset is the
*! fit on case_E.csv, bit for bit.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek
version 16
preserve
import delimited using "fixtures/data/case_E.csv", ///
    clear varnames(1) delimiters(",") stringcols(_all)
quietly destring y1 y2 y3 y4 y5 y6, replace
confirm numeric variable y1 y2 y3 y4 y5 y6
assert _N == 5000
forvalues j = 1/6 {
    assert inlist(y`j', 0, 1, 2)
    label variable y`j' "Item `j' (0, 1, 2)"
}
label data "dwlsmv example: 6 ordinal items, 2 correlated factors (simulated)"
notes _dta: Simulated: y1-y3 load 0.7 on one factor, y4-y6 0.7 on another; factor correlation 0.5; 3 categories; N = 5,000. The data of the dwlsmv test fixture case_E.csv.
compress
capture mkdir build
quietly save "build/dwlsmv_example.dta", replace
restore
display "build_example: build/dwlsmv_example.dta"

* the invariance example (P5-0 (b), approved in principle by the user
* 2026-10-12, pending the packaging check): the data of the fixture
* mg_E.csv (fixtures/generate/98_lavaan_multigroup.R), unchanged except that
* the group variable g is named grp, with labels. fixtures/ is only read.
preserve
import delimited using "fixtures/data/mg_E.csv", clear varnames(1) delimiters(",")
confirm numeric variable g y1 y2 y3 y4 y5
assert _N == 4000
assert inlist(g, 1, 2)
forvalues j = 1/3 {
    assert inlist(y`j', 0, 1, 2, 3)
    label variable y`j' "Item `j' (0-3)"
}
forvalues j = 4/5 {
    assert inlist(y`j', 0, 1)
    label variable y`j' "Item `j' (0, 1)"
}
rename g grp
label variable grp "Group (1 = reference, 2)"
label data "dwlsmv invariance example: 5 ordinal items, 1 factor, 2 groups (simulated)"
notes _dta: Simulated: one factor; y1-y3 four categories, y4-y5 binary; group 1 (N = 1,200) is the reference, group 2 (N = 2,800) has factor mean 0.3, factor variance 1.44 and the same loadings and thresholds. The data of the dwlsmv test fixture mg_E.csv.
compress
quietly save "build/dwlsmv_example_mg.dta", replace
restore
display "build_example: build/dwlsmv_example_mg.dta"

* the second-order example (release B, 0.6.0; owner 2026-11-21, option (a)): the
* data of the fixture case_H.csv (fixtures/generate/93_so_data.R, tier 1),
* unchanged, with labels. fixtures/ is only read.
preserve
import delimited using "fixtures/data/case_H.csv", ///
    clear varnames(1) delimiters(",") stringcols(_all)
quietly destring y*, replace
confirm numeric variable y1 y2 y3 y4 y5 y6 y7 y8 y9 y10 y11 y12 y13
assert _N == 1000
forvalues j = 1/13 {
    assert inlist(y`j', 0, 1, 2, 3)
    label variable y`j' "Item `j' (0-3)"
}
label data "dwlsmv second-order example: 13 ordinal items, 4 factors under 1 (simulated)"
notes _dta: Simulated: y1-y3, y4-y6, y7-y9 and y10-y12 measure four factors (loadings .7 .7 .6), which load .8 .7 .6 .75 (standardized) on one second-order factor; y13 loads .6 on the second-order factor directly; 4 categories; N = 1,000. The data of the dwlsmv test fixture case_H.csv.
compress
quietly save "build/dwlsmv_example_so.dta", replace
restore
display "build_example: build/dwlsmv_example_so.dta"

* the several-blocks example (release D, 0.10.0, session D14): the data of the
* fixture esem_mb_mbp.csv (fixtures/generate/gen_esem_mb_data.R, case mbp, tier 1),
* unchanged, with labels. fixtures/ is only read. The help sets the example's results
* beside the Mplus 8.10 reference for the same data (fixtures/expected/mplus_esem_mb.csv).
preserve
import delimited using "fixtures/data/esem_mb_mbp.csv", ///
    clear varnames(1) delimiters(",") stringcols(_all)
quietly destring y*, replace
confirm numeric variable y1 y2 y3 y4 y5 y6 y7 y8 y9 y10 y11 y12
assert _N == 5000
forvalues j = 1/12 {
    assert inlist(y`j', 0, 1, 2, 3)
    label variable y`j' "Item `j' (0-3)"
}
label data "dwlsmv several-blocks example: 12 ordinal items, 2 efa blocks (simulated)"
notes _dta: Simulated: y1-y6 measure F1 and F2, y7-y12 measure F3 and F4, which F1 and F2 predict; 4 categories; N = 5,000. The data of the dwlsmv test fixture esem_mb_mbp.csv.
compress
quietly save "build/dwlsmv_example_mb.dta", replace
restore
display "build_example: build/dwlsmv_example_mb.dta"

* the itemscreen example (0.11.0; owner 2026-12-31): the data of the fixture
* itemscreen_example.csv (fixtures/generate/gen_itemscreen_example.R, tier 1), unchanged,
* with labels. The items and the answers are made up. fixtures/ is only read.
preserve
import delimited using "fixtures/data/itemscreen_example.csv", ///
    clear varnames(1) delimiters(",") stringcols(_all)
quietly destring worry* tense*, replace
confirm numeric variable worry1 worry2 worry3 worry4 worry5 worry6 worry7 worry8
confirm numeric variable tense1 tense2 tense3 tense4 tense5 tense6 tense7 tense8
assert _N == 1000
label define freq 0 "never" 1 "sometimes" 2 "often" 3 "almost always"
foreach v of varlist worry1-tense8 {
    assert inlist(`v', 0, 1, 2, 3)
    label values `v' freq
}
label variable worry1 "I picture things going wrong"
label variable worry2 "I worry about what tomorrow brings"
label variable worry3 "Small problems grow large in my mind"
label variable worry4 "My mind returns to unfinished matters"
label variable worry5 "I worry about what the next day brings"
label variable worry6 "I fear making the wrong decision"
label variable worry7 "I ask others if things will be okay"
label variable worry8 "Worries spoil my good moments"
label variable tense1 "My shoulders and neck feel tight"
label variable tense2 "My stomach is in knots"
label variable tense3 "It takes me a long time to fall asleep"
label variable tense4 "I clench my jaw without noticing"
label variable tense5 "My heart beats fast even at rest"
label variable tense6 "I wake up at night and stay awake"
label variable tense7 "My breathing is quick and shallow"
label variable tense8 "My hands feel cold or sweaty"
label data "itemscreen example: 16 made-up anxiety items (simulated)"
notes _dta: Made up: the items are not from a published scale, and no one answered them. Simulated from two factors correlated .5, worry1-worry8 (worry) and tense1-tense8 (physical tension), loadings .46 to .66; 4 categories; N = 1,000. worry2 and worry5 are worded almost alike (correlation .92); tense3 and tense6 are both about sleep (.68). The data of the dwlsmv test fixture itemscreen_example.csv.
compress
quietly save "build/dwlsmv_example_anxiety.dta", replace
restore
display "build_example: build/dwlsmv_example_anxiety.dta"
