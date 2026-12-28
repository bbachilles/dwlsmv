*! dwlsmv -- check C's live oracle reproduces the reference file (release D, session D15a, 2026-12-21)
*!
*! tests/unit/esem_mb_oneblock_ref.txt was written by tools/esem_mb_oneblock_capture.do at six processors, with
*! the library built at b8cc8077 (D12a, 2026-12-19). test_esem_mb_se.do's check C now runs that routine live
*! instead: frozen copies of b8cc8077's dwlsmv_m11_efa_rotate.mata and dwlsmv_m11_efa_se.mata, loaded as
*! ocz_*() by tests/unit/esem_mb_oneblock_oracle.do on top of today's library. This tool shows the frozen copy
*! IS the routine that wrote the file: it repeats the capture (same fit route, oc_fit below, copied unchanged
*! from the capture tool; same cases, blocks and eps), formats every line as the capture did, and compares
*! with the file line for line, exactly. Run it at the capture's processor count (six on the development
*! machine); at another count the file is not expected to match, which is why the test no longer reads it.
*!
*!     cd <repo>; StataMP-64.exe /e do tools/esem_mb_oneblock_reproduce.do   (log: esem_mb_oneblock_reproduce.log)
*!
*! Prints "REPRODUCED <n> of <n> lines" or the differing lines and "NOT REPRODUCED".
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16
clear all
set more off

quietly do tools/build_mlib.do
local here `c(pwd)'
adopath ++ "`here'/build"
adopath ++ "`here'/src/ado"
mata: mata mlib index
display "processors: " c(processors)

do tests/unit/esem_mb_oneblock_oracle.do
display "frozen copies match: $OCZ_frozen_ok; loaded: $OCZ_loaded; reached files moved: [$OCZ_unchanged_bad]; renames: $OCZ_hits"
if "$OCZ_loaded" != "1" {
    display as error "NOT REPRODUCED: the frozen copies were not loaded"
    exit 9
}

mata:
// copies of test_esem_mb_rotate.do's tm_ys, tm_indl, tm_blk, tm_pair, tm_hand (ord 1)
string rowvector oc_ys(real scalar a, real scalar b)
{
    string rowvector r
    real scalar j

    r = J(1, 0, "")
    for (j = a; j <= b; j++) {
        r = r, ("y" + strofreal(j))
    }
    return(r)
}

string rowvector oc_blk(string rowvector fac, string rowvector items)
{
    string rowvector out
    real scalar k, j, i

    out = J(1, 0, "")
    for (k = 1; k <= cols(fac); k++) {
        for (j = 1; j <= cols(items); j++) {
            if (j < k) {
                out = out, ("lambda " + fac[k] + " " + items[j] + " fixed 0")
            }
            else {
                out = out, ("lambda " + fac[k] + " " + items[j] + " free")
            }
        }
        out = out, ("metric unitvariance " + fac[k])
        for (i = 1; i < k; i++) {
            out = out, ("psi " + fac[k] + " " + fac[i] + " fixed 0")
        }
    }
    return(out)
}

string rowvector oc_pair(string rowvector fa, string rowvector fd, string scalar st)
{
    string rowvector out
    real scalar a, d

    out = J(1, 0, "")
    for (d = 1; d <= cols(fd); d++) {
        for (a = 1; a <= cols(fa); a++) {
            out = out, ("psi " + fd[d] + " " + fa[a] + " " + st)
        }
    }
    return(out)
}

string scalar oc_hand(string scalar c)
{
    string rowvector F12, F34, i1, i2, L
    string scalar st

    F12 = ("F1", "F2")
    F34 = ("F3", "F4")
    i1  = oc_ys(1, 6)
    i2  = oc_ys(7, 12)
    if (c == "m1") {
        L = (("factor F1 F3 F4", "ind " + invtokens(oc_ys(1, 12))), oc_blk(("F1"), i1), oc_blk(F34, i2),
             oc_pair(("F1"), F34, "free"))
        return(invtokens(L, ";"))
    }
    if (c == "mbi") {
        i2 = ("y4", i2)
    }
    st = (c == "mbz" ? "fixed 0" : "free")
    L = (("factor F1 F2 F3 F4", "ind " + invtokens(oc_ys(1, 12))), oc_blk(F12, i1), oc_blk(F34, i2),
         oc_pair(F12, F34, st))
    if (c == "mbr") {
        L = (L, "rescov y2 y8 free")
    }
    return(invtokens(L, ";"))
}

// the fit (tm_fit's route); fills the Stata matrices OC_bn (every table row) and OC_V (e(V) scale);
// leaves the Stage 1 external dwlsmv_m11_st, which dwlsmv_m11_efa_se() reads
string scalar oc_fit(string scalar c)
{
    struct dwlsmv_stage1 scalar st
    struct dwlsmv_parmap scalar par
    struct dwlsmv_fit    scalar fit
    pointer(struct dwlsmv_stage1 scalar) scalar pst
    string scalar txt
    string rowvector lines, ind, fac
    string matrix stp
    real colvector endo
    real rowvector bvec
    real matrix V, Vf
    real scalar i, j

    txt   = oc_hand(c)
    lines = tokens(txt, ";")
    lines = select(lines, lines :!= ";")
    fac   = tokens(substr(lines[1], 8, .))
    ind   = tokens(substr(lines[2], 5, .))
    st    = dwls_sample_stats(st_data(., ind), J(cols(ind), 1, 4))
    par   = dwls_identify(subinstr(txt, ";", char(10)), st.map)
    fit   = dwls_fit(st, par)
    if (fit.converged != 1) {
        _error(3498, "oc_fit: the echelon fit did not converge")
    }
    dwls_inference(fit)
    endo = J(cols(fac), 1, 0)
    stp  = dwlsmv_m11_stripe(par, st.map, ind, fac, endo, "")
    bvec = J(1, par.nall, .)
    V    = J(par.nall, par.nall, 0)
    Vf   = dwlsmv_ev(fit.acov, st.N)
    for (i = 1; i <= par.nall; i++) {
        bvec[i] = (par.free[i] ? fit.theta[par.fidx[i]] : par.value[i])
        for (j = 1; j <= par.nall; j++) {
            if (par.free[i] & par.free[j]) {
                V[i, j] = Vf[par.fidx[i], par.fidx[j]]
            }
        }
    }
    st_matrix("OC_bn", bvec)
    st_matrixcolstripe("OC_bn", stp)
    st_matrix("OC_V", V)
    st_matrixcolstripe("OC_V", stp)
    st_matrixrowstripe("OC_V", stp)
    rmexternal("dwlsmv_m11_st")
    pst  = crexternal("dwlsmv_m11_st")
    *pst = st
    return(txt)
}

// every line of case c, formatted as the capture wrote it
string colvector rp_lines(string scalar c)
{
    external string colvector OCZ_RC, OCZ_RW, OCZ_RY, OCZ_RX
    external real colvector OCZ_RK
    string colvector out
    real scalar s, i

    s = ocz_case(c, "OC_bn", "OC_V", oc_fit(c))
    if (s != 0) {
        _error(3498, "rp_lines: the frozen dwlsmv_m11_efa_se() did not return 0")
    }
    out = J(rows(OCZ_RC), 1, "")
    for (i = 1; i <= rows(OCZ_RC); i++) {
        out[i] = OCZ_RC[i] + char(9) + strofreal(OCZ_RK[i]) + char(9) + OCZ_RW[i] + char(9) + OCZ_RY[i] +
                 char(9) + OCZ_RX[i]
    }
    return(out)
}
end

mata: RP_new = J(0, 1, "")
foreach c in mbf mbz mbi mbr m1 {
    local f = cond("`c'" == "m1", "mbf", "`c'")
    import delimited using "fixtures/data/esem_mb_`f'.csv", clear varnames(1) delimiters(",")
    mata: RP_new = RP_new \ rp_lines("`c'")
}
mata:
RP_ref = cat("tests/unit/esem_mb_oneblock_ref.txt")
RP_ref = select(RP_ref, strlen(RP_ref) :> 0)
RP_bad = 0
for (RP_i = 1; RP_i <= max((rows(RP_ref), rows(RP_new))); RP_i++) {
    if (RP_i > rows(RP_ref) | RP_i > rows(RP_new)) {
        RP_bad = RP_bad + 1
    }
    else if (RP_ref[RP_i] != RP_new[RP_i]) {
        RP_bad = RP_bad + 1
        if (RP_bad <= 20) {
            printf("line %g\n  file: %s\n  live: %s\n", RP_i, RP_ref[RP_i], RP_new[RP_i])
        }
    }
}
if (RP_bad == 0 & rows(RP_ref) == rows(RP_new) & rows(RP_ref) > 0) {
    printf("REPRODUCED %g of %g lines\n", rows(RP_new), rows(RP_ref))
}
else {
    printf("NOT REPRODUCED: %g lines differ (file %g lines, live %g)\n", RP_bad, rows(RP_ref), rows(RP_new))
}
end
