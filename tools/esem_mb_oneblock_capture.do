*! dwlsmv -- capture the one-block covariance oracle for test_esem_mb_se.do (release D, session D12a)
*!
*! Run ONCE, at the commit before D12a's rewrite of dwlsmv_m11_efa_se() (origin/main b8cc8077), by the
*! main session on 2026-12-19. For each exogenous two-block D8 case (mbf mbz mbi mbr; blocks "F1 F2 | F3 F4",
*! eps 1e-4) and the m = 1 case (blocks "F1 | F3 F4", eps by Mplus's rule), and for each block k, it rotates
*! block k ALONE with the single-block routines of that commit (dwlsmv_m11_efa_rotate() with efa() = block k:
*! every other factor, the other block's included, is an outside factor) and runs the single-block
*! dwlsmv_m11_efa_se(). It writes, for that block: Lambda, Phi and the covariance of the rotated block
*! loadings and block factor correlations (rows and columns by e(b) name), every value in %21x, to
*! tests/unit/esem_mb_oneblock_ref.txt. Line: case <TAB> block <TAB> what <TAB> key <TAB> value.
*! Each value is read back with strtoreal() and asserted equal before it is written.
*!
*! The fit route is test_esem_mb_rotate.do's tm_fit (hand echelon texts, tm_hand copied below).
*!
*!     StataMP-64.exe /e do <repo>/tools/esem_mb_oneblock_capture.do <repo>
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek
args repo
version 16
clear all
set more off
cd "`repo'"
quietly do tools/build_mlib.do
local here `c(pwd)'
adopath ++ "`here'/build"
adopath ++ "`here'/src/ado"
mata: mata mlib index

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

string scalar oc_hex(real scalar x)
{
    string scalar s

    s = strtrim(sprintf("%21x", x))
    if (strtoreal(s) != x) {
        _error(3498, "oc_hex: a value does not read back")
    }
    return(s)
}

void oc_line(real scalar fh, string scalar c, real scalar k, string scalar what, string scalar key,
             string scalar val)
{
    fput(fh, c + char(9) + strofreal(k) + char(9) + what + char(9) + key + char(9) + val)
}

void oc_case(real scalar fh, string scalar c)
{
    string scalar txt, efa, epsilon
    string rowvector blocks, lab
    string matrix rst, rs
    real matrix L, Phi, Vr
    real colvector keep
    real scalar k, i, j, s

    txt    = oc_fit(c)
    blocks = (c == "m1" ? ("F1", "F3 F4") : ("F1 F2", "F3 F4"))
    for (k = 1; k <= cols(blocks); k++) {
        efa     = blocks[k]
        lab     = tokens(efa)
        epsilon = (c == "m1" ? "" : ".0001")
        dwlsmv_m11_efa_rotate("OC_bn", txt, epsilon, "", "OC_rb", "OC_L", "OC_P", efa)
        s = dwlsmv_m11_efa_se("OC_bn", "OC_V", txt, "OC_rb", "OC_L", "OC_P", "OC_Vr", efa)
        if (s != 0) {
            _error(3498, "oc_case: dwlsmv_m11_efa_se() did not return status 0")
        }
        oc_line(fh, c, k, "eps", "-", st_local("rot_eps"))
        L   = st_matrix("OC_L")
        Phi = st_matrix("OC_P")
        rs  = st_matrixrowstripe("OC_L")
        for (i = 1; i <= rows(L); i++) {
            for (j = 1; j <= cols(L); j++) {
                oc_line(fh, c, k, "Lambda", rs[i, 2] + "|" + lab[j], oc_hex(L[i, j]))
            }
        }
        for (i = 1; i <= rows(Phi); i++) {
            for (j = 1; j <= cols(Phi); j++) {
                oc_line(fh, c, k, "Phi", lab[i] + "|" + lab[j], oc_hex(Phi[i, j]))
            }
        }
        // the rotated block loadings and block factor correlations, by e(b) name
        Vr   = st_matrix("OC_Vr")
        rst  = st_matrixcolstripe("OC_Vr")
        keep = J(0, 1, .)
        for (i = 1; i <= rows(rst); i++) {
            if (anyof(lab, rst[i, 2]) & rst[i, 1] != "/") {
                keep = keep \ i
            }
            else if (rst[i, 1] == "/" & substr(rst[i, 2], 1, 4) == "cov(") {
                if (anyof(lab, dwlsmv_m11_efa_psiends(rst[i, 2])[1, 1]) &
                    anyof(lab, dwlsmv_m11_efa_psiends(rst[i, 2])[1, 2])) {
                    keep = keep \ i
                }
            }
        }
        for (i = 1; i <= rows(keep); i++) {
            for (j = 1; j <= rows(keep); j++) {
                oc_line(fh, c, k, "V", rst[keep[i], 1] + ":" + rst[keep[i], 2] + "|" +
                        rst[keep[j], 1] + ":" + rst[keep[j], 2], oc_hex(Vr[keep[i], keep[j]]))
            }
        }
    }
}
end

capture erase "tests/unit/esem_mb_oneblock_ref.txt"
mata: OC_fh = fopen("tests/unit/esem_mb_oneblock_ref.txt", "w")
foreach c in mbf mbz mbi mbr m1 {
    local f = cond("`c'" == "m1", "mbf", "`c'")
    import delimited using "fixtures/data/esem_mb_`f'.csv", clear varnames(1) delimiters(",")
    mata: oc_case(OC_fh, "`c'")
}
mata: fclose(OC_fh)
display "CAPTURE DONE"
