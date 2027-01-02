*! Stage 1 on every committed raw-data fixture, printed exactly (%21x), to compare two commits bit for bit.
*!     do tools/dump_stage1.do outfile       (repository root; use a file outside the repository)
*! Written 2026-12-29 for the move of the pair rules into dwlsmv_ss_pairs() (itemscreen, spec Module 12). It
*! calls dwls_sample_stats() with keep_bound 0 and 1 and prints rc, s, bound, psibar and a digest of Gamma.
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek
args out
version 16
clear all
set more off
quietly do tools/build_mlib.do
adopath ++ "`c(pwd)'/build"
mata: mata mlib index
mata:
void ds1_run(string scalar fn, real scalar kb, string scalar cs, string scalar vars)
{
    struct dwlsmv_stage1 scalar st
    real matrix X, Y
    real colvector K, u, x, r
    real scalar j, h, fh
    X = st_data(., tokens(vars))
    X = select(X, rowmissing(X) :== 0)
    Y = J(rows(X), cols(X), 0)
    K = J(cols(X), 1, 0)
    for (j = 1; j <= cols(X); j++) {
        x = X[., j]
        u = uniqrows(x)
        r = J(rows(x), 1, 0)
        for (h = 2; h <= rows(u); h++) r = r + (x :>= u[h])
        Y[., j] = r
        K[j] = rows(u)
    }
    st = dwls_sample_stats(Y, K, kb)
    fh = fopen(fn, "a")
    fput(fh, cs + " kb " + strofreal(kb) + " N " + strofreal(st.N))
    for (j = 1; j <= rows(st.s); j++) fput(fh, "s " + strofreal(st.s[j], "%21x"))
    fput(fh, "bound " + invtokens(strofreal(st.bound')))
    fput(fh, "psibar " + strofreal(quadsum(st.psibar), "%21x") + " " + strofreal(max(abs(st.psibar)), "%21x"))
    for (j = 1; j <= rows(st.Gamma); j++) fput(fh, "G " + strofreal(quadsum(st.Gamma[j, .]), "%21x") + " " + strofreal(quadsum(st.Gamma[j, .] :^ 3), "%21x"))
    fclose(fh)
}
end
capture erase "`out'"
local fs : dir "fixtures/data" files "*.csv"
local fs : list sort fs
foreach f of local fs {
    quietly import delimited using "fixtures/data/`f'", clear delimiters(",") varnames(1)
    * integer items with 2 to 7 categories only: ids, covariates and Gamma-size limits are out of scope here
    local v ""
    quietly ds, has(type numeric)
    foreach x in `r(varlist)' {
        quietly levelsof `x'
        if r(r) >= 2 & r(r) <= 7 & !inlist("`x'", "x", "g", "group", "grp", "id", "rep") local v `v' `x'
    }
    if `: word count `v'' < 2 | _N > 20000 continue
    foreach kb in 0 1 {
        capture noisily mata: ds1_run("`out'", `kb', "`f'", "`v'")
        local rc = _rc
        file open h using "`out'", write append text
        file write h "`f' kb `kb' rc `rc'" _n
        file close h
    }
}
display "dump_stage1: done"
