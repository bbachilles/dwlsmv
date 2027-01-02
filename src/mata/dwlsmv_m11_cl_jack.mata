*! dwlsmv -- Module 11: vce(cluster id), between the ado-files and the clustered routines (spec Module 12, Clustered data)
*!
*! Executed under StataMP 18 on 2026-12-30: test_cluster.do, test_cluster_ref.do
*!
*!     void dwlsmv_m11_cl_jack(real scalar opt, string scalar indlist, string scalar clvar, string scalar gvar,
*!                             string scalar gvalslist)
*!     real rowvector dwlsmv_m11_cl_post(struct dwlsmv_fit scalar fit, struct dwlsmv_stage1 vector sts)
*!     void dwlsmv_m11_cl_df(string scalar vn, string scalar un, string scalar dn)
*!
*! dwlsmv_m11_cl_jack(): after Stage 1 and before the fit. opt: 1 jackknife, 0 nojackknife, -1 not said, and then
*! the jackknife is used when the effective number of clusters from sizes is below 20 (CS-7), that is below
*! 20 - 1e-8, since 20 equal clusters must not depend on rounding. Fills sdel in the external dwlsmv_m11_st.
*! Locals: cl_jk (0/1), cl_eff, cl_J, cl_Jg (a list, one count per group).
*!
*! dwlsmv_m11_cl_post(): nu for each free parameter, and the locals cl_T3u and cl_pu, T3 and its p-value without
*! the correction for few clusters. dwlsmv_m11_cl_rows() spreads nu over the rows of e(b).
*!
*! dwlsmv_m11_cl_df(): nu for the rotated estimates of an efa() fit, one group: from the diagonals of their
*! covariance (vn) and of the same matrix at the person level (un). The row dn has vn's names.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

void dwlsmv_m11_cl_jack(real scalar opt, string scalar indlist, string scalar clvar, string scalar gvar,
                        string scalar gvalslist)
{
    struct dwlsmv_stage1 scalar st
    struct dwlsmv_stage1 vector sts
    pointer(real matrix) colvector Y
    pointer(transmorphic) matrix C
    real rowvector Jg
    real scalar g, G, eff, jk
    pointer() scalar p

    p = findexternal("dwlsmv_m11_st")
    if (gvar == "") {
        st     = *p
        sts    = dwlsmv_stage1(1, 1)
        sts[1] = st
        Y      = J(1, 1, NULL)
        Y[1]   = findexternal("dwlsmv_m11_Y")
    }
    else {
        sts = *p
        Y   = *findexternal("dwlsmv_m11_Yg")
    }
    C   = *findexternal("dwlsmv_m11_cl")
    G   = length(sts)
    eff = dwlsmv_cl_effn(sts)
    jk  = opt
    if (opt == -1) {
        jk = (eff < 20 - 1e-8)
    }
    if (jk) {
        dwlsmv_cl_keep(sts, Y, C, tokens(indlist), clvar, gvar, tokens(gvalslist))
        if (gvar == "") {
            *p = sts[1]
        }
        else {
            *p = sts
        }
    }
    Jg = J(1, G, .)
    for (g = 1; g <= G; g++) {
        Jg[g] = rows(sts[g].nclus)
    }
    st_local("cl_jk",  strofreal(jk))
    st_local("cl_eff", strofreal(eff, "%21.0g"))
    st_local("cl_J",   strofreal(sum(Jg)))
    st_local("cl_Jg",  invtokens(strofreal(Jg)))
}

real rowvector dwlsmv_m11_cl_post(struct dwlsmv_fit scalar fit, struct dwlsmv_stage1 vector sts)
{
    real rowvector t, ab
    real scalar T, p

    T = fit.T_raw
    p = .
    if (fit.D_stat > 0) {
        t  = dwlsmv_cl_t3(fit.Delta, sts, fit.D_stat)
        ab = dwlsmv_scaleshift(t[1], t[2], fit.D_stat)
        T  = ab[1] * T + ab[2]
        p  = chi2tail(fit.D_stat, T)
    }
    st_local("cl_T3u", strofreal(T, "%21.0g"))
    st_local("cl_pu",  strofreal(p, "%21.0g"))
    return(dwlsmv_cl_nupar(dwlsmv_cl_vparts(fit.Delta, sts, 2), dwlsmv_cl_vparts(fit.Delta, sts, 0), sts))
}

// nu for the rows of e(b), from a row's free (0/1) and fidx, as the Stata matrix the local cl_dfb names
void dwlsmv_m11_cl_rows(real rowvector nu, real colvector free, real colvector fidx, string matrix stp)
{
    real rowvector d
    real scalar i
    string scalar nm

    d = J(1, rows(free), .)
    for (i = 1; i <= rows(free); i++) {
        if (free[i]) {
            d[i] = nu[fidx[i]]
        }
    }
    nm = st_tempname()
    st_matrix(nm, d)
    st_matrixcolstripe(nm, stp)
    st_local("cl_dfb", nm)
}

void dwlsmv_m11_cl_df(string scalar vn, string scalar un, string scalar dn)
{
    struct dwlsmv_stage1 scalar st

    st = *findexternal("dwlsmv_m11_st")
    st_matrix(dn, dwlsmv_cl_nupar(diagonal(st_matrix(vn))', diagonal(st_matrix(un))', st))
    st_matrixcolstripe(dn, st_matrixcolstripe(vn))
}

end
