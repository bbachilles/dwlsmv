*! dwlsmv -- clustered data: the cluster variable, its codes and its refusals (spec Module 12, Clustered data; CR-6, CR-7)
*!
*! Executed under StataMP 18 on 2026-12-30: test_cluster.do, test_cluster_ref.do
*!
*!     pointer(transmorphic) matrix dwlsmv_cl_codes(string scalar touse, string scalar clvar,
*!                                                  string scalar gvar, string scalar gvalslist)
*!     void dwlsmv_cl_check(string scalar touse, string scalar clvar, string scalar gvar, string scalar gvalslist)
*!
*! dwlsmv_cl_codes() returns a 2 x G pointer matrix. Row 1: each group's codes 1..J_g, in the rows' order of the data
*! in memory, numbered in the order of the sorted ids. Row 2: the J_g ids as text, for messages. The id is numeric
*! or string. gvar empty: one group.
*!
*! dwlsmv_cl_check() refuses at rc 459, before anything is estimated: a cluster with members in more than one
*! group, and fewer than 2 clusters in the sample or in a group. Missing ids are the caller's (markout).
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

// codes 1..J of x (one column, numeric or string) in sorted order; lab returns the J values as text
real colvector dwlsmv_cl_code1(transmorphic colvector x, string colvector lab)
{
    transmorphic colvector s
    real colvector o, nw, cl
    real scalar N

    N  = rows(x)
    o  = order(x, 1)
    s  = x[o]
    nw = J(N, 1, 1)
    if (N > 1) {
        nw[|2 \ N|] = (s[|2 \ N|] :!= s[|1 \ N - 1|])
    }
    cl    = J(N, 1, .)
    cl[o] = runningsum(nw)
    s     = s[selectindex(nw)]
    lab   = (isstring(s) ? s : strtrim(strofreal(s, "%18.0g")))
    return(cl)
}

transmorphic colvector dwlsmv_cl_data(string scalar touse, string scalar clvar)
{
    if (st_isstrvar(clvar)) {
        return(st_sdata(., clvar, touse))
    }
    return(st_data(., clvar, touse))
}

pointer(transmorphic) matrix dwlsmv_cl_codes(string scalar touse, string scalar clvar,
                                             string scalar gvar, string scalar gvalslist)
{
    transmorphic colvector x
    real colvector gcol, c
    real rowvector gv
    string colvector lab
    pointer(transmorphic) matrix P
    real scalar g, G

    x   = dwlsmv_cl_data(touse, clvar)
    lab = J(0, 1, "")
    if (gvar == "") {
        P = J(2, 1, NULL)
        c = dwlsmv_cl_code1(x, lab)
        P[1, 1] = &(c :+ 0)
        P[2, 1] = &(lab :+ "")
        return(P)
    }
    gv   = strtoreal(tokens(gvalslist))
    G    = cols(gv)
    gcol = st_data(., gvar, touse)
    P    = J(2, G, NULL)
    for (g = 1; g <= G; g++) {
        c = dwlsmv_cl_code1(x[selectindex(gcol :== gv[g])], lab)
        P[1, g] = &(c :+ 0)
        P[2, g] = &(lab :+ "")
    }
    return(P)
}

void dwlsmv_cl_check(string scalar touse, string scalar clvar, string scalar gvar, string scalar gvalslist)
{
    pointer(transmorphic) matrix P
    real colvector c
    real matrix U
    string rowvector gv
    string colvector lab
    real scalar g, i, n, first

    lab = J(0, 1, "")
    c   = dwlsmv_cl_code1(dwlsmv_cl_data(touse, clvar), lab)
    if (rows(lab) < 2) {
        errprintf("vce(cluster %s): there is only one cluster in the estimation sample; at least two are needed.\n", clvar)
        errprintf("No model was fitted.\n")
        exit(459)
    }
    if (gvar == "") {
        return
    }
    U     = uniqrows((c, st_data(., gvar, touse)))
    n     = 0
    first = 0
    for (i = 2; i <= rows(U); i++) {
        if (U[i, 1] == U[i - 1, 1]) {
            // a cluster in three groups counts once
            if (i == 2 | U[i - 1, 1] != U[max((i - 2, 1)), 1]) {
                n++
                if (!first) {
                    first = U[i, 1]
                }
            }
        }
    }
    if (n) {
        errprintf("vce(cluster %s): %g cluster%s members in more than one group of %s, for example %s.\n",
                  clvar, n, (n == 1 ? " has" : "s have"), gvar, lab[first])
        errprintf("Groups that share clusters are not available yet. No model was fitted.\n")
        errprintf("If the same number stands for different clusters in different groups, make the\n")
        errprintf("numbers unique first, for example with: egen newid = group(%s %s)\n", gvar, clvar)
        exit(459)
    }
    gv = tokens(gvalslist)
    P  = dwlsmv_cl_codes(touse, clvar, gvar, gvalslist)
    for (g = 1; g <= cols(P); g++) {
        if (rows(*P[2, g]) < 2) {
            errprintf("vce(cluster %s): the group %s = %s has only one cluster; at least two are needed.\n",
                      clvar, gvar, gv[g])
            errprintf("No model was fitted.\n")
            exit(459)
        }
    }
}

end
