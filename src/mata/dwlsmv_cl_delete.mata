*! dwlsmv -- clustered data: Stage 1 with one cluster left out at a time (derivation CL17)
*!
*! Executed under StataMP 18 on 2026-12-30: test_cluster.do, test_cluster_ref.do
*!
*!     real matrix dwlsmv_cl_delete(real matrix Y, struct dwlsmv_statmap scalar map, real colvector cl,
*!                                  string rowvector nm, string colvector lab, string scalar wh)
*!
*! Row c is s from all persons outside cluster c: thresholds and correlations by Stage 1's own rules, the
*! one-empty-cell repair included, from the pair tables minus the cluster's. dwlsmv_ss_tabs() is the
*! code that dwls_sample_stats() runs, so a row equals Stage 1 on the reduced data exactly. Gamma is not
*! repeated and no model is fitted.
*!
*! cl holds the codes 1..J, nm the item names, lab the J cluster names, wh a phrase for the messages (" in group 2" or
*! empty). A deletion that Stage 1 would refuse stops the command: the items and the cluster are named, rc 459
*! (CS-3). When the whole loop is expected to take more than 10 seconds a line says so and dots follow.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

real matrix dwlsmv_cl_delete(real matrix Y, struct dwlsmv_statmap scalar map, real colvector cl,
                             string rowvector nm, string colvector lab, string scalar wh)
{
    pointer(real matrix) colvector full, part, tabs
    struct dwlsmv_pairfit colvector pairs
    pointer(real colvector) colvector cnt
    real matrix S, Yc
    real colvector ix, s, n, tau, cls, ecell, rep
    real scalar nJ, c, j, k, a, bad, t0, el, dots

    nJ = max(cl)
    if (rows(cl) != rows(Y) | cols(nm) != map.p | rows(lab) != nJ) {
        _error("dwlsmv_cl_delete: Y, the codes and the names are not conformable")
    }
    full = dwlsmv_pairtabs(Y, map)
    cnt  = J(map.p, 1, NULL)
    for (j = 1; j <= map.p; j++) {
        cnt[j] = &(dwlsmv_catcounts(Y[., j], map.K[j]))
    }
    S    = J(nJ, map.D, .)
    dots = 0
    t0   = dwlsmv_cl_clock()
    for (c = 1; c <= nJ; c++) {
        ix  = selectindex(cl :== c)
        Yc  = Y[ix, .]
        s   = J(map.D, 1, .)
        bad = 0
        for (j = 1; j <= map.p; j++) {
            n = *cnt[j] - dwlsmv_catcounts(Yc[., j], map.K[j])
            if (min(n) == 0) {
                dwlsmv_cl_delmsg(bad, lab[c], wh)
                errprintf("  %s: a category is used in this cluster only\n", nm[j])
                bad = 1
                continue
            }
            tau = invnormal(dwlsmv_cumprop(n))
            for (a = 1; a <= map.C[j]; a++) {
                s[dwlsmv_pos_tau(map, j, a)] = tau[a]
            }
        }
        if (!bad) {
            part = dwlsmv_pairtabs(Yc, map)
            tabs = J(map.P, 1, NULL)
            rep  = J(map.P, 1, 0)
            for (k = 1; k <= map.P; k++) {
                tabs[k] = &(*full[k] - *part[k])
                if (rows(*tabs[k]) == 2) {
                    if (cols(*tabs[k]) == 2) {
                        rep[k] = dwlsmv_emptycell1(*tabs[k])
                    }
                }
            }
            cls   = ecell = J(0, 1, .)
            pairs = dwlsmv_ss_tabs(tabs, map, s, 0, cls, ecell, rep)
            for (k = 1; k <= map.P; k++) {
                if (cls[k]) {
                    dwlsmv_cl_delmsg(bad, lab[c], wh)
                    errprintf("  %s with %s: no usable polychoric correlation without this cluster\n",
                              nm[pairs[k].i], nm[pairs[k].j])
                    bad = 1
                }
                s[map.T + k] = pairs[k].rho
            }
        }
        if (bad) {
            errprintf("The jackknife needs estimates without each cluster in turn. Combine sparse categories\n")
            errprintf("of these items, or leave an item out.\n")
            exit(459)
        }
        S[c, .] = s'
        // progress, from the time so far; the clock counts whole seconds
        if (dots) {
            printf(".")
            displayflush()
        }
        else {
            el = dwlsmv_cl_clock() - t0
            if (el < 0) {
                el = el + 86400
            }
            if (el >= 2 & el / c * nJ > 10) {
                printf("{txt}Leaving out one cluster at a time%s: %g clusters, about %g seconds\n",
                       wh, nJ, ceil(el / c * nJ))
                displayflush()
                dots = 1
            }
        }
    }
    if (dots) {
        printf("\n")
    }
    if (missing(S)) {
        _error("dwlsmv_cl_delete: a deleted estimate is missing")
    }
    return(S)
}

void dwlsmv_cl_delmsg(real scalar bad, string scalar id, string scalar wh)
{
    if (!bad) {
        errprintf("Standard errors by the jackknife are not possible: without cluster %s%s,\n", id, wh)
    }
}

// seconds since midnight
real scalar dwlsmv_cl_clock()
{
    string scalar t

    t = st_global("c(current_time)")
    return(3600 * strtoreal(substr(t, 1, 2)) + 60 * strtoreal(substr(t, 4, 2)) + strtoreal(substr(t, 7, 2)))
}

end
