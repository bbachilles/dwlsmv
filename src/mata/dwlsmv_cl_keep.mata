*! dwlsmv -- clustered data: the deleted estimates, kept in memory between commands (spec Module 12, Keeping the matrix; CS-1)
*!
*! Executed under StataMP 18 on 2026-12-30: test_cluster.do, test_cluster_ref.do
*!
*!     void dwlsmv_cl_keep(struct dwlsmv_stage1 vector sts, pointer(real matrix) colvector Y,
*!                         pointer(transmorphic) matrix C, string rowvector nm, string scalar clvar,
*!                         string scalar gvar, string rowvector gv)
*!     string scalar dwlsmv_cl_release()
*!
*! Fills sts[g].sdel for every group: from the kept entry when its key is the same, else by dwlsmv_cl_delete(),
*! which replaces the entry. Y[g] is group g's recoded data, C is dwlsmv_cl_codes()'s result in the same row order.
*!
*! THE KEY is the release, the item names in order, the cluster and group variables' names and the group values, and
*! the data themselves: one row (group, cluster code, item codes) per person, sorted. Sorted, so another order of
*! the data finds the entry; complete, because Stata's data signature does not change when two persons swap
*! clusters (tools/probe_cluster_host.do, P5). Rows that agree after sorting give the same tables for every
*! cluster and hence the same deleted estimates, bit for bit.
*!
*! The entry is the Mata external dwlsmv_cl_kept; dwlsmv_m11_clear() does not remove it. dwlsmv_cl_count counts
*! the computations, for the tests. Losing either costs time only.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

struct dwlsmv_clkept {
    string rowvector names
    real matrix      data
    pointer(real matrix) colvector S
}

void dwlsmv_cl_keep(struct dwlsmv_stage1 vector sts, pointer(real matrix) colvector Y,
                    pointer(transmorphic) matrix C, string rowvector nm, string scalar clvar,
                    string scalar gvar, string rowvector gv)
{
    struct dwlsmv_clkept scalar k
    string rowvector names
    real matrix data
    real scalar g, G, hit
    pointer() scalar p, q

    G     = length(sts)
    names = (dwlsmv_cl_release(), clvar, gvar, invtokens(gv), nm)
    data  = J(0, 2 + cols(nm), .)
    for (g = 1; g <= G; g++) {
        data = data \ (J(rows(*Y[g]), 1, g), *C[1, g], *Y[g])
    }
    data = sort(data, 1..cols(data))

    p = findexternal("dwlsmv_cl_kept")
    if (p != NULL) {
        k   = *p
        hit = 0
        if (cols(k.names) == cols(names)) {
            if (rows(k.data) == rows(data) & rows(k.S) == G) {
                hit = (k.names == names)
                if (hit) {
                    hit = (k.data == data)
                }
            }
        }
        if (hit) {
            for (g = 1; g <= G; g++) {
                sts[g].sdel = *k.S[g]
            }
            return
        }
    }

    k.names = names
    k.data  = data
    k.S     = J(G, 1, NULL)
    for (g = 1; g <= G; g++) {
        sts[g].sdel = dwlsmv_cl_delete(*Y[g], sts[g].map, *C[1, g], nm, *C[2, g],
                                       (G > 1 ? " in the group " + gvar + " = " + gv[g] : ""))
        k.S[g] = &(sts[g].sdel :+ 0)
    }
    if (p == NULL) {
        p = crexternal("dwlsmv_cl_kept")
    }
    *p = k
    q = findexternal("dwlsmv_cl_count")
    if (q == NULL) {
        q  = crexternal("dwlsmv_cl_count")
        *q = 0
    }
    *q = *q + 1
}

// the installed release, line 1 of dwlsmv.ado
string scalar dwlsmv_cl_release()
{
    string scalar fn, line
    real scalar fh

    fn = findfile("dwlsmv.ado")
    if (fn == "") {
        return("")
    }
    fh   = fopen(fn, "r")
    line = fget(fh)
    fclose(fh)
    return(line)
}

end
