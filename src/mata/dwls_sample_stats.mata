*! dwlsmv -- Stage 1 as a whole: s, Gamma and the map (Modules 1-4, spec 5.1)
*!
*! Executed under StataMP 18 on 2026-09-20 and it passes. On case_D its thresholds
*! agree with lavaan to 3.3e-15, its Gamma is symmetric to 0.0 with minimum
*! eigenvalue 0.442, and its centring diagnostic is 2.3e-16 on both blocks.
*!
*! TAKES (Y, K) AND NOTHING MODEL-IMPLIED, and that is the constraint the
*! locked API exists to protect. No model specification, no starting values, no
*! theta. Stage 1 produces s and Gamma with no knowledge of what structural
*! model will eventually be fitted to them, which is exactly what makes spec
*! 7.1's paired validation meaningful: this whole routine is checkable against
*! lavaan with no model specified at all. A signature change that let anything
*! model-implied reach here would quietly remove that.
*!
*! The order of operations is the two-stage estimator of Muthen (1984), and the
*! order is the point rather than an implementation detail:
*!
*!     1. thresholds, per variable, from the cumulative sample proportions
*!     2. the staircase lookup tables those thresholds imply (spec 4.5.1)
*!     3. each pairwise polychoric, with the thresholds HELD FIXED (Module 2)
*!     4. Gamma, assembled from 2 and 3 together (Module 4)
*!
*! Step 3 holding a random quantity fixed is what creates the propagation term
*! that step 4 carries. Steps 1-3 are not independent M-estimators and Gamma is
*! wrong if they are treated as such.
*!
*! WHAT IS NOT DONE HERE.
*!
*! Listwise deletion. dwlsmv_listwise() is deliberately not called: deletion
*! changes N, and N is what every influence function is divided by, so a
*! deletion buried inside Stage 1 would make the N that Gamma was built with
*! invisible to the caller reporting it. The caller deletes, sees rows() move,
*! and hands this routine a matrix whose row count is the N it will report.
*! Module 11 does the authoritative deletion at the dataset level, because
*! e(sample) cannot be marked from a matrix whose rows are already gone.
*!
*! Which pairs enter s and Gamma (spec Module 2, decided 2026-10-03). Status 1
*! and status 6 reached by the endpoint check enter. Every other pair aborts
*! Stage 1 (rc 3498) after ALL pairs are classified and reported: status 5,
*! zero-probe status 6 (status 6 at three evaluations), a perfect-association
*! pair (a 2x2 table with two empty cells on a diagonal; @sec-kindE: no
*! interior maximum), the other status-2 pairs and statuses 3, 4, 7 and 8.
*! The optional keep_bound = 1 instead includes the status-2 pairs other than
*! empty-cell 2x2 pairs at +-B, as lavaan does, and marks them in st.bound.
*! Degenerate CATEGORIES abort upstream in dwlsmv_thresholds().
*!
*! The one-empty-cell repair (O6, decided 2026-10-06; spec Module 2,
*! *One-empty-cell repair*). A binary pair whose 2x2 table has exactly one
*! empty cell (dwlsmv_emptycell_pairs(), read from the table, never from a
*! status) is refitted on the repaired table n+ (dwlsmv_emptycell_repair(),
*! c = 0.5, margins kept) with the same root finder, B and caps. If that root
*! is accepted by the rule above, rho-hat+ enters s with bound = 0, and its
*! information quantities are taken at rho-hat+ with the RAW weights n/N:
*! construction (a), lavaan's and Mplus's, so Gamma stays (1/N) sum psi psi'
*! over the real observations and psi-bar_rho != 0 by construction. If it is
*! not accepted (|rho-hat+| >= B reaches status 2), the pair aborts (O3):
*! nothing is truncated. Repaired pairs are printed on every call. No other
*! table is repaired, collapsed or corrected.
*!
*! The centring diagnostic is carried in the returned struct, not asserted on.
*! See dwlsmv_psibar() for what it can and cannot detect -- in particular it
*! cannot detect a missing propagation term, because the naive influence
*! function is also exactly centred.
*!
*! Requires the whole of Modules 1, 2 and 4.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

// The status in words (spec Module 2's table). A zero-probe status 6 is
// worded apart: it is the one that never reached a bracket.
string scalar dwlsmv_ss_statusword(real scalar st, real scalar it)
{
    if (st == 2) return("no sign change up to the bound")
    if (st == 3) return("no sign change up to the usable end")
    if (st == 4) return("gap in the usable region")
    if (st == 5) return("more than one sign change")
    if (st == 6 & it == 3) return("ambiguous sign at an exact zero of the score at 0")
    if (st == 6) return("ambiguous endpoint sign")
    if (st == 7) return("evaluation cap")
    if (st == 8) return("unresolvable point inside the bracket")
    return("root")
}

// The readings of a correlation at or near the bound, stated once. Module 10's
// rule: the fact first, a reading second, never a diagnosis.
void dwlsmv_ss_readings()
{
    errprintf("  A correlation at or near the bound has several possible readings:\n")
    errprintf("  near-duplicate (redundant) items, strong skew that collapses the\n")
    errprintf("  table, or too few observations. The data cannot tell these apart,\n")
    errprintf("  and this note is not a diagnosis.\n")
}

// Steps 3a to 3c of Stage 1: every pair's fit, the one-empty-cell repair, the
// endpoint check and the sorting of the pairs. One set of rules for the two
// callers, dwls_sample_stats() and the item screen's dwlsmv_scr_corr() (moved
// here unchanged 2026-12-29; spec Module 12, *Item screening*). s holds the
// thresholds; its correlations are not read. Nothing is printed and nothing is
// refused: what is done with a pair that cannot enter stays with the caller.
// Filled on return: cls, 0 enters, 1 included at the bound under kb, 2 cannot
// enter; ecell, 1 for a status-2 pair with two empty cells on a diagonal; rep,
// the one-empty-cell pairs; tabs, each pair's raw table.
struct dwlsmv_pairfit colvector dwlsmv_ss_pairs(real matrix Y,
    struct dwlsmv_statmap scalar map, real colvector s, real scalar kb,
    real colvector cls, real colvector ecell, real colvector rep,
    pointer(real matrix) colvector tabs)
{
    // rep: the one-empty-cell pairs, from the table (dwlsmv_emptycell_pairs.mata).
    rep   = dwlsmv_emptycell_pairs(Y, map)
    // tabs: each pair's RAW table, counted once for the fit and the centring
    // diagnostic (dwlsmv_pairtabs(), spec 5.1). Every variable was validated
    // in steps 1 and 2, so no pair is validated again. The one-empty-cell
    // repair below works on a local copy; the shared tables stay raw.
    tabs  = dwlsmv_pairtabs(Y, map)
    return(dwlsmv_ss_tabs(tabs, map, s, kb, cls, ecell, rep))
}

// The same steps from the tables, with rep given: the leave-one-cluster-out
// estimates (dwlsmv_cl_delete()) have tables and no Y of their own.
struct dwlsmv_pairfit colvector dwlsmv_ss_tabs(pointer(real matrix) colvector tabs,
    struct dwlsmv_statmap scalar map, real colvector s, real scalar kb,
    real colvector cls, real colvector ecell, real colvector rep)
{
    struct dwlsmv_pairfit scalar f
    struct dwlsmv_pairfit colvector pairs
    pointer(real matrix) colvector fitted
    pointer(real colvector) colvector tau, ta, tb
    real matrix n, L, R, V
    real colvector owed
    real rowvector lo, hi
    real scalar j, k, pos, vi, vj

    pairs = dwlsmv_pairfit(map.P, 1)
    // cls: 0 enters, 1 included at the bound under keep_bound, 2 aborts.
    cls   = J(map.P, 1, 0)
    ecell = J(map.P, 1, 0)

    // Thresholds are sliced out of s rather than recomputed. The map makes a
    // variable's thresholds contiguous, so this is a slice and not a gather --
    // and re-running the estimator would be a second route to a quantity
    // already in hand.
    tau = J(map.p, 1, NULL)
    for (j = 1; j <= map.p; j++) {
        tau[j] = &(s[|map.Coff[j] + 1 \ map.Coff[j] + map.C[j]|])
    }

    // 3a. Each pair's root and information quantities. fitted, ta, tb, L and R
    // keep what the endpoint check needs; status 0 marks the pairs that owe it.
    fitted = tabs
    ta = tb = J(map.P, 1, NULL)
    L  = R  = J(map.P, 5, .)
    for (k = 1; k <= map.P; k++) {
        pos   = map.T + k
        vi    = map.var_i[pos]
        vj    = map.var_j[pos]
        ta[k] = tau[vi]
        tb[k] = tau[vj]
        lo = hi = J(1, 5, .)
        f  = dwlsmv_polychoric_root(*tabs[k], *tabs[k], *ta[k], *tb[k], lo, hi)

        // The one-empty-cell repair: refit on n+, information at the RAW
        // weights (construction (a)). The raw fit above is replaced here,
        // before its endpoint check; it is still made, so that whatever it
        // refuses is refused as before.
        if (rep[k]) {
            fitted[k] = &(dwlsmv_emptycell_repair(*tabs[k]))
            f = dwlsmv_polychoric_root(*fitted[k], *tabs[k], *ta[k], *tb[k], lo, hi)
        }

        // The pair fit is not told which variables it was handed, which
        // is deliberate -- a pair estimator has no business knowing its
        // position in the model. The assembler fills them, and this is the
        // assembler.
        f.i = vi
        f.j = vj

        L[k, .]   = lo
        R[k, .]   = hi
        pairs[k]  = f
    }

    // 3b. The endpoint check, all pairs at once (dwlsmv_rf_checkall()): the
    // same points and decisions as pair by pair, B and the cap of 54 included.
    owed = J(map.P, 1, 0)
    for (k = 1; k <= map.P; k++) {
        owed[k] = (pairs[k].status == 0)
    }
    if (any(owed)) {
        owed = selectindex(owed)
        V    = dwlsmv_rf_checkall(fitted[owed], ta[owed], tb[owed], 0.999,
                                  L[owed, .], R[owed, .], 54)
        for (j = 1; j <= rows(owed); j++) {
            k = owed[j]
            pairs[k].status     = V[j, 1]
            pairs[k].converged  = (V[j, 1] == 1)
            pairs[k].iterations = pairs[k].iterations + V[j, 2]
        }
    }

    // 3c. Which pairs enter.
    for (k = 1; k <= map.P; k++) {
        f  = pairs[k]
        vi = f.i
        vj = f.j

        // Status 1 enters. Status 6 enters only from the endpoint check, which
        // evaluates at least once per side, so it has at least four
        // evaluations; the zero-probe branch returns at exactly three.
        if (f.status == 1 | (f.status == 6 & f.iterations != 3)) {
            continue
        }
        cls[k] = 2
        if (f.status == 2 & !rep[k]) {
            // An empty-cell 2x2 pair is read from the observed table, never inferred from
            // "2x2 at status 2" (decided 2026-10-02). A 2x2 table reaching
            // Module 2 has both margins positive, so any empty cell is one
            // cell or a diagonal pair; neither has an interior maximum. The
            // one-cell case was repaired above, so here it is the diagonal
            // pair: the perfect-association pair, never kept.
            if (map.K[vi] == 2 & map.K[vj] == 2) {
                n = *tabs[k]
                ecell[k] = any(n :== 0)
            }
            if (!ecell[k] & kb) {
                cls[k] = 1
            }
        }
    }

    return(pairs)
}

struct dwlsmv_stage1 scalar dwls_sample_stats(real matrix Y, real colvector K,
                                              | real scalar keep_bound,
                                              real colvector cl)
{
    struct dwlsmv_stage1 scalar st
    struct dwlsmv_pairfit scalar f
    struct dwlsmv_pairfit colvector pairs
    real matrix psi_tau, n
    pointer(real matrix) colvector tabs
    real colvector tau_i, cls, ecell, rep
    real scalar j, c, k, kb, nbad, nkeep, nbad2, allkeepable, nrep
    string scalar line

    // keep_bound: 0 (default) aborts on every pair outside the v1 policy; 1
    // includes the status-2 pairs other than empty-cell 2x2 pairs at +-B (spec 5.1).
    if (args() < 3) {
        kb = 0
    }
    else {
        kb = keep_bound
    }
    if (!(kb == 0 | kb == 1)) {
        errprintf("dwls_sample_stats: keep_bound is %s; it must be 0 or 1.\n",
                  strofreal(kb))
        _error("dwls_sample_stats: keep_bound must be 0 or 1")
    }

    st.map = dwlsmv_statmap_build(K)

    if (cols(Y) != st.map.p) {
        errprintf("dwls_sample_stats: Y has %s columns but K names %s variables.\n",
                  strofreal(cols(Y)), strofreal(st.map.p))
        _error("dwls_sample_stats: Y and K disagree on the number of variables")
    }
    st.N = rows(Y)
    if (st.N < 2) {
        _error("dwls_sample_stats: Y needs at least two observations")
    }

    st.s = J(st.map.D, 1, .)

    // ---- 1. thresholds ------------------------------------------------------
    // invnormal() of a cumulative sample proportion, and nothing more. No
    // optimizer, no starting value, no iteration; a Stage 1 that needs one of
    // those is a signal that something upstream is wrong.
    for (j = 1; j <= st.map.p; j++) {
        tau_i = dwlsmv_thresholds(Y[., j], st.map.K[j])
        for (c = 1; c <= st.map.C[j]; c++) {
            st.s[dwlsmv_pos_tau(st.map, j, c)] = tau_i[c]
        }
    }

    // ---- 2. the staircase tables -------------------------------------------
    psi_tau = dwlsmv_psi_tau_stack(Y, st.map)

    // ---- 3. the pairwise polychorics ---------------------------------------
    // Fits, repair, endpoint check and sorting: dwlsmv_ss_pairs(), above.
    cls = ecell = rep = J(0, 1, .)
    tabs  = J(0, 1, NULL)
    pairs = dwlsmv_ss_pairs(Y, st.map, st.s, kb, cls, ecell, rep, tabs)
    for (k = 1; k <= st.map.P; k++) {
        st.s[st.map.T + k] = pairs[k].rho
    }

    st.bound = (cls :== 1)
    nbad  = sum(cls :== 2)
    nkeep = sum(cls :== 1)

    if (nbad) {
        nbad2 = 0
        allkeepable = 1
        errprintf("dwls_sample_stats: %s of %s pairs cannot enter the sample statistics:\n",
                  strofreal(nbad), strofreal(st.map.P))
        for (k = 1; k <= st.map.P; k++) {
            if (cls[k] != 2) continue
            f    = pairs[k]
            line = "  " + st.map.label[st.map.T + k] + ": rho-hat " +
                   strofreal(f.rho, "%9.4f") + ", status " + strofreal(f.status) +
                   " (" + dwlsmv_ss_statusword(f.status, f.iterations) + ")"
            if (ecell[k]) {
                line = line + "; 2x2 table with two empty cells: no interior maximum, not repaired"
            }
            if (rep[k]) {
                line = line + "; after the one-empty-cell repair"
                if (f.status == 2) {
                    line = line + ", the repaired correlation reaches the bound"
                }
            }
            errprintf("%s\n", line)
            if (f.status == 2) nbad2 = nbad2 + 1
            if (f.status != 2 | ecell[k] | rep[k]) allkeepable = 0
        }
        if (nbad2) {
            dwlsmv_ss_readings()
        }
        if (allkeepable) {
            errprintf("  These pairs can be included at the bound, as lavaan does, with\n")
            errprintf("  keep_bound = 1; their effect on standard errors and T3 is not\n")
            errprintf("  established.\n")
        }
        errprintf("  The statuses are defined in spec Module 2.\n")
        exit(3498)
    }

    if (nkeep) {
        errprintf("dwls_sample_stats: %s of %s pairs are included at the bound (keep_bound):\n",
                  strofreal(nkeep), strofreal(st.map.P))
        for (k = 1; k <= st.map.P; k++) {
            if (cls[k] != 1) continue
            errprintf("  %s: rho-hat %s, status 2 (no sign change up to the bound)\n",
                      st.map.label[st.map.T + k], strofreal(pairs[k].rho, "%9.4f"))
        }
        errprintf("  They enter s and Gamma at the bound, as lavaan does. Their effect on\n")
        errprintf("  standard errors and T3 is not established: a pre-registered experiment\n")
        errprintf("  measured it as small in one design and did not support inclusion.\n")
        dwlsmv_ss_readings()
    }

    // An intentional repair is reported, not raised as an error: printf, not
    // errprintf. Positional labels; Module 11 prints the names.
    nrep = sum(rep)
    if (nrep) {
        printf("dwls_sample_stats: one-empty-cell repair applied to %s of %s pairs:\n",
               strofreal(nrep), strofreal(st.map.P))
        for (k = 1; k <= st.map.P; k++) {
            if (!rep[k]) continue
            n = *tabs[k]
            printf("  %s: rho-hat %s, table (%s, %s \\ %s, %s)\n",
                   st.map.label[st.map.T + k], strtrim(strofreal(pairs[k].rho, "%9.4f")),
                   strofreal(n[1, 1]), strofreal(n[1, 2]), strofreal(n[2, 1]),
                   strofreal(n[2, 2]))
        }
        printf("  0.5 is added to the empty cell and its diagonal partner and taken from\n")
        printf("  the other two; margins and thresholds are unchanged. lavaan and Mplus\n")
        printf("  apply the same repair and the same Gamma. Its effect on standard errors\n")
        printf("  and T3 at small N is not established.\n")
    }

    // ---- 4. Gamma, and the diagnostic --------------------------------------
    st.Gamma  = dwls_gamma(Y, st.map, pairs, psi_tau)
    st.psibar = dwlsmv_psibar(Y, st.map, pairs, psi_tau, tabs)

    // ---- 5. clustered data: the cluster sizes and Gamma_C -------------------
    // cl holds the codes 1..J. Without it the three clustered fields stay empty.
    if (args() >= 4) {
        if (rows(cl) != st.N) {
            _error("dwls_sample_stats: the cluster codes and Y differ in length")
        }
        st.GammaC = dwlsmv_cl_gamma(dwlsmv_psi_matrix(Y, st.map, pairs, psi_tau), cl, st.psibar)
        st.nclus  = J(max(cl), 1, 0)
        for (k = 1; k <= st.N; k++) {
            st.nclus[cl[k]] = st.nclus[cl[k]] + 1
        }
    }

    return(st)
}

end
