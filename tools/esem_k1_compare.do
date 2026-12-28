*! dwlsmv -- compare two tools/esem_k1_dump.do files through the 0.10.0 old-to-new e() map (D11b)
*!
*! A diagnostic with a printed verdict, not a suite test. "before" is a dump at a 0.9.x-layout commit,
*! "after" one at the 0.10.0 layout (spec Module 12, Names (G-api, P-a)). Every before line is mapped
*! to the after line(s) it must equal, value bit for value bit (%21x):
*!   e(rot_s) scalar, s in starts converged minima atbest Q gpnorm gap cond  -> e(rot)[b1, s]
*!   e(rot_eps) scalar and e(rot)[b1, eps]                                    -> e(crit)[b1, epsilon]
*!   e(rot) dim 1x10 -> 1x9; e(rot) cols: the before list without eps, in order
*!   e(rot_nose) word (unconverged inadmissible rank critical acov chart)     -> e(rot)[b1, nose] 1..6
*!   e(Lambda), e(Phi) (every line)                                          -> e(Lambda_b1), e(Phi_b1)
*!   e(efa)                                                                   -> e(efa_b1)
*!   e(rotation) "geomin oblique"     -> e(criterion_b1) "geomin" and e(rotation_b1) "oblique"
*!   e(rotation_b1) "geomin oblique"  -> e(rotation_b1) "oblique"
*!   e(rot_input_b1)                                                          -> e(crit_input_b1)
*!   anything else                                                            -> itself, unchanged
*! Then: every retired name is absent from after; an after line with no expectation is a FAIL if its
*! name was expected (an extra element or stripe), and is listed as new otherwise.
*! Last line: "K1GATE PASS" or "K1GATE FAIL <n>".
*!
*!     StataMP-64.exe /e do <repo>/tools/esem_k1_compare.do <before.txt> <after.txt>
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek
args before after
version 16
clear all
set more off

mata:
// the five tab-separated fields of a dump line; the value (last) may hold spaces or be empty
string rowvector kc_split(string scalar s)
{
    string rowvector f
    real scalar k, p

    f = J(1, 5, "")
    for (k = 1; k <= 4; k++) {
        p = strpos(s, char(9))
        if (p == 0) {
            _error(3498, "esem_k1_compare: a line with fewer than five fields")
        }
        f[k] = substr(s, 1, p - 1)
        s = substr(s, p + 1, .)
    }
    f[5] = s
    return(f)
}

string colvector kc_read(string scalar fn)
{
    string colvector L
    string scalar s
    real scalar fh

    L = J(0, 1, "")
    fh = fopen(fn, "r")
    while ((s = fget(fh)) != J(0, 0, "")) {
        L = L \ s
    }
    fclose(fh)
    return(L)
}

string scalar kc_key(string scalar fit, string scalar kind, string scalar nm, string scalar key)
{
    return(fit + char(9) + kind + char(9) + nm + char(9) + key)
}

// add one expectation; a second, different expectation for the same key is a conflict
void kc_expect(transmorphic scalar E, string scalar k, string scalar v, real scalar nfail)
{
    if (asarray_contains(E, k)) {
        if (asarray(E, k) != v) {
            printf("FAIL conflicting expectations for [%s]: [%s] and [%s]\n", k, asarray(E, k), v)
            nfail++
        }
        return
    }
    asarray(E, k, v)
}

void kc_main(string scalar fb, string scalar fa)
{
    string colvector B, A, retired, nosew, newnm, keys
    string rowvector f, rs, w
    string scalar k, nm, key, v, x
    transmorphic scalar E, AV, expnames, seen
    real scalar i, j, nfail, nmap, nid, nret, nnew, code

    B = kc_read(fb)
    A = kc_read(fa)
    E = asarray_create()
    AV = asarray_create()
    expnames = asarray_create()
    nfail = 0
    nmap = 0
    nid = 0
    rs = ("starts", "converged", "minima", "atbest", "Q", "gpnorm", "gap", "cond")
    nosew = ("unconverged" \ "inadmissible" \ "rank" \ "critical" \ "acov" \ "chart")
    retired = ("e(rot_starts)" \ "e(rot_converged)" \ "e(rot_minima)" \ "e(rot_atbest)" \
        "e(rot_Q)" \ "e(rot_gpnorm)" \ "e(rot_eps)" \ "e(rot_gap)" \ "e(rot_cond)" \
        "e(rot_nose)" \ "e(efa)" \ "e(rotation)" \ "e(Lambda)" \ "e(Phi)" \ "e(rot_input_b1)")

    for (i = 1; i <= rows(B); i++) {
        f = kc_split(B[i])
        nm = f[3]
        key = f[4]
        v = f[5]
        if (f[2] == "scalar" & substr(nm, 1, 6) == "e(rot_" & anyof(rs, substr(nm, 7, strlen(nm) - 7))) {
            k = kc_key(f[1], "matrix", "e(rot)", ":b1|:" + substr(nm, 7, strlen(nm) - 7))
            nmap++
        }
        else if (f[2] == "scalar" & nm == "e(rot_eps)") {
            // e(crit)'s shape and stripes at K = 1 (geomin's one scalar argument)
            kc_expect(E, kc_key(f[1], "matrix", "e(crit)", "dim"), "1x1", nfail)
            kc_expect(E, kc_key(f[1], "matrix", "e(crit)", "rows"), ":b1", nfail)
            kc_expect(E, kc_key(f[1], "matrix", "e(crit)", "cols"), ":epsilon", nfail)
            k = kc_key(f[1], "matrix", "e(crit)", ":b1|:epsilon")
            nmap++
        }
        else if (nm == "e(rot)" & key == ":b1|:eps") {
            k = kc_key(f[1], "matrix", "e(crit)", ":b1|:epsilon")
            nmap++
        }
        else if (nm == "e(rot)" & key == "dim") {
            if (v != "1x10") {
                printf("FAIL %s: before e(rot) is %s, not 1x10\n", f[1], v)
                nfail++
            }
            k = kc_key(f[1], "matrix", nm, key)
            v = "1x9"
            nmap++
        }
        else if (nm == "e(rot)" & key == "cols") {
            w = tokens(v)
            x = ""
            for (j = 1; j <= cols(w); j++) {
                if (w[j] != ":eps") {
                    x = x + (x == "" ? "" : " ") + w[j]
                }
            }
            if (cols(w) != 10) {
                printf("FAIL %s: before e(rot) has %g columns, not 10\n", f[1], cols(w))
                nfail++
            }
            k = kc_key(f[1], "matrix", nm, key)
            v = x
            nmap++
        }
        else if (nm == "e(rot_nose)") {
            code = 0
            for (j = 1; j <= rows(nosew); j++) {
                if (nosew[j] == v) {
                    code = j
                }
            }
            if (code == 0) {
                printf("FAIL %s: before e(rot_nose) [%s] is not a known word\n", f[1], v)
                nfail++
            }
            k = kc_key(f[1], "matrix", "e(rot)", ":b1|:nose")
            v = sprintf("%21x", code)
            nmap++
        }
        else if (nm == "e(Lambda)" | nm == "e(Phi)") {
            k = kc_key(f[1], f[2], substr(nm, 1, strlen(nm) - 1) + "_b1)", key)
            nmap++
        }
        else if (nm == "e(efa)") {
            k = kc_key(f[1], f[2], "e(efa_b1)", key)
            nmap++
        }
        else if (nm == "e(rot_input_b1)") {
            k = kc_key(f[1], f[2], "e(crit_input_b1)", key)
            nmap++
        }
        else if (nm == "e(rotation)" | nm == "e(rotation_b1)") {
            w = tokens(v)
            if (cols(w) != 2) {
                printf("FAIL %s: before %s [%s] is not two words\n", f[1], nm, v)
                nfail++
                continue
            }
            kc_expect(E, kc_key(f[1], "macro", "e(criterion_b1)", "-"), w[1], nfail)
            asarray(expnames, "e(criterion_b1)", 1)
            k = kc_key(f[1], "macro", "e(rotation_b1)", "-")
            v = w[2]
            nmap++
        }
        else {
            k = kc_key(f[1], f[2], nm, key)
            nid++
        }
        kc_expect(E, k, v, nfail)
        asarray(expnames, kc_split(k + char(9))[3], 1)
    }

    // the after file: retired names absent, every line expected or new
    seen = asarray_create()
    nret = 0
    newnm = J(0, 1, "")
    for (i = 1; i <= rows(A); i++) {
        f = kc_split(A[i])
        k = kc_key(f[1], f[2], f[3], f[4])
        if (anyof(retired, f[3])) {
            printf("FAIL %s: retired name %s is posted\n", f[1], f[3])
            nret++
            nfail++
            continue
        }
        if (asarray_contains(E, k)) {
            asarray(AV, k, f[5])
            asarray(seen, k, 1)
        }
        else if (asarray_contains(expnames, f[3])) {
            printf("FAIL unexpected line for an expected name: [%s] = [%s]\n", k, f[5])
            nfail++
        }
        else if (!anyof(newnm, f[3])) {
            newnm = newnm \ f[3]
        }
    }
    // every expectation met, value for value
    keys = sort(asarray_keys(E), 1)
    for (i = 1; i <= rows(keys); i++) {
        if (!asarray_contains(AV, keys[i])) {
            printf("FAIL missing in after: [%s] (expected [%s])\n", keys[i], asarray(E, keys[i]))
            nfail++
        }
        else if (asarray(AV, keys[i]) != asarray(E, keys[i])) {
            printf("FAIL value differs: [%s] before-mapped [%s] after [%s]\n", keys[i],
                asarray(E, keys[i]), asarray(AV, keys[i]))
            nfail++
        }
    }
    nnew = rows(newnm)
    printf("before lines %g (mapped %g, identity %g); after lines %g; expectations %g\n",
        rows(B), nmap, nid, rows(A), rows(keys))
    printf("retired names posted in after: %g\n", nret)
    printf("names new in after, with no old counterpart line: %g\n", nnew)
    for (i = 1; i <= nnew; i++) {
        printf("  new: %s\n", newnm[i])
    }
    if (nfail == 0) {
        printf("K1GATE PASS\n")
    }
    else {
        printf("K1GATE FAIL %g\n", nfail)
    }
}
end

mata: kc_main("`before'", "`after'")
