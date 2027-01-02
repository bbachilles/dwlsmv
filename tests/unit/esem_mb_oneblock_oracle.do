*! dwlsmv -- the one-block oracle of test_esem_mb_se.do's check C, run live (release D, session D15a, 2026-12-21)
*!
*! The routines that wrote tests/unit/esem_mb_oneblock_ref.txt (tools/esem_mb_oneblock_capture.do, D12a) are the
*! single-block dwlsmv_m11_efa_rotate() and dwlsmv_m11_efa_se() of origin/main b8cc8077, the commit before D12a
*! rewrote both. Check C compared the new multi-block routine with that file bit for bit, so it passed only at the
*! processor count the file was captured at (six): at four, 29 checks missed by 1e-9 or less (D15a). Owner's
*! answer, 2026-12-21: run the old routine live, frozen, so both sides run at the same processor count.
*!
*! Frozen: the four files of b8cc8077 that changed since, byte-identical copies of "git show b8cc8077:<file>",
*! in tests/unit/esem_mb_oneblock_b8cc8077/:
*!     dwlsmv_m11_efa_rotate.mata  sha256 6b2f3527ed9c09164d4b1fb6dc74ed4fa474e8035b351e314b7f1f28acbbc4ed
*!     dwlsmv_m11_efa_se.mata      sha256 a1c45c32d0a35c6ea838c85959418f0c631fc13c62e075c97c50c2510b361b98
*!     dwls_polychoric.mata        sha256 b333c544707401dfa70d766270ef569c06886c74b7026029cb2442a0b702f3c3
*!     dwls_sample_stats.mata      sha256 67b1692929dfacc1e7a934d9e741c60f872a9c85cf7a8d9430a92231dd45b6b9
*! The last two were frozen 2026-12-23, when D14c changed them (the endpoint check for all pairs at once).
*! Stata has no sha256; each copy is checked here by Stata's checksum (CRC and length), recorded from the
*! git show output. The copies are never edited. They define 27 functions whose names the current library
*! also uses; this file reads each copy, renames those 27 (the twelve dwlsmv_m11_efa_<x>( -> ocz_<x>(, the fifteen
*! of the two Stage 1 files <x>( -> ocz_<x>(, literal, with the parenthesis) into a tempfile and runs it. Nothing
*! else changes, so the code that runs is the frozen code.
*!
*! Not frozen: every other src/mata file the two routines reach, transitively (57 files: dwls_identify, dwls_delta,
*! dwlsmv_geomin, dwlsmv_rotse and what they call, found 2026-12-21 by following each call in code, not in comments,
*! to its defining file at b8cc8077), and dwlsmv_types.mata: 58 checksums. Each file is byte-identical to b8cc8077
*! today, and its checksum is checked at every run. A file that changes later fails check C until its b8cc8077 copy
*! is frozen here as well.
*! One exception, 2026-12-30: dwlsmv_types.mata cannot be frozen beside today's, since both define the same structs. For
*! vce(cluster) it gained three fields at the end of dwlsmv_stage1 (GammaC, sdel, nclus; empty without clusters) and
*! nothing else ("git diff b8cc8077 -- src/mata/dwlsmv_types.mata"). The frozen routines read none of them, so the
*! checksum recorded below is that of the file with the three fields (at b8cc8077: 798935961, 11669).
*!
*! Results for test_esem_mb_se.do, as globals: OCZ_frozen_ok (1 if both copies match), OCZ_unchanged_bad (the
*! reached files whose checksum moved, empty if none), OCZ_hits (renames applied per name, 27 counts),
*! OCZ_loaded (1 once the four copies ran). Then ocz_case() rotates each block ALONE and fills OCZ_R* as the
*! capture wrote its file. The six-processor reproduction of that file is tools/esem_mb_oneblock_reproduce.do.
*!
*! Run from the repository root, after the library is built and indexed:  do tests/unit/esem_mb_oneblock_oracle.do
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

mata:
// the frozen copies: name, checksum, length in bytes (at b8cc8077)
string matrix ocz_frozen()
{
    return(("dwlsmv_m11_efa_rotate", "433221917", "24763") \
           ("dwlsmv_m11_efa_se", "1502888925", "26439") \
           ("dwls_polychoric", "2645793530", "17306") \
           ("dwls_sample_stats", "4056424512", "14225"))
}

// the other files the frozen routines reach (transitively), unchanged since b8cc8077: name, checksum, length
string matrix ocz_unchanged()
{
    string matrix u

    u = J(0, 3, "")
    u = u \ ("dwls_delta", "3159331530", "5088")
    u = u \ ("dwls_gamma", "1333590968", "3651")
    u = u \ ("dwls_gamma_cx", "1917677610", "1782")
    u = u \ ("dwls_identify", "4138258106", "19590")
    u = u \ ("dwls_sample_stats_cx", "823848961", "7437")
    u = u \ ("dwlsmv_canon_find", "348933212", "1530")
    u = u \ ("dwlsmv_canon_lines", "3278064142", "3280")
    u = u \ ("dwlsmv_canon_status", "1854452886", "3734")
    u = u \ ("dwlsmv_catcounts", "1889002295", "4333")
    u = u \ ("dwlsmv_catdegen", "2786219255", "2598")
    u = u \ ("dwlsmv_cellprob", "173801811", "5267")
    u = u \ ("dwlsmv_corrvec", "745962498", "2857")
    u = u \ ("dwlsmv_crosstab", "2623345030", "5623")
    u = u \ ("dwlsmv_cumprop", "3070535507", "2100")
    u = u \ ("dwlsmv_cx1_check", "56434006", "5703")
    u = u \ ("dwlsmv_cx_check", "714594728", "6960")
    u = u \ ("dwlsmv_cx_item_fit", "3326693357", "12360")
    u = u \ ("dwlsmv_cx_pair_fit", "64661453", "15759")
    u = u \ ("dwlsmv_cx_psi_matrix", "1745844866", "6996")
    u = u \ ("dwlsmv_cx_psibar", "1366812748", "1077")
    u = u \ ("dwlsmv_dcellprob_rho", "4062400523", "3233")
    u = u \ ("dwlsmv_delta_cols", "2684796765", "5597")
    u = u \ ("dwlsmv_emptycell1", "206903467", "900")
    u = u \ ("dwlsmv_emptycell_pairs", "2223604203", "2516")
    u = u \ ("dwlsmv_emptycell_repair", "661533695", "1083")
    u = u \ ("dwlsmv_geomin", "237369086", "21822")
    u = u \ ("dwlsmv_id_cx", "2665606508", "14869")
    u = u \ ("dwlsmv_id_groups", "3500387523", "23434")
    u = u \ ("dwlsmv_id_opname", "2014264919", "1819")
    u = u \ ("dwlsmv_id_parse", "3484211613", "26913")
    u = u \ ("dwlsmv_id_rank", "3289382812", "10189")
    u = u \ ("dwlsmv_id_tie", "4013131156", "4102")
    u = u \ ("dwlsmv_koff", "1605320418", "1671")
    u = u \ ("dwlsmv_matrices", "322119302", "2761")
    u = u \ ("dwlsmv_mg_check", "404431372", "2411")
    u = u \ ("dwlsmv_mg_dcols", "49994114", "4499")
    u = u \ ("dwlsmv_mg_parts", "1347097217", "1861")
    u = u \ ("dwlsmv_mg_sub", "2588688888", "1619")
    u = u \ ("dwlsmv_nfac", "3269445346", "2502")
    u = u \ ("dwlsmv_numrank", "669169363", "2969")
    u = u \ ("dwlsmv_pairinfo", "3577241151", "7766")
    u = u \ ("dwlsmv_parvals", "2345979320", "1789")
    u = u \ ("dwlsmv_pos_rho", "13499990", "1289")
    u = u \ ("dwlsmv_pos_slope", "531171506", "1136")
    u = u \ ("dwlsmv_pos_tau", "2357840755", "891")
    u = u \ ("dwlsmv_psi_matrix", "2114491674", "6394")
    u = u \ ("dwlsmv_psi_rho_table", "486277504", "3850")
    u = u \ ("dwlsmv_psi_tau_stack", "4061531190", "4448")
    u = u \ ("dwlsmv_psi_tau_table", "928720404", "3020")
    u = u \ ("dwlsmv_psibar", "1928097685", "4746")
    u = u \ ("dwlsmv_rotse", "1918825232", "13402")
    u = u \ ("dwlsmv_rystar", "677205657", "4795")
    u = u \ ("dwlsmv_s2_guard", "3880264403", "4353")
    u = u \ ("dwlsmv_statmap_build", "712112765", "5020")
    u = u \ ("dwlsmv_statmap_q", "1611759343", "902")
    u = u \ ("dwlsmv_thresholds", "2362316523", "5072")
    u = u \ ("dwlsmv_types", "2496963760", "12328")
    u = u \ ("dwlsmv_wmat", "3127086422", "3263")
    return(u)
}

// the 27 functions the frozen copies define, and the name each is run under
string matrix ocz_names()
{
    string rowvector a, b

    a = ("pos", "psiends", "key5rows", "rot1", "rotpost", "rotloop", "rotate", "rotate_mb", "chart",
         "se_kind", "se", "se_H")
    b = ("dwls_polychoric", "dwlsmv_polychoric_tab", "dwlsmv_rf_check", "dwlsmv_rf_dP", "dwlsmv_rf_end",
         "dwlsmv_rf_eval", "dwlsmv_rf_evalp", "dwlsmv_rf_side", "dwlsmv_rf_taur", "dwlsmv_rf_ulp",
         "dwlsmv_rf_usable", "dwlsmv_rootfind", "dwls_sample_stats", "dwlsmv_ss_readings",
         "dwlsmv_ss_statusword")
    return(("dwlsmv_m11_efa_" :+ a, b) \ ("ocz_" :+ a, "ocz_" :+ b))
}

real scalar ocz_crc(string scalar path, real scalar crc, real scalar len)
{
    if (_stata("quietly checksum " + path, 1) != 0) {
        return(0)
    }
    return(st_numscalar("r(checksum)") == crc & st_numscalar("r(filelen)") == len)
}

// checks every checksum, writes the renamed copies to the files outs, in ocz_frozen()'s order
void ocz_prepare(string rowvector outs)
{
    string matrix fr, un, nm
    string colvector src
    string scalar bad, from
    real rowvector hits
    real scalar f, i, r, n, fh, ok

    fr   = ocz_frozen()
    un   = ocz_unchanged()
    nm   = ocz_names()
    ok   = 1
    for (f = 1; f <= rows(fr); f++) {
        if (!ocz_crc("tests/unit/esem_mb_oneblock_b8cc8077/" + fr[f, 1] + ".mata", strtoreal(fr[f, 2]),
                     strtoreal(fr[f, 3]))) {
            ok = 0
        }
    }
    bad = ""
    for (i = 1; i <= rows(un); i++) {
        if (!ocz_crc("src/mata/" + un[i, 1] + ".mata", strtoreal(un[i, 2]), strtoreal(un[i, 3]))) {
            bad = bad + " " + un[i, 1]
        }
    }
    hits = J(1, cols(nm), 0)
    for (f = 1; f <= rows(fr); f++) {
        src = cat("tests/unit/esem_mb_oneblock_b8cc8077/" + fr[f, 1] + ".mata")
        for (r = 1; r <= rows(src); r++) {
            for (n = 1; n <= cols(nm); n++) {
                from = nm[1, n] + "("
                if (strpos(src[r], from) > 0) {
                    hits[n] = hits[n] + 1
                    src[r]  = subinstr(src[r], from, nm[2, n] + "(")
                }
            }
        }
        fh = fopen(outs[f], "w")
        for (r = 1; r <= rows(src); r++) {
            fput(fh, src[r])
        }
        fclose(fh)
    }
    st_global("OCZ_frozen_ok", strofreal(ok))
    st_global("OCZ_unchanged_bad", strtrim(bad))
    st_global("OCZ_hits", invtokens(strofreal(hits)))
}
end

global OCZ_loaded 0
tempfile ocz1 ocz2 ocz3 ocz4
mata: ocz_prepare((st_local("ocz1"), st_local("ocz2"), st_local("ocz3"), st_local("ocz4")))
if "$OCZ_frozen_ok" == "1" {
    quietly run "`ocz1'"
    quietly run "`ocz2'"
    quietly run "`ocz3'"
    quietly run "`ocz4'"
    global OCZ_loaded 1
}

mata:
void ocz_add(string scalar c, real scalar k, string scalar what, string scalar key, real scalar v, string scalar txt)
{
    external string colvector OCZ_RC, OCZ_RW, OCZ_RY, OCZ_RX
    external real colvector OCZ_RK, OCZ_RV

    OCZ_RC = OCZ_RC \ c
    OCZ_RK = OCZ_RK \ k
    OCZ_RW = OCZ_RW \ what
    OCZ_RY = OCZ_RY \ key
    OCZ_RV = OCZ_RV \ v
    OCZ_RX = OCZ_RX \ txt
}

string scalar ocz_hex(real scalar x)
{
    return(strtrim(sprintf("%21x", x)))
}

// tools/esem_mb_oneblock_capture.do's oc_case on a fit already made (bn, vn, the canonical text txt, the Stage 1
// external dwlsmv_m11_st standing): each block rotated ALONE by the frozen routines, the other block's factors
// outside. Fills OCZ_RC/RK/RW/RY with the file's first four fields, OCZ_RV the value, OCZ_RX the value as the
// capture wrote it. Returns 0, or the first nonzero status of the frozen dwlsmv_m11_efa_se() (then stops).
real scalar ocz_case(string scalar c, string scalar bn, string scalar vn, string scalar txt)
{
    external string colvector OCZ_RC, OCZ_RW, OCZ_RY, OCZ_RX
    external real colvector OCZ_RK, OCZ_RV
    string scalar efa, epsilon, ki, kj
    string rowvector blocks, lab
    string matrix rst, rs
    real matrix L, Phi, Vr
    real colvector keep
    real scalar k, i, j, s

    OCZ_RC = J(0, 1, "")
    OCZ_RW = J(0, 1, "")
    OCZ_RY = J(0, 1, "")
    OCZ_RX = J(0, 1, "")
    OCZ_RK = J(0, 1, .)
    OCZ_RV = J(0, 1, .)
    blocks = (c == "m1" ? ("F1", "F3 F4") : ("F1 F2", "F3 F4"))
    for (k = 1; k <= cols(blocks); k++) {
        efa     = blocks[k]
        lab     = tokens(efa)
        epsilon = (c == "m1" ? "" : ".0001")
        ocz_rotate(bn, txt, epsilon, "", "OCZ_rb", "OCZ_L", "OCZ_P", efa)
        s = ocz_se(bn, vn, txt, "OCZ_rb", "OCZ_L", "OCZ_P", "OCZ_Vr", efa)
        if (s != 0) {
            return(s)
        }
        ocz_add(c, k, "eps", "-", strtoreal(st_local("rot_eps")), st_local("rot_eps"))
        L   = st_matrix("OCZ_L")
        Phi = st_matrix("OCZ_P")
        rs  = st_matrixrowstripe("OCZ_L")
        for (i = 1; i <= rows(L); i++) {
            for (j = 1; j <= cols(L); j++) {
                ocz_add(c, k, "Lambda", rs[i, 2] + "|" + lab[j], L[i, j], ocz_hex(L[i, j]))
            }
        }
        for (i = 1; i <= rows(Phi); i++) {
            for (j = 1; j <= cols(Phi); j++) {
                ocz_add(c, k, "Phi", lab[i] + "|" + lab[j], Phi[i, j], ocz_hex(Phi[i, j]))
            }
        }
        Vr   = st_matrix("OCZ_Vr")
        rst  = st_matrixcolstripe("OCZ_Vr")
        keep = J(0, 1, .)
        for (i = 1; i <= rows(rst); i++) {
            if (anyof(lab, rst[i, 2]) & rst[i, 1] != "/") {
                keep = keep \ i
            }
            else if (rst[i, 1] == "/" & substr(rst[i, 2], 1, 4) == "cov(") {
                if (anyof(lab, ocz_psiends(rst[i, 2])[1, 1]) &
                    anyof(lab, ocz_psiends(rst[i, 2])[1, 2])) {
                    keep = keep \ i
                }
            }
        }
        for (i = 1; i <= rows(keep); i++) {
            for (j = 1; j <= rows(keep); j++) {
                ki = rst[keep[i], 1] + ":" + rst[keep[i], 2]
                kj = rst[keep[j], 1] + ":" + rst[keep[j], 2]
                ocz_add(c, k, "V", ki + "|" + kj, Vr[keep[i], keep[j]], ocz_hex(Vr[keep[i], keep[j]]))
            }
        }
    }
    return(0)
}
end
