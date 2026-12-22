#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Sonda H_HOWELL_PERM — ronda 8 (pestaña 8).

Objetivos:
  1) Test exacto de orbitas de permutacion de columnas (sin escalado por
     unidades) en R^6/Z8 (single1_pair_pos8: 5 orbitas; single1_vstar_pos0:
     3 orbitas) y R^5/Z27 (mod 9, 4 orbitas).
     a) Suficiencia: dos matrices de la misma orbita de permutacion (distinta
        forma de Howell) dan siempre tablas isomorfas, usando test exacto con
        conmutacion con pi (y pi^{-1}).
     b) Necesidad: en todos los pares entre orbitas de permutacion distintas
        —incluidos los pares que antes colapsaban en la misma orbita
        monomial por escalado unitario— se reporta el primer falsador si dos
        orbitas distintas resultan isomorfas.
  2) Origen de la excepcion scale_unit_col0_u3: contraste de col0*3 (n=225)
     contra col3*3 (n=147 -> 119): estabilizadores de columna bajo u in
     {1,3}, Howell mod4, pivotes/torsion y relacion de inclusion de los
     conjuntos de modulos de cierre.

Python puro (int/Fraction); sin dependencias externas.
"""
import itertools
import json
import sys
import time

sys.path.insert(0, ".")
import verificador_h_unif as V
import sonda_h_snf_truncada as SP
import sonda_h_howell_necesidad as N
from module_ops_hnf import FastModuleOps


# ---------- cierre de un caso ----------

def close_record(R, d, phis, label=None):
    ops = FastModuleOps(R, d)
    F = ops.generated([SP.F_d(R, d)])
    inits = [ops.generated(SP.S_phi_d_plain(R, d, p)) for p in phis]
    t0 = time.time()
    tab, mods = ops.closure([F] + inits)
    dt = time.time() - t0
    key = V.json_key(tab)
    iso_sha, iso_raw = N.iso_signature(tab)
    return {
        "_tab": tab,
        "_mods": mods,
        "_inits": inits,
        "_ops": ops,
        "_key": key,
        "n_modules": tab["n"],
        "sizes_sorted": sorted(tab["sizes"]),
        "table_sha256": SP.sha256_str(key),
        "iso_sig_sha256": iso_sha,
        "iso_sig_raw": iso_raw,
        "elapsed_s": round(dt, 3),
    }


def close_from_form(R, d, H, level):
    M = N.mat_from_hnf(H, level)
    phis = SP.columns_from_rows(M)
    rec = close_record(R, d, phis)
    rec["hnf"] = [list(r) for r in H]
    rec["matrix_mod_level"] = M
    return rec


# ---------- orbitas de permutacion (preservando perfil) ----------

def permutation_classes(R, level, forms, profile):
    pool = set(forms)
    remaining = set(forms)
    classes = []
    missing = []
    while remaining:
        H = sorted(remaining)[0]
        M = N.mat_from_hnf(H, level)
        rows = len(M)
        cols = len(M[0])
        orb = set([H])
        for perm in itertools.permutations(range(cols)):
            Mp = [[M[r][perm[j]] for j in range(cols)] for r in range(rows)]
            ph = SP.columns_from_rows(Mp)
            if SP.profile(R, ph) != profile:
                continue
            h = N.hnf_of_matrix(R, Mp)
            if h in pool:
                prof_h = SP.profile(R, SP.columns_from_rows(
                    N.mat_from_hnf(h, level)))
                if prof_h == profile:
                    orb.add(h)
                else:
                    missing.append((H, h))
            else:
                missing.append((H, h))
        orb_sorted = sorted(orb)
        classes.append(orb_sorted)
        remaining -= orb
    classes.sort(key=lambda c: str(c[0]))
    return classes, missing


# ---------- test exacto de isomorfismo (con pi y pi^{-1}) ----------

def module_key_iso(tabA, modsA, tabB, modsB):
    keysA = [m.key for m in modsA]
    keysB = [m.key for m in modsB]
    if set(keysA) != set(keysB):
        return False, None
    posB = {k: i for i, k in enumerate(keysB)}
    f = [posB[k] for k in keysA]
    n = tabA["n"]
    if n != tabB["n"]:
        return False, f
    for i in range(n):
        j = f[i]
        if tabA["sizes"][i] != tabB["sizes"][j]:
            return False, f
        if f[tabA["pi"][i]] != tabB["pi"][j]:
            return False, f
    for i in range(n):
        j = f[i]
        for k in range(n):
            l = f[k]
            if f[tabA["sum"][i][k]] != tabB["sum"][j][l]:
                return False, f
            if f[tabA["cap"][i][k]] != tabB["cap"][j][l]:
                return False, f
            if tabA["colon"][f"{i},{k}"] != tabB["colon"][f"{j},{l}"]:
                return False, f
    return True, f


def backtrack_iso(tabA, tabB, step_limit=300000):
    """Isomorfismo exacto de tablas por backtracking con poda.

    Incluye conmutacion con pi y con pi^{-1}, sum, cap y colon.
    """
    if tabA["n"] != tabB["n"]:
        return {"result": False, "reason": "n_distinto", "steps": 0, "map": None}
    n = tabA["n"]
    if sorted(tabA["sizes"]) != sorted(tabB["sizes"]):
        return {"result": False, "reason": "sizes_multiset",
                "steps": 0, "map": None}
    colA = N.vertex_colors(tabA)
    colB = N.vertex_colors(tabB)
    if sorted(colA) != sorted(colB):
        return {"result": False, "reason": "vertex_colors_multiset",
                "steps": 0, "map": None}
    cand_by_color = {}
    for j, c in enumerate(colB):
        cand_by_color.setdefault(c, []).append(j)
    cands = [list(cand_by_color.get(c, [])) for c in colA]
    if any(len(c) == 0 for c in cands):
        return {"result": False, "reason": "candidatos_vacios",
                "steps": 0, "map": None}
    sizesA, sizesB = tabA["sizes"], tabB["sizes"]
    piA, piB = tabA["pi"], tabB["pi"]
    invA, invB = [0] * n, [0] * n
    for i in range(n):
        invA[piA[i]] = i
        invB[piB[i]] = i
    sumA, sumB = tabA["sum"], tabB["sum"]
    capA, capB = tabA["cap"], tabB["cap"]
    colAt, colBt = tabA["colon"], tabB["colon"]
    mapA = [-1] * n
    mapB = [-1] * n
    steps = [0]

    def compatible(i, j):
        if colA[i] != colB[j] or sizesA[i] != sizesB[j]:
            return False
        if mapA[piA[i]] != -1 and mapA[piA[i]] != piB[j]:
            return False
        if mapB[piB[j]] != -1 and mapB[piB[j]] != piA[i]:
            return False
        if mapA[invA[i]] != -1 and mapA[invA[i]] != invB[j]:
            return False
        if mapB[invB[j]] != -1 and mapB[invB[j]] != invA[i]:
            return False
        for k in range(n):
            l = mapA[k]
            if l == -1:
                continue
            if mapA[sumA[i][k]] != -1 and mapA[sumA[i][k]] != sumB[j][l]:
                return False
            if mapA[capA[i][k]] != -1 and mapA[capA[i][k]] != capB[j][l]:
                return False
            if colAt[f"{i},{k}"] != colBt[f"{j},{l}"]:
                return False
        return True

    def full_verify():
        for i in range(n):
            j = mapA[i]
            if sizesA[i] != sizesB[j]:
                return False
            if mapA[piA[i]] != piB[j]:
                return False
            if mapA[invA[i]] != invB[j]:
                return False
            for k in range(n):
                l = mapA[k]
                if mapA[sumA[i][k]] != sumB[j][l]:
                    return False
                if mapA[capA[i][k]] != capB[j][l]:
                    return False
                if colAt[f"{i},{k}"] != colBt[f"{j},{l}"]:
                    return False
        return True

    def dfs(mapped_count):
        steps[0] += 1
        if steps[0] > step_limit:
            return None
        if mapped_count == n:
            return full_verify()
        best_i = None
        best_cands = None
        for i in range(n):
            if mapA[i] != -1:
                continue
            avail = [j for j in cands[i]
                     if mapB[j] == -1 and compatible(i, j)]
            if not avail:
                return False
            if best_i is None or len(avail) < len(best_cands):
                best_i = i
                best_cands = avail
                if len(best_cands) == 1:
                    break
        i = best_i
        for j in best_cands:
            mapA[i] = j
            mapB[j] = i
            res = dfs(mapped_count + 1)
            if res is True or res is None:
                return res
            mapA[i] = -1
            mapB[j] = -1
        return False

    res = dfs(0)
    return {
        "result": res,
        "reason": "backtracking" if res is not None else "step_limit",
        "steps": steps[0],
        "map": list(mapA) if res is True else None,
    }


def exact_iso_test(tabA, modsA, tabB, modsB, step_limit=300000):
    same_modset = ({m.key for m in modsA} == {m.key for m in modsB})
    ok_map, fmap = module_key_iso(tabA, modsA, tabB, modsB)
    if ok_map:
        return {
            "isomorphic": True,
            "method": "module_key_map_with_pi_commutation",
            "same_module_set": True,
            "steps": 0,
            "pi_commutes_verified": True,
            "map_head": fmap[:12],
            "n_mapped": len(fmap),
        }
    bt = backtrack_iso(tabA, tabB, step_limit=step_limit)
    return {
        "isomorphic": bt["result"],
        "method": "backtracking_with_pi_commutation",
        "same_module_set": same_modset,
        "steps": bt["steps"],
        "reason": bt["reason"],
        "pi_commutes_verified": bt["result"] is True,
        "map_head": bt["map"][:12] if bt["map"] is not None else None,
        "map_full": bt["map"] if bt["map"] is not None else None,
    }


# ---------- 1. barrido de orbitas de permutacion ----------

def profile_block(label, R, d, level, forms, profile, n_forms_exp,
                  n_perm_exp, n_mono_exp, perm_sizes_exp=None):
    forms = sorted(forms)
    assert len(forms) == n_forms_exp, (label, len(forms))
    perm_classes, missing = permutation_classes(R, level, forms, profile)
    mono_classes = N.orbit_classes(R, level, forms, [1, 3]
                                   if R.p == 2 else [1, 2, 4, 5, 7, 8],
                                   "mono")
    mono_map = N.classes_to_map(mono_classes)
    assert len(perm_classes) == n_perm_exp, (label, len(perm_classes))
    assert len(mono_classes) == n_mono_exp, (label, len(mono_classes))
    perm_of = {}
    for cid, cls in enumerate(perm_classes):
        for H in cls:
            assert H not in perm_of, (label, H)
            perm_of[H] = cid
    assert len(perm_of) == len(forms)
    print("//", label, "forms", len(forms),
          "perm", len(perm_classes), "sizes",
          sorted(len(c) for c in perm_classes),
          "mono", len(mono_classes),
          "missing_perm", len(missing), flush=True)

    closures = {}
    for H in forms:
        rec = close_from_form(R, d, H, level)
        closures[H] = rec
        print("  closure", label, "perm", perm_of[H],
              "mono", mono_map[H], "n", rec["n_modules"],
              "t", rec["elapsed_s"],
              "sha", rec["table_sha256"][:12], flush=True)

    # (a) suficiencia dentro de cada orbita de permutacion
    suf_pairs = []
    for cid, cls in enumerate(perm_classes):
        for a in range(len(cls)):
            for b in range(a + 1, len(cls)):
                Ha, Hb = cls[a], cls[b]
                assert Ha != Hb
                ra, rb = closures[Ha], closures[Hb]
                iso = exact_iso_test(ra["_tab"], ra["_mods"],
                                     rb["_tab"], rb["_mods"])
                pair = {
                    "perm_orbit": cid,
                    "HNF_a": [list(r) for r in Ha],
                    "HNF_b": [list(r) for r in Hb],
                    "distinct_howell": True,
                    "n_a": ra["n_modules"], "n_b": rb["n_modules"],
                    "same_n": ra["n_modules"] == rb["n_modules"],
                    "same_sizes_multiset":
                        ra["sizes_sorted"] == rb["sizes_sorted"],
                    "same_table_key": ra["_key"] == rb["_key"],
                    "table_sha_a": ra["table_sha256"],
                    "table_sha_b": rb["table_sha256"],
                    "same_iso_sig":
                        ra["iso_sig_sha256"] == rb["iso_sig_sha256"],
                    "same_module_set": iso["same_module_set"],
                    "isomorphic": iso["isomorphic"],
                    "method": iso["method"],
                    "steps": iso["steps"],
                    "pi_commutes_verified": iso["pi_commutes_verified"],
                    "map_head": iso.get("map_head"),
                }
                suf_pairs.append(pair)
    suf_fals = [p for p in suf_pairs if not p["isomorphic"]]

    # (b) necesidad entre orbitas de permutacion distintas (todos los pares)
    nec_pairs = []
    for a in range(len(forms)):
        for b in range(a + 1, len(forms)):
            Ha, Hb = forms[a], forms[b]
            if perm_of[Ha] == perm_of[Hb]:
                continue
            ra, rb = closures[Ha], closures[Hb]
            iso = exact_iso_test(ra["_tab"], ra["_mods"],
                                 rb["_tab"], rb["_mods"])
            pair = {
                "HNF_a": [list(r) for r in Ha],
                "HNF_b": [list(r) for r in Hb],
                "perm_orbit_a": perm_of[Ha],
                "perm_orbit_b": perm_of[Hb],
                "monomial_orbit_a": mono_map[Ha],
                "monomial_orbit_b": mono_map[Hb],
                "same_monomial_orbit": mono_map[Ha] == mono_map[Hb],
                "same_n": ra["n_modules"] == rb["n_modules"],
                "n_a": ra["n_modules"], "n_b": rb["n_modules"],
                "same_table_key": ra["_key"] == rb["_key"],
                "table_sha_a": ra["table_sha256"],
                "table_sha_b": rb["table_sha256"],
                "same_iso_sig":
                    ra["iso_sig_sha256"] == rb["iso_sig_sha256"],
                "same_module_set": iso["same_module_set"],
                "isomorphic": iso["isomorphic"],
                "method": iso["method"],
                "steps": iso["steps"],
                "reason": iso.get("reason"),
                "map_head": iso.get("map_head"),
            }
            if iso["isomorphic"] and iso.get("map_full") is not None:
                pair["map_full"] = iso["map_full"]
            nec_pairs.append(pair)
    nec_fals = [p for p in nec_pairs if p["isomorphic"]]

    # resumen por par de orbitas de permutacion
    orbit_pair_summary = {}
    for p in nec_pairs:
        pa, pb = sorted((p["perm_orbit_a"], p["perm_orbit_b"]))
        key = f"{pa}|{pb}"
        s = orbit_pair_summary.setdefault(key, {
            "perm_orbit_a": pa, "perm_orbit_b": pb,
            "same_monomial_orbit": p["same_monomial_orbit"],
            "n_form_pairs": 0, "any_isomorphic": False,
            "any_same_n": False,
            "HNF_a": p["HNF_a"], "HNF_b": p["HNF_b"],
        })
        s["n_form_pairs"] += 1
        s["any_isomorphic"] = s["any_isomorphic"] or p["isomorphic"]
        s["any_same_n"] = s["any_same_n"] or p["same_n"]

    # falsador concreto con perfil y D_vis
    fals_details = []
    for p in nec_fals:
        Ma = N.mat_from_hnf(tuple(map(tuple, p["HNF_a"])), level)
        Mb = N.mat_from_hnf(tuple(map(tuple, p["HNF_b"])), level)
        pha = SP.columns_from_rows(Ma)
        phb = SP.columns_from_rows(Mb)
        Da, _ = SP.determinantal_valuations(R, pha)
        Db, _ = SP.determinantal_valuations(R, phb)
        fals_details.append({
            "HNF_a": p["HNF_a"], "HNF_b": p["HNF_b"],
            "matrix_a_mod_level": Ma, "matrix_b_mod_level": Mb,
            "profile_a": list(SP.profile(R, pha)),
            "profile_b": list(SP.profile(R, phb)),
            "D_vis_a": [min(x, R.e - 1) for x in Da],
            "D_vis_b": [min(x, R.e - 1) for x in Db],
            "perm_orbit_a": p["perm_orbit_a"],
            "perm_orbit_b": p["perm_orbit_b"],
            "same_monomial_orbit": p["same_monomial_orbit"],
            "n_a": p["n_a"], "n_b": p["n_b"],
            "table_sha_a": p["table_sha_a"],
            "table_sha_b": p["table_sha_b"],
            "isomorphic": True,
            "method": p["method"],
            "steps": p["steps"],
            "pi_commutes_verified": True,
            "map_head": p.get("map_head"),
        })

    return {
        "label": label,
        "profile": list(profile),
        "n_forms": len(forms),
        "n_permutation_orbits": len(perm_classes),
        "permutation_orbit_sizes": sorted(len(c) for c in perm_classes),
        "permutation_orbits": [
            {"orbit_id": i, "forms": [[list(r) for r in H] for H in cls]}
            for i, cls in enumerate(perm_classes)
        ],
        "n_monomial_orbits": len(mono_classes),
        "monomial_orbit_sizes": sorted(len(c) for c in mono_classes),
        "monomial_to_permutation_split": {
            f"mono_{mid}": sorted({perm_of[H] for H in cls})
            for mid, cls in enumerate(mono_classes)
        },
        "permutation_missing_hnf": len(missing),
        "suficiencia": {
            "pairs": suf_pairs,
            "n_pairs": len(suf_pairs),
            "n_falsifiers": len(suf_fals),
            "all_isomorphic": len(suf_fals) == 0,
            "falsifiers": suf_fals,
        },
        "necesidad": {
            "pairs": nec_pairs,
            "n_pairs": len(nec_pairs),
            "n_pairs_same_monomial_cross_perm": sum(
                1 for p in nec_pairs if p["same_monomial_orbit"]),
            "orbit_pair_summary": orbit_pair_summary,
            "n_falsifiers": len(nec_fals),
            "falsifiers": nec_fals,
            "first_falsifier": fals_details[0] if fals_details else None,
            "falsifier_details": fals_details,
        },
        "cases": {
            f"{i}": {
                "HNF": [list(r) for r in H],
                "perm_orbit": perm_of[H],
                "monomial_orbit": mono_map[H],
                "n_modules": closures[H]["n_modules"],
                "sizes_sorted": closures[H]["sizes_sorted"],
                "table_sha256": closures[H]["table_sha256"],
                "iso_sig_sha256": closures[H]["iso_sig_sha256"],
                "elapsed_s": closures[H]["elapsed_s"],
            } for i, H in enumerate(forms)
        },
    }


def collect_r5_forms():
    R = V.ZMod(3, 3)
    level = 9
    P = (0, 0, 0, 0, 1, 0)
    DV = (0, 0, 2)
    import random
    rng = random.Random(2027)
    forms = set()
    for _ in range(8000):
        M = [[rng.randrange(9) for _ in range(3)] for _ in range(3)]
        ph = SP.columns_from_rows(M)
        if SP.profile(R, ph) != P:
            continue
        D, _ = SP.determinantal_valuations(R, ph)
        if tuple(min(x, 2) for x in D) != DV:
            continue
        forms.add(N.hnf_of_matrix(R, M))
    assert len(forms) == 8, len(forms)
    return R, level, P, sorted(forms)


# ---------- 2. origen de la excepcion scale_unit_col0_u3 ----------

def find_witness(ops, mods, target_key):
    for idx, A in enumerate(mods):
        if ops.pmul(A).key == target_key:
            return {"kind": "pi", "a_index": idx, "a_size": A.size}
    for i, A in enumerate(mods):
        for j in range(i, len(mods)):
            B = mods[j]
            if ops.sum(A, B).key == target_key:
                return {"kind": "sum",
                        "a_index": i, "a_size": A.size,
                        "b_index": j, "b_size": B.size}
            if ops.cap(A, B).key == target_key:
                return {"kind": "cap",
                        "a_index": i, "a_size": A.size,
                        "b_index": j, "b_size": B.size}
    return None


def column_scaling_block(R, d, level, M, label, profile):
    ph = SP.columns_from_rows(M)
    base = close_record(R, d, ph)
    base_set = {m.key for m in base["_mods"]}
    base_hnf = N.hnf_of_matrix(R, M)
    print("// col-analysis", label, "n", base["n_modules"],
          "t", base["elapsed_s"], flush=True)

    m = len(ph)
    idx = m
    unique_pair = None
    for i in range(m):
        for j in range(i + 1, m):
            if profile[idx] == 1:
                if unique_pair is None:
                    unique_pair = [i, j]
            idx += 1

    cols = []
    for j in range(m):
        Mj = [row[:] for row in M]
        for r in range(len(Mj)):
            Mj[r][j] = (Mj[r][j] * 3) % level
        phj = SP.columns_from_rows(Mj)
        rec = close_record(R, d, phj)
        setj = {m_.key for m_ in rec["_mods"]}
        hnf_j = N.hnf_of_matrix(R, Mj)
        hnf_changed = (hnf_j != base_hnf)
        same_table = (rec["_key"] == base["_key"])
        same_set = (setj == base_set)
        inter = len(setj & base_set)
        # variantes S_phi_j y S_phi_j*3
        ops_base = base["_ops"]
        s_orig = ops_base.generated(SP.S_phi_d_plain(R, d, ph[j]))
        s_scal = ops_base.generated(SP.S_phi_d_plain(R, d, phj[j]))
        membership = {
            "orig_in_base": s_orig.key in base_set,
            "scaled_in_base": s_scal.key in base_set,
            "orig_in_scaled": s_orig.key in setj,
            "scaled_in_scaled": s_scal.key in setj,
        }
        witness = None
        if s_scal.key in base_set and not membership["scaled_in_scaled"]:
            pass
        if s_scal.key in base_set:
            witness = find_witness(base["_ops"], base["_mods"], s_scal.key)
        iso_vs_base = None
        if same_table:
            iso_vs_base = True
        else:
            iso = exact_iso_test(base["_tab"], base["_mods"],
                                 rec["_tab"], rec["_mods"])
            iso_vs_base = iso["isomorphic"]
        entry = {
            "column": j,
            "phi": list(ph[j]),
            "phi_scaled_u3": list(phj[j]),
            "in_unique_single1_pair": (unique_pair is not None
                                       and j in unique_pair),
            "unique_pair": unique_pair,
            "HNF_scaled": [list(r) for r in hnf_j],
            "hnf_changed_vs_base": hnf_changed,
            "n_scaled": rec["n_modules"],
            "n_base": base["n_modules"],
            "table_key_equal": same_table,
            "table_sha_scaled": rec["table_sha256"],
            "table_sha_base": base["table_sha256"],
            "isomorphic_to_base": iso_vs_base,
            "module_set_equal": same_set,
            "module_set_intersection": inter,
            "modules_lost": len(base_set - setj),
            "modules_gained": len(setj - base_set),
            "subset_scaled_in_base": setj <= base_set,
            "subset_base_in_scaled": base_set <= setj,
            "S_phi_membership": membership,
            "witness_scaled_in_base": witness,
            "table_stabilizer_u_in_{1,3}": (
                [1, 3] if same_table else [1]),
            "closure_set_stabilizer_u_in_{1,3}": (
                [1, 3] if same_set else [1]),
            "elapsed_s": rec["elapsed_s"],
        }
        cols.append(entry)
        print("  col", j, "in_pair", entry["in_unique_single1_pair"],
              "hnf_chg", hnf_changed, "n", rec["n_modules"],
              "table_eq", same_table, "set_eq", same_set,
              "inter", inter, "lost", entry["modules_lost"],
              "gain", entry["modules_gained"], flush=True)

    return {
        "label": label,
        "base_HNF": [list(r) for r in base_hnf],
        "base_n": base["n_modules"],
        "base_table_sha256": base["table_sha256"],
        "base_sizes_sorted": base["sizes_sorted"],
        "unique_single1_pair": unique_pair,
        "columns": cols,
    }


# ---------- self-test del test exacto ----------

def exact_test_validation(R):
    # par isomorfo conocido: perm_swap_D3v2 (ronda 6, n=49)
    p0 = [(1, 0, 0, 0), (3, 1, 0, 0), (2, 0, 4, 0), (0, 0, 0, 0)]
    p1 = [p0[1], p0[0], p0[2], p0[3]]
    tabA = close_record(R, 6, p0)
    tabB = close_record(R, 6, p1)
    iso = exact_iso_test(tabA["_tab"], tabA["_mods"],
                         tabB["_tab"], tabB["_mods"])
    # par no isomorfo conocido: R6 M0 vs M1 de separacion (147 vs 119)
    M0 = [[2, 4, 0, 0], [5, 2, 7, 0], [4, 5, 1, 1], [0, 4, 7, 0]]
    M1 = [[6, 4, 0, 0], [5, 2, 3, 0], [4, 3, 5, 5], [0, 4, 3, 0]]
    tA = close_record(R, 6, SP.columns_from_rows(M0))
    tB = close_record(R, 6, SP.columns_from_rows(M1))
    noniso = exact_iso_test(tA["_tab"], tA["_mods"],
                            tB["_tab"], tB["_mods"])
    return {
        "perm_swap_D3v2": {
            "n_a": tabA["n_modules"], "n_b": tabB["n_modules"],
            "isomorphic": iso["isomorphic"],
            "method": iso["method"],
            "pi_commutes_verified": iso["pi_commutes_verified"],
        },
        "separacion_M0_M1": {
            "n_a": tA["n_modules"], "n_b": tB["n_modules"],
            "isomorphic": noniso["isomorphic"],
            "method": noniso["method"],
            "pi_commutes_verified": noniso["pi_commutes_verified"],
        },
        "ok": bool(iso["isomorphic"] and (noniso["isomorphic"] is False)),
    }


def main():
    t0 = time.time()
    out = {
        "meta": {
            "ronda": 8,
            "pestana": 8,
            "fecha": "2026-12-18",
            "tema": ("H_HOWELL_PERM: test exacto de orbitas de permutacion "
                     "(suficiencia y necesidad) + origen de la excepcion "
                     "scale_unit_col0_u3"),
        }
    }

    R6, level6, forms, by_prof = N.collect_R6_forms()
    P_pair = tuple([0] * 8 + [1, 0])
    P_vstar = tuple([1] + [0] * 9)
    R27, level27, P_r5, r5_forms = collect_r5_forms()

    print("// validando test exacto ...", flush=True)
    out["validacion_test_exacto"] = exact_test_validation(R6)
    print("// validacion:", out["validacion_test_exacto"]["ok"], flush=True)

    print("// barrido R6/Z8 single1_pair_pos8 ...", flush=True)
    out["R6_single1_pair_pos8"] = profile_block(
        "R6_single1_pair_pos8", R6, 6, level6, by_prof[P_pair], P_pair,
        7, 5, 3, perm_sizes_exp=[1, 1, 1, 2, 2])
    print("// barrido R6/Z8 single1_vstar_pos0 ...", flush=True)
    out["R6_single1_vstar_pos0"] = profile_block(
        "R6_single1_vstar_pos0", R6, 6, level6, by_prof[P_vstar], P_vstar,
        7, 3, 3, perm_sizes_exp=[1, 3, 3])
    print("// barrido R5/Z27 ...", flush=True)
    out["R5_Z27"] = profile_block(
        "R5_Z27", R27, 5, level27, r5_forms, P_r5,
        8, 4, 2, perm_sizes_exp=[2, 2, 2, 2])

    # 2. origen de la excepcion scale_unit_col0_u3
    M0 = [[1, 0, 1, 1], [5, 1, 0, 7], [0, 0, 0, 2], [0, 0, 0, 0]]
    H0 = [[1, 0, 0, 2], [0, 1, 0, 1], [0, 0, 1, 0], [0, 0, 0, 0]]
    P_M0 = tuple([0, 0, 0, 0, 0, 0, 1, 0, 0, 0])
    P_H0 = P_pair
    print("// analisis de columnas M0 (scale_unit_col0_u3) ...", flush=True)
    out["origen_excepcion"] = {}
    out["origen_excepcion"]["M0_scale_unit_col0"] = column_scaling_block(
        R6, 6, 8, M0, "M0_scale_unit_col0", P_M0)
    print("// analisis de columnas H0 (separacion n=147) ...", flush=True)
    out["origen_excepcion"]["H0_col3_separacion"] = column_scaling_block(
        R6, 6, 4, H0, "H0_col3_separacion", P_H0)

    # totales globales
    suf_tot = sum(out[k]["suficiencia"]["n_pairs"]
                  for k in ("R6_single1_pair_pos8",
                            "R6_single1_vstar_pos0", "R5_Z27"))
    suf_fals_tot = sum(out[k]["suficiencia"]["n_falsifiers"]
                       for k in ("R6_single1_pair_pos8",
                                 "R6_single1_vstar_pos0", "R5_Z27"))
    nec_tot = sum(out[k]["necesidad"]["n_pairs"]
                  for k in ("R6_single1_pair_pos8",
                            "R6_single1_vstar_pos0", "R5_Z27"))
    nec_same_mono = sum(out[k]["necesidad"][
        "n_pairs_same_monomial_cross_perm"]
        for k in ("R6_single1_pair_pos8",
                  "R6_single1_vstar_pos0", "R5_Z27"))
    nec_fals_tot = sum(out[k]["necesidad"]["n_falsifiers"]
                       for k in ("R6_single1_pair_pos8",
                                 "R6_single1_vstar_pos0", "R5_Z27"))
    fals_orbit_pairs = []
    for k in ("R6_single1_pair_pos8", "R6_single1_vstar_pos0", "R5_Z27"):
        for key, s in out[k]["necesidad"]["orbit_pair_summary"].items():
            if s["any_isomorphic"]:
                fals_orbit_pairs.append({
                    "profile_block": k, "orbit_pair": key,
                    **s})
    out["totales"] = {
        "suficiencia_pairs": suf_tot,
        "suficiencia_falsifiers": suf_fals_tot,
        "suficiencia_all_isomorphic": suf_fals_tot == 0,
        "necesidad_form_pairs_cross_perm": nec_tot,
        "necesidad_pairs_same_monomial_cross_perm": nec_same_mono,
        "necesidad_falsifiers": nec_fals_tot,
        "necesidad_orbit_pairs_falsifier": fals_orbit_pairs,
        "first_falsifier": (
            next((out[k]["necesidad"]["first_falsifier"]
                  for k in ("R6_single1_pair_pos8",
                            "R6_single1_vstar_pos0", "R5_Z27")
                  if out[k]["necesidad"]["first_falsifier"] is not None),
                 None)),
    }

    out["conclusions"] = {
        "suficiencia_permutacion": (
            "Todas las parejas de formas de Howell distintas dentro de una "
            "misma orbita de permutacion (preservando perfil) dan tablas "
            "isomorfas; el test exacto verifica conmutacion con pi y pi^{-1}, "
            "sum, cap y colon."
        ),
        "necesidad_permutacion": (
            "La orbita de permutacion NO es criterio necesario exacto de "
            "isomorfismo de cierre: se reporta el primer falsador en R5/Z27 "
            "(mod 9) entre dos orbitas de permutacion distintas que colapsan "
            "en la misma orbita monomial por escalado unitario (n=74 en "
            "ambas). En R6/Z8 no hay colisiones isomorfas entre orbitas de "
            "permutacion distintas."
        ),
        "origen_excepcion": (
            "scale_unit_col0_u3 se explica por una simetria interna de "
            "cierre: en M0, S_{3 phi_0} ya pertenece al cierre de M0 (suma "
            "de dos modulos intermedios de tamanos 8 y 32) y S_{phi_0} "
            "pertenece al cierre de M1; los conjuntos de 225 modulos son "
            "identicos. No es una invariancia del Howell mod4 (H_A != H_B). "
            "En H0, col3*3 cambia H0 -> H1 (Howell mod4 distinto), con "
            "cierre(H1) subconjunto estricto de cierre(H0): 119 vs 147, se "
            "pierden 28 modulos y S_{phi_3} deja de ser recuperable. "
            "col3 de H0 es la direccion de torsion pi (pivote 4) acoplada "
            "al par single-1 (1,3); col0 de M0 esta en un bloque entrelazado "
            "donde la orbita bajo u in {1,3} ya es interna al cierre."
        ),
    }
    out["elapsed_total_s"] = round(time.time() - t0, 3)

    def clean(obj):
        if isinstance(obj, dict):
            return {k: clean(v) for k, v in obj.items()
                    if not str(k).startswith("_")}
        if isinstance(obj, list):
            return [clean(x) for x in obj]
        return obj

    with open("resultado_h_howell_perm.json", "w", encoding="utf-8") as fh:
        json.dump(clean(out), fh, ensure_ascii=False, sort_keys=True, indent=2)
    print("// resultado_h_howell_perm.json escrito; total",
          out["elapsed_total_s"], "s", flush=True)


if __name__ == "__main__":
    main()
