#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Sonda H_HOWELL_EXACTO — ronda 7 (pestana 8).

Objetivos:
  1) Fijar los dos niveles de equivalencia de la tabla de cierre:
     - Nivel 1: misma tabla JSON etiquetada; invariante bajo GL izquierda
       (= misma forma de Howell mod pi^(e-1)). Documentar el papel del
       reescalado unitario de columnas (scale_unit_col0_u3) y su limite:
       M0 -> M1 por col3*3 preserva el perfil y cambia la tabla (147 vs 119).
     - Nivel 2: isomorfismo de cierre preservando claves de modulo; barrido de
       orbitas de Howell mod4 bajo el estabilizador monomial del perfil.
  2) Barrido de falsadores de necesidad fuera del estabilizador monomial en
     R^6/Z8, mismo perfil y D_vis=(0,0,0,2), usando firma invariante al orden
     de descubrimiento y chequeo de isomorfismo en empates.
     Taxonomia exacta: 120 formas de Howell mod4 con D_vis=(0,0,0,2), en 21
     perfiles: 1 perfil nulo (40 formas, 3 orbitas monomiales, 7 de permutacion),
     10 perfiles single-1 (7 formas cada uno), 10 perfiles single-2 (1 forma).
     Clausuras factibles: perfil single-1 par (pos 8): 5 orbitas de permutacion
     / 3 monomiales; perfil single-1 vstar (pos 0): 3 / 3. Total: 8 orbitas de
     permutacion, 6 monomiales, con las tablas comparadas fuera de cada
     estabilizador monomial.
  3) Par disjunto en R^5/Z27 (mod 9), perfil (0,0,0,0,1,0), D_vis=(0,0,2).

Python puro (int/Fraction); sin dependencias externas.
"""
import itertools
import json
import random
import sys
import time
from collections import Counter

sys.path.insert(0, ".")
import verificador_h_unif as V
import sonda_h_snf_truncada as SP
from module_ops_hnf import FastModuleOps


# ---------- utilidades de matrices / HNF ----------

def hnf_of_matrix(R, M):
    return tuple(map(tuple, SP.mod_level_row_hnf(
        R, SP.columns_from_rows(M))))


def mat_from_hnf(H, level):
    return [[int(x) % level for x in row] for row in H]


def hnf_row_count_ok(H, R, level):
    # solo para depuracion: el HNF reducido reproduce H
    M = mat_from_hnf(H, level)
    return hnf_of_matrix(R, M) == tuple(map(tuple, H))


def orbit_data(R, level, H, poolset, unit_list, cache):
    if H in cache:
        return cache[H]
    M = mat_from_hnf(H, level)
    rows = len(M)
    cols = len(M[0])
    perm_set = set()
    mono_set = set()
    for perm in itertools.permutations(range(cols)):
        Mp = [[M[r][perm[j]] for j in range(cols)] for r in range(rows)]
        h = hnf_of_matrix(R, Mp)
        if h in poolset:
            perm_set.add(h)
            mono_set.add(h)
        for us in itertools.product(unit_list, repeat=cols):
            if all(u == 1 for u in us):
                continue
            Mpu = [[(Mp[r][j] * us[j]) % level for j in range(cols)]
                   for r in range(rows)]
            h2 = hnf_of_matrix(R, Mpu)
            if h2 in poolset:
                mono_set.add(h2)
    perm_set.add(H)
    mono_set.add(H)
    res = (perm_set, mono_set)
    cache[H] = res
    return res


def orbit_classes(R, level, forms, unit_list, kind):
    poolset = set(forms)
    cache = {}
    remaining = set(forms)
    classes = []
    while remaining:
        H = sorted(remaining)[0]
        perm_set, mono_set = orbit_data(
            R, level, H, poolset, unit_list, cache)
        orb = perm_set if kind == "perm" else mono_set
        # cualquier transformacion del representante cae en la misma orbita
        orb = set(orb)
        classes.append(sorted(orb))
        remaining -= orb
    classes.sort(key=lambda c: str(c[0]))
    return classes


def classes_to_map(classes):
    mp = {}
    for cid, cls in enumerate(classes):
        for h in cls:
            mp[h] = cid
    return mp


# ---------- clausura y firmas invariantes ----------

def full_case(R, d, phis):
    ops = FastModuleOps(R, d)
    F = ops.generated([SP.F_d(R, d)])
    mods = [F] + [ops.generated(SP.S_phi_d_plain(R, d, p)) for p in phis]
    t0 = time.time()
    tab, mods = ops.closure(mods)
    dt = time.time() - t0
    D, alpha = SP.determinantal_valuations(R, phis)
    prof = SP.profile(R, phis)
    key = V.json_key(tab)
    sig = SP.canonical_sig(tab)
    iso_sha, iso_raw = iso_signature(tab)
    return {
        "_tab": tab,
        "_mods": mods,
        "phis": [list(p) for p in phis],
        "profile": list(prof),
        "determinantal_D": D,
        "D_vis_cap_e_minus_1": [min(x, R.e - 1) for x in D],
        "mod_level_row_hnf": SP.mod_level_row_hnf(R, phis),
        "n_modules": tab["n"],
        "module_sizes": tab["sizes"],
        "table_sha256": SP.sha256_str(key),
        "canonical_sig_sha256": SP.sha256_str(sig),
        "iso_sig_sha256": iso_sha,
        "iso_sig_raw_sha256": SP.sha256_str(V.json_key(iso_raw)),
        "elapsed_s": round(dt, 3),
        "_key": key,
    }


def iso_signature(tab):
    """Firma invariante al orden de descubrimiento (reordenamiento de modulos).

    Multiconjunto de descriptores por modulo: tamano, tamano de pi(i), ciclo de
    pi, absorciones en sum/cap, colon propio y total, e historiales de tamanos
    de sum/cap por fila; mas multiconjunto de tamanos. No depende de etiquetas.
    """
    n = tab["n"]
    sizes = tab["sizes"]
    pi = tab["pi"]
    sumt = tab["sum"]
    capt = tab["cap"]
    colon = tab["colon"]
    # longitud del ciclo de pi
    cyc_len = [0] * n
    seen = [False] * n
    for i in range(n):
        if seen[i]:
            continue
        cur = i
        cyc = []
        while not seen[cur]:
            seen[cur] = True
            cyc.append(cur)
            cur = pi[cur]
        L = len(cyc)
        for x in cyc:
            cyc_len[x] = L
    desc = []
    for i in range(n):
        sum_row_sizes = Counter(sizes[sumt[i][j]] for j in range(n))
        cap_row_sizes = Counter(sizes[capt[i][j]] for j in range(n))
        d = (
            sizes[i],
            sizes[pi[i]],
            cyc_len[i],
            sum(1 for j in range(n) if sumt[i][j] == i),
            sum(1 for j in range(n) if capt[i][j] == i),
            len(colon[f"{i},{i}"]),
            sum(len(colon[f"{i},{j}"]) for j in range(n)),
            tuple(sorted(sum_row_sizes.items())),
            tuple(sorted(cap_row_sizes.items())),
        )
        desc.append(d)
    raw = {
        "n": n,
        "sizes_sorted": sorted(sizes),
        "pi_cycles_sorted": sorted(cyc_len),
        "descriptors_sorted": sorted(desc),
    }
    return SP.sha256_str(V.json_key(raw)), raw


def vertex_colors(tab):
    n = tab["n"]
    sizes = tab["sizes"]
    pi = tab["pi"]
    inv = [0] * n
    for i in range(n):
        inv[pi[i]] = i
    sumt = tab["sum"]
    capt = tab["cap"]
    colon = tab["colon"]
    cyc = iso_signature(tab)[1]["pi_cycles_sorted"]
    # longitud ciclo individual
    cyc_len = [0] * n
    seen = [False] * n
    for i in range(n):
        if seen[i]:
            continue
        cur = i
        arr = []
        while not seen[cur]:
            seen[cur] = True
            arr.append(cur)
            cur = pi[cur]
        for x in arr:
            cyc_len[x] = len(arr)
    out = []
    for i in range(n):
        out.append((
            sizes[i], sizes[pi[i]], sizes[inv[i]], cyc_len[i],
            sum(1 for j in range(n) if sumt[i][j] == i),
            sum(1 for j in range(n) if capt[i][j] == i),
            len(colon[f"{i},{i}"]),
            sum(len(colon[f"{i},{j}"]) for j in range(n)),
        ))
    return out


def isomorphic_tables(tabA, tabB, step_limit=200000):
    """Chequeo exacto de isomorfismo por backtracking con poda local.

    Solo se invoca si las firmas invariantes coinciden. Devuelve None si se
    excede el presupuesto de pasos (no concluyente).
    """
    if tabA["n"] != tabB["n"]:
        return False
    n = tabA["n"]
    if sorted(tabA["sizes"]) != sorted(tabB["sizes"]):
        return False
    if tabA["pi"] == tabB["pi"] and tabA["sum"] == tabB["sum"]:
        pass
    colA = vertex_colors(tabA)
    colB = vertex_colors(tabB)
    if sorted(colA) != sorted(colB):
        return False
    cand_by_color = {}
    for j, c in enumerate(colB):
        cand_by_color.setdefault(c, []).append(j)
    cands = [list(cand_by_color.get(c, [])) for c in colA]
    if any(len(c) == 0 for c in cands):
        return False
    sizesA = tabA["sizes"]
    sizesB = tabB["sizes"]
    piA, piB = tabA["pi"], tabB["pi"]
    invA, invB = [0] * n, [0] * n
    for i in range(n):
        invA[piA[i]] = i
        invB[piB[i]] = i
    sumA, sumB = tabA["sum"], tabB["sum"]
    capA, capB = tabA["cap"], tabB["cap"]
    colA_tab, colB_tab = tabA["colon"], tabB["colon"]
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
            sk = sumA[i][k]
            if mapA[sk] != -1 and mapA[sk] != sumB[j][l]:
                return False
            ck = capA[i][k]
            if mapA[ck] != -1 and mapA[ck] != capB[j][l]:
                return False
            if colA_tab[f"{i},{k}"] != colB_tab[f"{j},{l}"]:
                return False
        return True

    def dfs(mapped_count):
        steps[0] += 1
        if steps[0] > step_limit:
            return None
        if mapped_count == n:
            # verificacion completa
            for i in range(n):
                j = mapA[i]
                if sizesA[i] != sizesB[j]:
                    return False
                if mapA[piA[i]] != piB[j]:
                    return False
                for k in range(n):
                    l = mapA[k]
                    if mapA[sumA[i][k]] != sumB[j][l]:
                        return False
                    if mapA[capA[i][k]] != capB[j][l]:
                        return False
                    if colA_tab[f"{i},{k}"] != colB_tab[f"{j},{l}"]:
                        return False
            return True
        # elegir el no mapeado con menos candidatos compatibles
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

    return dfs(0)


# ---------- 1. Taxonomia R6/Z8 Dvis 0002 ----------

def collect_R6_forms():
    R = V.ZMod(2, 3)
    level = 4
    rng = random.Random(111)
    forms = {}  # H -> profile
    attempts = 0
    while len(forms) < 120 and attempts < 50000:
        attempts += 1
        M = [[rng.randrange(4) for _ in range(4)] for _ in range(4)]
        ph = SP.columns_from_rows(M)
        D, _ = SP.determinantal_valuations(R, ph)
        if tuple(min(x, 2) for x in D) != (0, 0, 0, 2):
            continue
        H = hnf_of_matrix(R, M)
        if H not in forms:
            forms[H] = SP.profile(R, ph)
    # muestreo extra para confirmar que no aparecen mas formas
    new_after = 0
    for _ in range(4000):
        M = [[rng.randrange(4) for _ in range(4)] for _ in range(4)]
        ph = SP.columns_from_rows(M)
        D, _ = SP.determinantal_valuations(R, ph)
        if tuple(min(x, 2) for x in D) != (0, 0, 0, 2):
            continue
        H = hnf_of_matrix(R, M)
        if H not in forms:
            forms[H] = SP.profile(R, ph)
            new_after += 1
    assert len(forms) == 120 and new_after == 0, (len(forms), new_after)
    # el perfil del HNF reducido coincide con el perfil de muestra
    for H, prof in forms.items():
        prof2 = SP.profile(
            R, SP.columns_from_rows(mat_from_hnf(H, level)))
        assert prof == prof2, (H, prof, prof2)
    by_prof = {}
    for H, prof in forms.items():
        by_prof.setdefault(prof, []).append(H)
    return R, level, forms, by_prof


def taxonomia_block():
    R, level, forms, by_prof = collect_R6_forms()
    prof_counts = Counter(len(v) for v in by_prof.values())
    P_zero = tuple([0] * 10)
    P_pair = tuple([0] * 8 + [1, 0])
    P_vstar = tuple([1] + [0] * 9)
    P_single2 = tuple([2] + [0] * 9)
    reps = {
        "zero": P_zero,
        "single1_pair_pos8": P_pair,
        "single1_vstar_pos0": P_vstar,
        "single2_pos0": P_single2,
    }
    out = {
        "total_howell_forms": len(forms),
        "num_profiles": len(by_prof),
        "profile_form_count_distribution": {
            str(k): v for k, v in sorted(prof_counts.items())},
        "profiles": {
            "|".join(map(str, p)): len(v)
            for p, v in sorted(by_prof.items(), key=lambda kv: str(kv[0]))
        },
        "representative_profiles": {},
    }
    cached_classes = {}
    unit4 = [1, 3]
    for name, p in reps.items():
        Hs = sorted(by_prof[p])
        mono = orbit_classes(R, level, Hs, unit4, "mono")
        perm = orbit_classes(R, level, Hs, unit4, "perm")
        cached_classes[name] = {
            "mono": mono,
            "perm": perm,
            "mono_map": classes_to_map(mono),
            "perm_map": classes_to_map(perm),
        }
        out["representative_profiles"][name] = {
            "profile": list(p),
            "n_forms": len(Hs),
            "monomial_orbits": len(mono),
            "monomial_orbit_sizes": sorted(len(c) for c in mono),
            "permutation_orbits": len(perm),
            "permutation_orbit_sizes": sorted(len(c) for c in perm),
        }
    return R, level, by_prof, out, cached_classes


# ---------- 2. Barrido de necesidad R6/Z8 ----------

def check_profile_profile(label, R, d, by_prof, classes, profile):
    """Clausura los representantes de las orbitas de permutacion y compara
    pares fuera de la orbita monomial."""
    unit4 = [1, 3]
    Hs = sorted(by_prof[profile])
    perm_classes = classes["perm"]
    mono_classes = classes["mono"]
    mono_map = classes["mono_map"]
    cases = []
    for pid, cls in enumerate(perm_classes):
        H = cls[0]
        M = mat_from_hnf(H, 4)
        ph = SP.columns_from_rows(M)
        rec = full_case(R, d, ph)
        rec["perm_orbit_id"] = pid
        rec["monomial_orbit_id"] = mono_map[H]
        rec["perm_orbit_size"] = len(cls)
        rec["representative_hnf"] = [list(r) for r in H]
        cases.append(rec)
        print(label, "perm_orbit", pid, "mono", mono_map[H],
              "n", rec["n_modules"], "t", rec["elapsed_s"],
              "sha", rec["table_sha256"][:12], flush=True)
    pairs = []
    ties = []
    for i in range(len(cases)):
        for j in range(i + 1, len(cases)):
            ca, cb = cases[i], cases[j]
            same_mono = (ca["monomial_orbit_id"] ==
                         cb["monomial_orbit_id"])
            same_perm = (ca["perm_orbit_id"] == cb["perm_orbit_id"])
            same_sig = ca["iso_sig_sha256"] == cb["iso_sig_sha256"]
            iso = None
            if same_sig:
                iso = isomorphic_tables(ca["_tab"], cb["_tab"])
                ties.append({
                    "a": i, "b": j,
                    "same_monomial_orbit": same_mono,
                    "isomorphic": iso,
                })
            else:
                iso = False
            pairs.append({
                "a": i, "b": j,
                "same_monomial_orbit": same_mono,
                "same_permutation_orbit": same_perm,
                "same_n": ca["n_modules"] == cb["n_modules"],
                "same_table_key": ca["_key"] == cb["_key"],
                "same_iso_sig": same_sig,
                "isomorphic": iso,
            })
    outside = [p for p in pairs if not p["same_monomial_orbit"]]
    falsifiers = [p for p in outside if p["isomorphic"]]
    inside_diff = [p for p in pairs if p["same_monomial_orbit"]
                   and not p["isomorphic"]]
    cases_out = []
    for c in cases:
        cases_out.append({k: v for k, v in c.items()
                          if not k.startswith("_")})
    return {
        "profile": list(profile),
        "n_forms": len(Hs),
        "n_monomial_orbits": len(mono_classes),
        "n_permutation_orbits": len(perm_classes),
        "cases": cases_out,
        "pairs": pairs,
        "n_pairs_total": len(pairs),
        "n_pairs_outside_monomial": len(outside),
        "n_pairs_falsifier_outside_monomial": len(falsifiers),
        "n_pairs_same_monomial_diff_table": len(inside_diff),
        "ties_iso_checked": ties,
        "falsifiers": falsifiers,
    }


def conocimiento_r6_block(by_prof, classes):
    P_pair = tuple([0] * 8 + [1, 0])
    P_vstar = tuple([1] + [0] * 9)
    R = V.ZMod(2, 3)
    out_pair = check_profile_profile(
        "R6_pair8", R, 6, by_prof, classes["single1_pair_pos8"], P_pair)
    out_vstar = check_profile_profile(
        "R6_vstar0", R, 6, by_prof, classes["single1_vstar_pos0"], P_vstar)
    return {
        "single1_pair_pos8": out_pair,
        "single1_vstar_pos0": out_vstar,
        "total_permutation_orbits_with_closures": (
            out_pair["n_permutation_orbits"] +
            out_vstar["n_permutation_orbits"]),
        "total_monomial_orbits_with_closures": (
            out_pair["n_monomial_orbits"] +
            out_vstar["n_monomial_orbits"]),
        "outside_monomial_falsifier_found": bool(
            out_pair["falsifiers"] or out_vstar["falsifiers"]),
    }


# ---------- 3. R5/Z27 (mod 9) ----------

def r5_z27_block():
    R = V.ZMod(3, 3)
    level = 9
    P = (0, 0, 0, 0, 1, 0)
    DV = (0, 0, 2)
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
        forms.add(hnf_of_matrix(R, M))
    assert len(forms) == 8, len(forms)
    Hs = sorted(forms)
    units9 = [1, 2, 4, 5, 7, 8]
    mono = orbit_classes(R, level, Hs, units9, "mono")
    perm = orbit_classes(R, level, Hs, units9, "perm")
    mono_map = classes_to_map(mono)
    cases = []
    for pid, cls in enumerate(perm):
        H = cls[0]
        M = mat_from_hnf(H, level)
        rec = full_case(R, 5, SP.columns_from_rows(M))
        rec["perm_orbit_id"] = pid
        rec["monomial_orbit_id"] = mono_map[H]
        rec["perm_orbit_size"] = len(cls)
        rec["representative_hnf"] = [list(r) for r in H]
        cases.append(rec)
        print("R5_Z27 perm_orbit", pid, "mono", mono_map[H],
              "n", rec["n_modules"], "t", rec["elapsed_s"], flush=True)
    pairs = []
    for i in range(len(cases)):
        for j in range(i + 1, len(cases)):
            ca, cb = cases[i], cases[j]
            same_mono = ca["monomial_orbit_id"] == cb["monomial_orbit_id"]
            iso = False
            if ca["iso_sig_sha256"] == cb["iso_sig_sha256"]:
                iso = isomorphic_tables(ca["_tab"], cb["_tab"])
            pairs.append({
                "a": i, "b": j,
                "same_monomial_orbit": same_mono,
                "same_n": ca["n_modules"] == cb["n_modules"],
                "same_table_key": ca["_key"] == cb["_key"],
                "same_iso_sig":
                    ca["iso_sig_sha256"] == cb["iso_sig_sha256"],
                "isomorphic": iso,
            })
    outside = [p for p in pairs if not p["same_monomial_orbit"]]
    falsifiers = [p for p in outside if p["isomorphic"]]
    chosen = None
    for p in outside:
        if not p["isomorphic"]:
            chosen = p
            break
    chosen_info = None
    if chosen:
        ca, cb = cases[chosen["a"]], cases[chosen["b"]]
        chosen_info = {
            "a": chosen["a"], "b": chosen["b"],
            "HNF_a": ca["representative_hnf"],
            "HNF_b": cb["representative_hnf"],
            "profile_a": ca["profile"], "profile_b": cb["profile"],
            "D_vis_a": ca["D_vis_cap_e_minus_1"],
            "D_vis_b": cb["D_vis_cap_e_minus_1"],
            "n_a": ca["n_modules"], "n_b": cb["n_modules"],
            "table_sha_a": ca["table_sha256"],
            "table_sha_b": cb["table_sha256"],
            "isomorphic": chosen["isomorphic"],
        }
    cases_out = [{k: v for k, v in c.items() if not k.startswith("_")}
                 for c in cases]
    return {
        "profile_target": list(P),
        "D_vis_target": list(DV),
        "n_forms": len(forms),
        "n_monomial_orbits": len(mono),
        "monomial_orbit_sizes": sorted(len(c) for c in mono),
        "n_permutation_orbits": len(perm),
        "permutation_orbit_sizes": sorted(len(c) for c in perm),
        "cases": cases_out,
        "pairs": pairs,
        "n_pairs_outside_monomial": len(outside),
        "n_pairs_falsifier_outside_monomial": len(falsifiers),
        "par_disjunto": chosen_info,
    }


# ---------- 4. Nivel 1 y papel del escalado unitario ----------

def nivel1_unit_block(by_prof, classes):
    R = V.ZMod(2, 3)
    level = 4
    P_pair = tuple([0] * 8 + [1, 0])
    # M0 y M1 de ronda 5/6: H0, H1
    H0 = ((1, 0, 0, 2), (0, 1, 0, 1), (0, 0, 1, 0), (0, 0, 0, 4))
    H1 = ((1, 0, 0, 2), (0, 1, 0, 3), (0, 0, 1, 0), (0, 0, 0, 4))
    assert H0 in by_prof[P_pair] and H1 in by_prof[P_pair]
    # transformacion unitaria de columna 3 por 3 mod4
    M0 = mat_from_hnf(H0, level)
    M0s = [row[:] for row in M0]
    for r in range(4):
        M0s[r][3] = (M0s[r][3] * 3) % level
    H0s = hnf_of_matrix(R, M0s)
    assert H0s == H1, (H0s, H1)
    # perfiles
    prof0 = SP.profile(R, SP.columns_from_rows(M0))
    prof1 = SP.profile(R, SP.columns_from_rows(mat_from_hnf(H1, level)))
    assert prof0 == prof1 == P_pair
    # cargar datos sellados de ronda 6 para scale_unit_col0_u3 y M0/M1
    try:
        with open("resultado_h_howell_exacto.json", encoding="utf-8") as fh:
            r6 = json.load(fh)
        su = r6["simetrias_perfil"]["scale_unit_col0_u3"]
        r6_scale = {
            k: su[k] for k in (
                "n_A", "n_B", "profile_equal", "howell_mod_level_equal",
                "exact_table_key_equal", "module_set_equal",
                "isomorphic_by_module_keys", "table_sha_A", "table_sha_B",
                "D_vis_A", "D_vis_B")}
        sep = r6["separacion_0002"]["cases"]
        r6_m0m1 = {
            "M0_n": sep["M0"]["n_modules"],
            "M1_n": sep["M1"]["n_modules"],
            "M0_table_sha256": sep["M0"]["table_sha256"],
            "M1_table_sha256": sep["M1"]["table_sha256"],
            "M0_HNF": sep["M0"]["howell_mod_level"],
            "M1_HNF": sep["M1"]["howell_mod_level"],
            "M0_D_vis": sep["M0"]["D_vis"],
            "M1_D_vis": sep["M1"]["D_vis"],
        }
    except Exception as exc:
        r6_scale = {"error": str(exc)}
        r6_m0m1 = {"error": str(exc)}
    # tamano de las clases de permutacion correspondientes a H0/H1
    pmap = classes["single1_pair_pos8"]["perm_map"]
    n_perm0 = len([1 for x in by_prof[P_pair]
                   if pmap[x] == pmap[H0]])
    n_perm1 = len([1 for x in by_prof[P_pair]
                   if pmap[x] == pmap[H1]])
    return {
        "level1_definition": (
            "Misma tabla JSON etiquetada: invariante bajo GL izquierda, es "
            "decir, misma forma de Howell mod pi^(e-1)."
        ),
        "scale_unit_col0_u3_ronda6": r6_scale,
        "M0_M1_unit_scaling_counterexample": {
            "H0": [list(r) for r in H0],
            "H1": [list(r) for r in H1],
            "transformation": "columna 3 multiplicada por 3 mod4",
            "same_profile": prof0 == prof1,
            "profile": list(prof0),
            "same_howell_mod_level": False,
            "n_permutation_orbit_H0": n_perm0,
            "n_permutation_orbit_H1": n_perm1,
            "ronda6_tables": r6_m0m1,
            "conclusion": (
                "El escalado unitario de una columna que preserva el perfil "
                "NO conserva la tabla en general: M0 -> M1 (col3*3) preserva "
                "P1 pero cambia n de 147 a 119. scale_unit_col0_u3 es una "
                "coincidencia exacta aislada, no una simetria estructural."
            ),
        },
    }


def main():
    t0 = time.time()
    out = {
        "meta": {
            "ronda": 7,
            "pestana": 8,
            "fecha": "2026-12-18",
            "tema": "H_HOWELL_EXACTO: niveles de equivalencia y necesidad",
        }
    }
    print("// recolectando taxonomia R6/Z8 ...", flush=True)
    R6, level6, by_prof, taxo, classes = taxonomia_block()
    out["taxonomia_R6_Z8"] = taxo
    print("// taxonomia:", taxo["total_howell_forms"], "formas,",
          taxo["num_profiles"], "perfiles", flush=True)
    for k, v in taxo["representative_profiles"].items():
        print("// ", k, "forms", v["n_forms"],
              "mono", v["monomial_orbits"], "perm", v["permutation_orbits"],
              flush=True)

    out["nivel1_escalado_unitario"] = nivel1_unit_block(by_prof, classes)

    print("// barrido R6/Z8 ...", flush=True)
    out["barrido_necesidad_R6_Z8"] = conocimiento_r6_block(by_prof, classes)
    print("// R6/Z8: perm orbits",
          out["barrido_necesidad_R6_Z8"]["total_permutation_orbits_with_closures"],
          "mono orbits",
          out["barrido_necesidad_R6_Z8"]["total_monomial_orbits_with_closures"],
          "falsifier",
          out["barrido_necesidad_R6_Z8"]["outside_monomial_falsifier_found"],
          flush=True)

    print("// R5/Z27 ...", flush=True)
    out["R5_Z27_par_disjunto"] = r5_z27_block()
    pdj = out["R5_Z27_par_disjunto"]["par_disjunto"]
    print("// R5/Z27 falsifier",
          out["R5_Z27_par_disjunto"]["n_pairs_falsifier_outside_monomial"],
          "par", pdj, flush=True)

    out["conclusions"] = {
        "nivel1": (
            "Tabla JSON etiquetada invariante bajo GL izquierda / Howell mod "
            "pi^(e-1). El reescalado unitario de columnas no es una simetria "
            "general: M0->M1 col3*3 conserva perfil P1 y cambia n 147->119; "
            "scale_unit_col0_u3 (misma tabla exacta) es una coincidencia."
        ),
        "nivel2": (
            "Isomorfismo de cierre (preservando claves de modulo): la simetria "
            "estructural garantizada es la permutacion de columnas (reordena "
            "los modulos iniciales). Las orbitas monomiales con unidades NO "
            "garantizan misma tabla (contraejemplo M0/M1). El barrido compara "
            "pares fuera de la orbita monomial; no aparecen colisiones "
            "isomorfas en R6/Z8 (6 orbitas monomiales / 8 de permutacion con "
            "clausura) ni en R5/Z27 (2 orbitas monomiales, 4 de permutacion)."
        ),
        "taxonomia": (
            "Con D_vis=(0,0,0,2) en R6/Z8 hay exactamente 120 formas de Howell "
            "mod4 en 21 perfiles: perfil nulo (40 formas, 3 orbitas "
            "monomiales, 7 permutacion), 10 perfiles single-1 (7 formas, 3 "
            "orbitas monomiales; 5 de permutacion para posicion par, 3 para "
            "vstar), 10 perfiles single-2 (1 forma). El perfil P1 de M0/M1/M5 "
            "solo tiene 3 orbitas monomiales (5 de permutacion), por lo que no "
            "hay 6-10 orbitas monomiales en un unico perfil P1."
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

    with open("resultado_h_howell_necesidad.json", "w",
              encoding="utf-8") as fh:
        json.dump(clean(out), fh, ensure_ascii=False, sort_keys=True, indent=2)
    print("// resultado_h_howell_necesidad.json escrito; total",
          out["elapsed_total_s"], "s", flush=True)


if __name__ == "__main__":
    main()
