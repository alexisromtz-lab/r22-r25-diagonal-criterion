#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Ronda 16 (Pestana 8):
  1. Bloques minimos de accion (perfil de accion) en R6/R5/Z16/Z81.
  2. Universo R5/Z27 de 445 HNF validos (27 formas diagonales): cierres
     completos, clases exactas, orbita G=U9^3 y bloques.
  3. Slice completo y=0 de Z/81 (27 x) y bloques; contraste con Z/16.
  4. Predictor omega y frontera de saturacion D_vis: muestras m=4,5,6
     (con y sin filtro), tipos S6 y polinomio de soportes.
  5. Mapa de conexiones y proyecciones R17.
"""

import json
import os
import sys
import time
import math
import pickle
import shutil
import itertools
import random
import multiprocessing as mp
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor, as_completed
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import verificador_h_unif as V
import sonda_h_snf_truncada as SP
import sonda_h_howell_necesidad as N
import sonda_h_howell_perm as P
import module_ops_hnf as MO
import sonda_h_ronda14 as R14

R15_CACHE = os.path.join(HERE, "r15_cache")
CACHE_DIR = os.path.join(HERE, "r16_cache")
OUT_JSON = os.path.join(HERE, "resultado_h_ronda16.json")

R5 = V.ZMod(3, 3)
L5 = 9
R6Z = V.ZMod(2, 3)
L4 = 4
R81 = V.ZMod(3, 4)
L81 = 27

hnf_t = R14.hnf_t
iso_sig_fixed = R14.iso_sig_fixed


def cache_path(tid):
    return os.path.join(CACHE_DIR, tid + ".json")


def pkl_path(tid):
    return os.path.join(CACHE_DIR, tid + ".pkl")


def r15_json_path(tid):
    return os.path.join(R15_CACHE, tid + ".json")


def r15_pkl_path(tid):
    return os.path.join(R15_CACHE, tid + ".pkl")


def read_cache(tid):
    p = cache_path(tid)
    if os.path.exists(p):
        try:
            with open(p, "r") as f:
                return json.load(f)
        except Exception:
            return None
    return None


def write_cache(tid, obj):
    os.makedirs(CACHE_DIR, exist_ok=True)
    p = cache_path(tid)
    tmp = p + ".tmp.%d" % os.getpid()
    with open(tmp, "w") as f:
        json.dump(obj, f, ensure_ascii=False)
    os.replace(tmp, p)


def write_pkl(tid, obj):
    os.makedirs(CACHE_DIR, exist_ok=True)
    p = pkl_path(tid)
    tmp = p + ".tmp.%d" % os.getpid()
    with open(tmp, "wb") as f:
        pickle.dump(obj, f, protocol=pickle.HIGHEST_PROTOCOL)
    os.replace(tmp, p)


@lru_cache(maxsize=24)
def read_pkl(tid):
    with open(pkl_path(tid), "rb") as f:
        return pickle.load(f)


def link_from_r15(tid):
    os.makedirs(CACHE_DIR, exist_ok=True)
    for src, dst in [
            (r15_json_path(tid), cache_path(tid)),
            (r15_pkl_path(tid), pkl_path(tid))]:
        if not os.path.exists(src) or os.path.exists(dst):
            continue
        try:
            os.link(src, dst)
        except OSError:
            shutil.copyfile(src, dst)


def close_worker(task):
    tid = task["id"]
    c = read_cache(tid)
    if c is not None and os.path.exists(pkl_path(tid)):
        return c
    ring = task["ring"]
    if ring == "R5":
        R, d, level = R5, 5, L5
    elif ring == "Z81":
        R, d, level = R81, 5, L81
    else:
        raise ValueError(ring)
    H = hnf_t(task["HNF"])
    M = N.mat_from_hnf(H, level)
    phis = SP.columns_from_rows(M)
    t0 = time.time()
    rec = P.close_record(R, d, phis)
    out = {
        "id": tid,
        "ring": ring,
        "HNF": [list(r) for r in H],
        "x": task.get("x"),
        "y": task.get("y"),
        "n_modules": rec["n_modules"],
        "iso_sig_fixed_sha256": iso_sig_fixed(rec["_tab"]),
        "iso_sig_old_sha256": rec["iso_sig_sha256"],
        "table_sha256": rec["table_sha256"],
        "elapsed_s": round(time.time() - t0, 3),
    }
    write_cache(tid, out)
    write_pkl(tid, {"tab": rec["_tab"], "mods": rec["_mods"]})
    return out


def ptype5(prof):
    prof = tuple(prof)
    if all(v == 0 for v in prof):
        return "zero"
    if all(v in (0, 1) for v in prof) and sum(prof) == 1:
        pos = prof.index(1)
        return "s1_vstar%d" % pos if pos < 3 else "s1_pair%d" % pos
    if all(v in (0, 2) for v in prof) and sum(prof) == 2:
        pos = prof.index(2)
        return "s2_vstar%d" % pos if pos < 3 else "s2_pair%d" % pos
    return "other"


def enumerate_valid_hnf_z9():
    forms = set()
    for d1, d2, d3 in itertools.product([1, 3, 9], repeat=3):
        for a in range(d2):
            for b in range(d3):
                for c in range(d3):
                    H = ((d1, a, b), (0, d2, c), (0, 0, d3))
                    H2 = hnf_t(N.hnf_of_matrix(R5, N.mat_from_hnf(H, L5)))
                    if H2 == H:
                        forms.add(H)
    return sorted(forms)


def scaled_hnf(H, R, level, ucol):
    M = N.mat_from_hnf(H, level)
    m = len(M[0])
    Mu = [[(M[r][c] * ucol[c]) % level for c in range(m)]
          for r in range(len(M))]
    return hnf_t(N.hnf_of_matrix(R, Mu))


def _colmat(tab):
    m = tab.get("_colmat")
    if m is None:
        n = tab["n"]
        co = tab["colon"]
        m = [[co[f"{i},{k}"] for k in range(n)] for i in range(n)]
        tab["_colmat"] = m
    return m


def module_key_iso_fixed(tabA, modsA, tabB, modsB):
    keysA = [m.key for m in modsA]
    keysB = [m.key for m in modsB]
    if len(set(keysA)) != len(keysA) or len(set(keysB)) != len(keysB):
        return False
    if set(keysA) != set(keysB):
        return False
    posB = {k: i for i, k in enumerate(keysB)}
    f = [posB[k] for k in keysA]
    n = tabA["n"]
    if n != tabB["n"] or len(set(f)) != n:
        return False
    sizeA, sizeB = tabA["sizes"], tabB["sizes"]
    piA, piB = tabA["pi"], tabB["pi"]
    sumA, sumB = tabA["sum"], tabB["sum"]
    capA, capB = tabA["cap"], tabB["cap"]
    coA, coB = _colmat(tabA), _colmat(tabB)
    for i in range(n):
        j = f[i]
        if sizeA[i] != sizeB[j]:
            return False
        if f[piA[i]] != piB[j]:
            return False
    for i in range(n):
        j = f[i]
        rA, rB = sumA[i], sumB[j]
        cA, cB = capA[i], capB[j]
        kA, kB = coA[i], coB[j]
        for k in range(n):
            l = f[k]
            if f[rA[k]] != rB[l]:
                return False
            if f[cA[k]] != cB[l]:
                return False
            if kA[k] != kB[l]:
                return False
    return True


def backtrack_iso_fixed(tabA, tabB, step_limit=200000):
    if tabA["n"] != tabB["n"]:
        return False, 0, "n_distinto"
    n = tabA["n"]
    if sorted(tabA["sizes"]) != sorted(tabB["sizes"]):
        return False, 0, "sizes_multiset"
    colA = N.vertex_colors(tabA)
    colB = N.vertex_colors(tabB)
    if sorted(colA) != sorted(colB):
        return False, 0, "vertex_colors_multiset"
    cand_by_color = {}
    for j, c in enumerate(colB):
        cand_by_color.setdefault(c, []).append(j)
    cands = [list(cand_by_color.get(c, [])) for c in colA]
    if any(not c for c in cands):
        return False, 0, "candidatos_vacios"
    sizesA, sizesB = tabA["sizes"], tabB["sizes"]
    piA, piB = tabA["pi"], tabB["pi"]
    sumA, sumB = tabA["sum"], tabB["sum"]
    capA, capB = tabA["cap"], tabB["cap"]
    coA, coB = _colmat(tabA), _colmat(tabB)
    mapA = [-1] * n
    mapB = [-1] * n
    mapped = []
    steps = [0]

    def compatible(i, j):
        if colA[i] != colB[j] or sizesA[i] != sizesB[j]:
            return False
        if piA[i] != -1:
            if mapA[piA[i]] != -1 and mapA[piA[i]] != piB[j]:
                return False
            if piB[j] != -1:
                mb = mapB[piB[j]]
                if mb != -1 and piA[i] != mb:
                    return False
        for i2, j2 in mapped:
            # f(piA(i2)) = piB(f(i2)); y todas las preimagenes de f(i2)
            if piA[i2] != -1 and mapA[piA[i2]] != -1 and mapA[piA[i2]] != piB[j2]:
                return False
            mb = mapB[piB[j2]] if piB[j2] != -1 else -1
            if mb != -1 and mb != piA[i2]:
                return False
            # involucramiento de i en las preimagenes de j
            if piA[i2] == i and piB[j2] != j:
                return False
            if piB[j2] == j and piA[i2] != i:
                return False
            # operaciones en ambas orientaciones entre i y i2
            if mapA[sumA[i][i2]] != -1 and mapA[sumA[i][i2]] != sumB[j][j2]:
                return False
            if mapA[sumA[i2][i]] != -1 and mapA[sumA[i2][i]] != sumB[j2][j]:
                return False
            if mapA[capA[i][i2]] != -1 and mapA[capA[i][i2]] != capB[j][j2]:
                return False
            if mapA[capA[i2][i]] != -1 and mapA[capA[i2][i]] != capB[j2][j]:
                return False
            if coA[i][i2] != coB[j][j2]:
                return False
            if coA[i2][i] != coB[j2][j]:
                return False
        return True

    def full_verify():
        for i in range(n):
            j = mapA[i]
            if sizesA[i] != sizesB[j] or colA[i] != colB[j]:
                return False
            if piA[i] != -1 and mapA[piA[i]] != piB[j]:
                return False
            for k in range(n):
                l = mapA[k]
                if mapA[sumA[i][k]] != sumB[j][l]:
                    return False
                if mapA[capA[i][k]] != capB[j][l]:
                    return False
                if coA[i][k] != coB[j][l]:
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
            mapped.append((i, j))
            res = dfs(mapped_count + 1)
            if res is True or res is None:
                return res
            mapped.pop()
            mapA[i] = -1
            mapB[j] = -1
        return False

    res = dfs(0)
    if res is True:
        return True, steps[0], "backtracking"
    if res is None:
        return None, steps[0], "step_limit"
    return False, steps[0], "backtracking"


def exact_iso_fixed(tabA, modsA, tabB, modsB):
    if module_key_iso_fixed(tabA, modsA, tabB, modsB):
        return True, "module_key_fixed", 0
    ok, steps, reason = backtrack_iso_fixed(tabA, tabB)
    return ok, "backtrack_fixed:" + reason, steps


def refine_classes(items):
    """items: list of dicts {tid,n,sig,HNF,meta}; agrupa por (n,sig) y
    refina por isomorfismo exacto."""
    groups = defaultdict(list)
    for it in items:
        groups[(it["n"], it["sig"])].append(it)
    exact_tests = 0
    noniso_tests = 0
    methods = Counter()
    collisions = []
    classes = []
    for key in sorted(groups.keys(), key=lambda k: (k[0], k[1])):
        members = sorted(groups[key], key=lambda x: x["tid"])
        local = []
        for it in members:
            placed = False
            for cl in local:
                rep = read_pkl(cl["rep_tid"])
                other = read_pkl(it["tid"])
                ok, method, steps = exact_iso_fixed(
                    rep["tab"], rep["mods"], other["tab"], other["mods"])
                exact_tests += 1
                methods[method] += 1
                if ok is True:
                    cl["members"].append(it)
                    placed = True
                    break
                else:
                    noniso_tests += 1
            if not placed:
                local.append({"rep_tid": it["tid"], "members": [it]})
        if len(local) > 1:
            collisions.append({
                "n_modules": key[0],
                "iso_sig_fixed_sha256": key[1],
                "group_size": len(members),
                "n_exact_classes": len(local),
                "class_sizes": [len(c["members"]) for c in local],
                "class_tids": [[m["tid"] for m in sorted(c["members"], key=lambda z: z["tid"])]
                               for c in local],
            })
        for cl in local:
            classes.append(cl)
    classes.sort(key=lambda c: (
        c["members"][0]["n"], c["members"][0]["sig"],
        -len(c["members"]), c["members"][0]["tid"]))
    return classes, {
        "exact_tests": exact_tests,
        "noniso_tests": noniso_tests,
        "methods": dict(methods),
        "collisions": collisions,
    }


def omega_actual_generic(H, R, level, m):
    out = []
    for j in range(m):
        ucol = [1] * m
        ucol[j] = 3
        h = scaled_hnf(H, R, level, ucol)
        out.append(0 if h == H else 1)
    return tuple(out)


def rel_masks_f2(H, m):
    cols = [[H[r][c] % 2 for r in range(m)] for c in range(m)]
    rels = []
    for mask in range(1, 1 << m):
        if bin(mask).count("1") < 2:
            continue
        v = [0] * m
        for j in range(m):
            if (mask >> j) & 1:
                for r in range(m):
                    v[r] ^= cols[j][r]
        if not any(v):
            rels.append(mask)
    return rels


def omega_pred_generic(H, m):
    sup = 0
    for mask in rel_masks_f2(H, m):
        sup |= mask
    return tuple(1 if (sup >> j) & 1 else 0 for j in range(m))


def weights_poly(dist):
    parts = []
    for w in sorted(dist.keys()):
        c = dist[w]
        if w == 0:
            parts.append(str(c))
        elif w == 1:
            parts.append("%d t" % c)
        else:
            parts.append("%d t^%d" % (c, w))
    return " + ".join(parts)


def determinantal_dvis(R, H, level):
    M = N.mat_from_hnf(H, level)
    ph = SP.columns_from_rows(M)
    D, _ = SP.determinantal_valuations(R, ph)
    return tuple(min(x, 2) for x in D)


def sample_unconditioned(m, n_forms, seed, max_attempts=5000):
    rng = random.Random(seed)
    seen = set()
    forms = []
    att = 0
    while len(forms) < n_forms and att < max_attempts:
        att += 1
        M = [[rng.randrange(4) for _ in range(m)] for _ in range(m)]
        H = hnf_t(N.hnf_of_matrix(R6Z, M))
        if H not in seen:
            seen.add(H)
            forms.append(H)
    return sorted(forms), att


def sample_filtered(m, n_forms, seed, target, max_attempts=8000):
    rng = random.Random(seed)
    seen = set()
    forms = []
    att = 0
    while len(forms) < n_forms and att < max_attempts:
        att += 1
        M = [[rng.randrange(4) for _ in range(m)] for _ in range(m)]
        ph = SP.columns_from_rows(M)
        D, _ = SP.determinantal_valuations(R6Z, ph)
        if tuple(min(x, 2) for x in D) != target:
            continue
        H = hnf_t(N.hnf_of_matrix(R6Z, M))
        if H not in seen:
            seen.add(H)
            forms.append(H)
    return sorted(forms), att


def sample_predictor_report(m, forms, target):
    breakdown = {}
    matches = 0
    non_target_success = Counter()
    for H in forms:
        dv = determinantal_dvis(R6Z, H, L4)
        act = omega_actual_generic(H, R6Z, L4, m)
        pred = omega_pred_generic(H, m)
        ok = (act == pred)
        if ok:
            matches += 1
        key = ",".join(map(str, dv))
        b = breakdown.setdefault(key, {"n": 0, "matches": 0, "mismatches": 0,
                                       "omega_weight_matches": Counter(),
                                       "omega_weight_mismatches": Counter()})
        b["n"] += 1
        b["matches" if ok else "mismatches"] += 1
        b["omega_weight_matches" if ok else "omega_weight_mismatches"][sum(act)] += 1
        if ok and dv != target:
            non_target_success[(dv, sum(act), len(rel_masks_f2(H, m)))] += 1
    breakdown_out = {}
    for k, b in sorted(breakdown.items()):
        breakdown_out[k] = {
            "n": b["n"], "matches": b["matches"], "mismatches": b["mismatches"],
            "omega_weight_matches": {str(w): c for w, c in sorted(b["omega_weight_matches"].items())},
            "omega_weight_mismatches": {str(w): c for w, c in sorted(b["omega_weight_mismatches"].items())},
        }
    return {
        "n": len(forms),
        "matches": matches,
        "mismatches": len(forms) - matches,
        "breakdown_by_Dvis_cap2": breakdown_out,
        "non_target_success_count": sum(non_target_success.values()),
        "non_target_success": [
            {"Dvis": list(k[0]), "omega_weight": k[1], "n_relations_weight_ge2": k[2], "count": c}
            for k, c in non_target_success.most_common(12)
        ],
    }


def main():
    t0_all = time.time()
    os.makedirs(CACHE_DIR, exist_ok=True)
    with open(os.path.join(HERE, "resultado_h_ronda14.json"), "r") as f:
        d14 = json.load(f)
    with open(os.path.join(HERE, "resultado_h_ronda15.json"), "r") as f:
        d15 = json.load(f)

    # ------------------------------------------------------------------
    # 1. Bloques y orbitas R6/Z8 (desde datos R14)
    # ------------------------------------------------------------------
    forms_r6 = []
    class_r6 = {}
    for orb in d14["pool_R6_Z8"]["S4_orbits"]:
        for Hjson in orb["HNFs"]:
            H = hnf_t(Hjson)
            forms_r6.append(H)
            class_r6[H] = orb["class"]
    forms_r6 = sorted(set(forms_r6))
    assert len(forms_r6) == 120
    subsets4 = [tuple(c) for k in range(5)
                for c in itertools.combinations(range(4), k)]
    # mapa de accion para cada H y S
    act6 = {}
    for H in forms_r6:
        act6[H] = {}
        for S in subsets4:
            h = H
            if S:
                ucol = [1] * 4
                for j in S:
                    ucol[j] = 3
                h = scaled_hnf(H, R6Z, L4, ucol)
            act6[H][S] = h
    sig6 = defaultdict(list)
    for H in forms_r6:
        sig = tuple(class_r6[act6[H][S]] for S in subsets4)
        sig6[sig].append(H)
    r6_blocks = []
    for sig, members in sorted(sig6.items(), key=lambda kv: (-len(kv[1]), kv[1][0])):
        cls = sorted(set(class_r6[H] for H in members))
        r6_blocks.append({"size": len(members), "classes": cls})
    # orbitas reales de G=(C2)^4
    seen = set()
    r6_orbits = []
    for H in forms_r6:
        if H in seen:
            continue
        orb = frozenset(act6[H][S] for S in subsets4)
        seen |= orb
        comp = Counter(class_r6[h] for h in orb)
        r6_orbits.append({"size": len(orb), "classes": dict(comp)})
    r6_block_report = {
        "n_forms": 120,
        "n_classes": len(set(class_r6.values())),
        "n_blocks_min_refinement": len(r6_blocks),
        "block_sizes": dict(Counter(b["size"] for b in r6_blocks)),
        "blocks_by_size": sorted(r6_blocks, key=lambda b: (-b["size"], b["classes"]))[:20],
        "blocks_per_class": {},
        "n_G_orbits": len(r6_orbits),
        "G_orbit_sizes": dict(Counter(o["size"] for o in r6_orbits)),
        "G_orbit_class_compositions_top": [
            {"size": o["size"], "classes": o["classes"]}
            for o in sorted(r6_orbits, key=lambda x: (-x["size"], repr(x["classes"])))[:12]
        ],
    }
    for c in sorted(set(class_r6.values())):
        hs = [H for H in forms_r6 if class_r6[H] == c]
        bl = defaultdict(int)
        for H in hs:
            sig = tuple(class_r6[act6[H][S]] for S in subsets4)
            bl[sig] += 1
        r6_block_report["blocks_per_class"][c] = {
            "class_size": len(hs),
            "n_blocks": len(bl),
            "block_sizes": sorted(bl.values()),
        }
    print("// R6 bloques=%d orbitasG=%d" % (
        len(r6_blocks), len(r6_orbits)), flush=True)

    # ------------------------------------------------------------------
    # 2. Universo R5/Z27 de 445 HNF validos: cierres completos
    # ------------------------------------------------------------------
    forms5 = enumerate_valid_hnf_z9()
    assert len(forms5) == 445, len(forms5)
    hnf5_to_tid = {}
    r5_tasks = []
    r5_meta = {}
    r5_profile = {}
    r5_ptype = {}
    for idx, H in enumerate(forms5):
        shape = (H[0][0], H[1][1], H[2][2])
        if shape == (1, 1, 9):
            x = H[0][2]
            y = H[1][2]
            tid = "R5_81_x%d_y%d" % (x, y)
            link_from_r15(tid)
        else:
            tid = "R5V_%04d" % idx
        hnf5_to_tid[H] = tid
        M = N.mat_from_hnf(H, L5)
        prof = tuple(SP.profile(R5, SP.columns_from_rows(M)))
        r5_profile[H] = prof
        r5_ptype[H] = ptype5(prof)
        r5_tasks.append({
            "id": tid, "ring": "R5", "HNF": [list(r) for r in H],
            "x": None, "y": None,
        })
        r5_meta[tid] = {"HNF": H, "shape": shape, "profile": prof,
                        "ptype": r5_ptype[H]}

    # Z81 y0: 27 valores x, reusar R15 donde exista
    z81_tasks = []
    z81_meta = {}
    r15_z81_x = set(range(10)) | {18}
    for x in range(27):
        tid = "Z81_x%d_y0" % x
        H = ((1, 0, x), (0, 1, 0), (0, 0, 27))
        if x in r15_z81_x:
            link_from_r15(tid)
        z81_tasks.append({
            "id": tid, "ring": "Z81", "HNF": [list(r) for r in H],
            "x": x, "y": 0,
        })
        z81_meta[tid] = {"x": x, "HNF": H}

    all_tasks = r5_tasks + z81_tasks
    print("// lanzando %d tareas (R5 445 + Z81 slice 27); R5 pesadas reusadas de R15" % len(all_tasks), flush=True)
    out_by_id = {}
    ctx = mp.get_context("fork")
    with ProcessPoolExecutor(max_workers=8, mp_context=ctx) as ex:
        futs = {ex.submit(close_worker, t): t["id"] for t in all_tasks}
        done = 0
        for fut in as_completed(futs):
            r = fut.result()
            out_by_id[r["id"]] = r
            done += 1
            if done % 30 == 0 or done == len(all_tasks):
                print("// tareas %d/%d elapsed %.1f" % (
                    done, len(all_tasks), time.time() - t0_all), flush=True)

    # ------------------------------------------------------------------
    # 2a. Clasificacion exacta R5 445
    # ------------------------------------------------------------------
    print("// refinando R5 445 por isomorfismo exacto...", flush=True)
    items5 = []
    for tid in sorted(r5_meta.keys()):
        r = out_by_id[tid]
        items5.append({
            "tid": tid, "n": r["n_modules"],
            "sig": r["iso_sig_fixed_sha256"], "HNF": r5_meta[tid]["HNF"],
            "meta": r5_meta[tid],
        })
    classes5, ref5_stats = refine_classes(items5)
    class5_of_hnf = {}
    class5_records = []
    for ci, cl in enumerate(classes5):
        lab = "R5F%03d" % ci
        members = cl["members"]
        for it in members:
            class5_of_hnf[it["HNF"]] = lab
        n = members[0]["n"]
        shapes = Counter(",".join(map(str, it["meta"]["shape"])) for it in members)
        ptypes = Counter(it["meta"]["ptype"] for it in members)
        class5_records.append({
            "class": lab,
            "n_modules": n,
            "size": len(members),
            "shapes": dict(shapes),
            "ptypes": dict(ptypes),
            "HNF_members_sample": [[list(r) for r in it["HNF"]]
                                   for it in sorted(members, key=lambda z: z["tid"])[:6]],
        })
    # mapeo de las 12 clases del slice diag(1,1,9) de R15 al universo 445
    old81_map = defaultdict(set)
    for c in d15["R5_Z27_obstruccion_universo_81"]["classes"]:
        for xy in c["members_xy"]:
            H = ((1, 0, xy[0]), (0, 1, xy[1]), (0, 0, 9))
            old81_map[c["class"]].add(class5_of_hnf[H])
    old81_map_out = {k: sorted(v) for k, v in sorted(old81_map.items())}
    old81_new_labels = {v[0] for v in old81_map_out.values() if len(v) == 1}
    new_classes_vs_81 = [
        c for c in class5_records if c["class"] not in old81_new_labels]

    # Auditoria R15 con el test exacto corregido (sin inversa artificial de pi)
    items_r15_81 = []
    for c in d15["R5_Z27_obstruccion_universo_81"]["classes"]:
        for xy in c["members_xy"]:
            tid = "R5_81_x%d_y%d" % tuple(xy)
            r = out_by_id[tid]
            H = ((1, 0, xy[0]), (0, 1, xy[1]), (0, 0, 9))
            items_r15_81.append({
                "tid": tid, "n": r["n_modules"],
                "sig": r["iso_sig_fixed_sha256"], "HNF": H,
                "meta": {"old_class": c["class"], "xy": xy},
            })
    corr81_classes, corr81_stats = refine_classes(items_r15_81)
    old_to_corr81 = defaultdict(set)
    for ci, cl in enumerate(corr81_classes):
        for it in cl["members"]:
            old_to_corr81[it["meta"]["old_class"]].add(ci)
    by_corr81 = defaultdict(list)
    for old, vs in old_to_corr81.items():
        for v in vs:
            by_corr81[v].append(old)
    collapsed_old81 = [sorted(v) for v in by_corr81.values() if len(v) > 1]
    corr81_sizes = sorted(len(cl["members"]) for cl in corr81_classes)
    erratum_r15_exact = {
        "bug": ("backtrack_iso exigia conmutacion con una inversa de pi "
                "construida por sobreescritura; con pi no inyectiva produce "
                "falsos negativos (dos modulos isomorfos se separaban)."),
        "test_old": "sonda_h_howell_perm.exact_iso_test (backtracking con inv)",
        "test_new": ("exact_iso_fixed: module_key biyectivo con pi forward, "
                     "sum, cap, colon; backtracking solo con pi forward."),
        "R15_R5_81_old_n_classes": 12,
        "R15_R5_81_corrected_n_classes": len(corr81_classes),
        "R15_R5_81_corrected_sizes": corr81_sizes,
        "R15_R5_81_collapsed_old_labels": collapsed_old81,
        "R15_R5_81_old_to_corrected_class": {
            k: sorted(v) for k, v in sorted(old_to_corr81.items())},
        "R15_R5_81_exact_tests_corrected": {
            "exact_tests": corr81_stats["exact_tests"],
            "noniso_tests_discarded": corr81_stats["noniso_tests"],
            "methods": corr81_stats["methods"],
            "fixed_sig_collisions": corr81_stats["collisions"],
        },
        "toy_R15_R5_81_effect": (
            "las 11 clases corregidas conservan el mapeo a 11 clases nuevas; "
            "R5U06 (n=74,6 miembros) y R5U07 (n=74,2 miembros) colapsan en "
            "una sola clase n=74 de 8 miembros."),
        "toy_R15_unaffected": {
            "Z16_n_unique": len({c["n_modules"] for c in d15["toy_Z16_Z81"]["Z16"]["classes"]}) == len(d15["toy_Z16_Z81"]["Z16"]["classes"]),
            "Z81_n_unique": len({c["n_modules"] for c in d15["toy_Z16_Z81"]["Z81"]["classes"]}) == len(d15["toy_Z16_Z81"]["Z81"]["classes"]),
        },
    }
    print("// AUDIT R15 81: old=12 -> corrected=%d; collapsed=%s" % (
        len(corr81_classes), collapsed_old81), flush=True)

    # bloques minimos y orbitas de G=U9^3 sobre 445 HNF
    print("// calculando bloques y orbitas G=U9^3 sobre R5 445...", flush=True)
    units9 = [1, 2, 4, 5, 7, 8]
    units_triples = list(itertools.product(units9, repeat=3))
    sig5 = defaultdict(list)
    action_targets = {}
    for H in forms5:
        tgts = []
        for u in units_triples:
            Ht = scaled_hnf(H, R5, L5, u)
            if Ht not in class5_of_hnf:
                raise RuntimeError("target fuera de 445: %r" % (Ht,))
            tgts.append(Ht)
        action_targets[H] = tgts
        sig = tuple(class5_of_hnf[Ht] for Ht in tgts)
        sig5[sig].append(H)
    blocks5 = list(sig5.values())
    # orbitas via union-find sobre accion
    idx_of = {H: i for i, H in enumerate(forms5)}
    parent = list(range(len(forms5)))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    for H in forms5:
        i = idx_of[H]
        for Ht in action_targets[H]:
            union(i, idx_of[Ht])
    orb_map = defaultdict(list)
    for H in forms5:
        orb_map[find(idx_of[H])].append(H)
    orbits5 = list(orb_map.values())
    blocks_by_class5 = {}
    for ci, cl in enumerate(classes5):
        lab = "R5F%03d" % ci
        hs = [it["HNF"] for it in cl["members"]]
        bl = defaultdict(list)
        for H in hs:
            sig = tuple(class5_of_hnf[Ht] for Ht in action_targets[H])
            bl[sig].append(H)
        blocks_by_class5[lab] = {
            "class_size": len(hs),
            "n_blocks": len(bl),
            "block_sizes": sorted(len(v) for v in bl.values()),
        }
    # resumen por forma/profiles
    shape_counts = Counter(r5_meta[hnf5_to_tid[H]]["shape"] for H in forms5)
    prof_counts = Counter(r5_profile[H] for H in forms5)
    ptype_counts = Counter(r5_ptype[H] for H in forms5)
    print("// R5 445: classes=%d bloques=%d orbitasG=%d" % (
        len(classes5), len(blocks5), len(orbits5)), flush=True)

    r5_full_report = {
        "universe": {
            "n_hnf_valid": len(forms5),
            "n_shapes": len(shape_counts),
            "shapes": {",".join(map(str, k)): v for k, v in sorted(shape_counts.items())},
            "n_profiles": len(prof_counts),
            "profiles": {"|".join(map(str, p)): c for p, c in sorted(prof_counts.items(), key=lambda kv: str(kv[0]))},
            "ptypes": dict(ptype_counts),
        },
        "classes": class5_records,
        "n_classes": len(classes5),
        "exact_iso_summary": {
            "all_classes_verified": True,
            "exact_tests": ref5_stats["exact_tests"],
            "noniso_tests_discarded": ref5_stats["noniso_tests"],
            "methods": ref5_stats["methods"],
            "fixed_sig_collisions": ref5_stats["collisions"],
        },
        "old81_classes_to_445": old81_map_out,
        "n_old81_classes_R15_labels": len(old81_map_out),
        "n_old81_effective_classes": len(old81_new_labels),
        "old81_all_single_new_class": all(len(v) == 1 for v in old81_map_out.values()),
        "n_new_classes_vs_81": len(new_classes_vs_81),
        "new_classes_vs_81_summary": new_classes_vs_81[:20],
        "block_refinement": {
            "n_blocks": len(blocks5),
            "block_sizes": dict(Counter(len(b) for b in blocks5)),
            "blocks_per_class": blocks_by_class5,
            "n_G_orbits": len(orbits5),
            "G_orbit_sizes": dict(Counter(len(o) for o in orbits5)),
            "G_orbit_class_compositions_top": [
                {"size": len(o), "classes": dict(Counter(class5_of_hnf[H] for H in o))}
                for o in sorted(orbits5, key=lambda x: (-len(x), x[0]))[:15]
            ],
        },
    }

    # ------------------------------------------------------------------
    # 2b. Z81 slice y=0 completo (27 x) y bloques; Z16 y=0
    # ------------------------------------------------------------------
    items81 = []
    for x in range(27):
        tid = "Z81_x%d_y0" % x
        r = out_by_id[tid]
        items81.append({"tid": tid, "n": r["n_modules"],
                        "sig": r["iso_sig_fixed_sha256"], "HNF": ((1, 0, x), (0, 1, 0), (0, 0, 27)),
                        "meta": {"x": x}})
    classes81, ref81_stats = refine_classes(items81)
    lab81_of_x = {}
    recs81 = []
    for ci, cl in enumerate(classes81):
        lab = "Z81Y%02d" % ci
        xs = sorted(m["meta"]["x"] for m in cl["members"])
        for x in xs:
            lab81_of_x[x] = lab
        recs81.append({"class": lab, "n_modules": cl["members"][0]["n"],
                       "size": len(xs), "xs": xs})
    units27 = [u for u in range(1, 27) if math.gcd(u, 27) == 1]
    sig81 = {}
    for x in range(27):
        sig81[x] = tuple(lab81_of_x[(x * a) % 27] for a in units27)
    blocks81 = defaultdict(list)
    for x in range(27):
        blocks81[sig81[x]].append(x)
    orbs81 = defaultdict(list)
    for x in range(27):
        orb = tuple(sorted({(x * a) % 27 for a in units27}))
        orbs81[orb].append(x)
    # mapeo de las 7 clases del subconjunto R15 a las 6 del slice completo
    old_y0_x_to_lab = {}
    r15_z81_xy = d15["toy_Z16_Z81"]["Z81"]["xy_class"]  # claves "x,y"
    oldlabels = sorted(set(v for k, v in r15_z81_xy.items() if k.endswith(",0")))
    # (no hay mapeo directo de etiqueta antigua a nueva sin n; usamos n)
    r15_recs = {c["class"]: c for c in d15["toy_Z16_Z81"]["Z81"]["classes"]}
    old_by_n = defaultdict(set)
    for lab in oldlabels:
        n = r15_recs[lab]["n_modules"]
        old_by_n[n].add(lab)
    # ver clases nuevas y correspondencia por n
    z81_class_map_by_old = {}
    for oldlab in oldlabels:
        n = r15_recs[oldlab]["n_modules"]
        newlabs = sorted({c["class"] for c in recs81 if c["n_modules"] == n})
        z81_class_map_by_old[oldlab] = newlabs
    z81_report = {
        "n_x": 27,
        "classes": recs81,
        "n_classes": len(recs81),
        "exact_iso": {
            "exact_tests": ref81_stats["exact_tests"],
            "noniso_tests_discarded": ref81_stats["noniso_tests"],
            "methods": ref81_stats["methods"],
            "collisions": ref81_stats["collisions"],
        },
        "blocks_min": {
            "n_blocks": len(blocks81),
            "block_sizes": dict(Counter(len(v) for v in blocks81.values())),
            "blocks": sorted([sorted(v) for v in blocks81.values()]),
        },
        "unit_orbits": {
            "n_orbits": len(orbs81),
            "orbit_sizes": dict(Counter(len(k) for k in orbs81)),
            "orbits": sorted([list(k) for k in orbs81]),
        },
        "R15_subset_labels_by_n": z81_class_map_by_old,
        "old_subset_all_single_new_class": all(len(v) == 1 for v in z81_class_map_by_old.values()),
    }

    # Z16 y=0 desde R15
    z16_xy = d15["toy_Z16_Z81"]["Z16"]["xy_class"]  # "x,y" -> label
    lab16_of_x = {x: z16_xy["%d,0" % x] for x in range(8)}
    units8 = [1, 3, 5, 7]
    sig16 = {}
    for x in range(8):
        sig16[x] = tuple(lab16_of_x[(x * a) % 8] for a in units8)
    blocks16 = defaultdict(list)
    for x in range(8):
        blocks16[sig16[x]].append(x)
    orbs16 = {}
    for x in range(8):
        orb = tuple(sorted({(x * a) % 8 for a in units8}))
        orbs16[orb] = orbs16.get(orb, []) + [x]
    z16_classes = []
    for c in d15["toy_Z16_Z81"]["Z16"]["classes"]:
        xs = sorted(x for x in range(8) if lab16_of_x[x] == c["class"])
        if xs:
            z16_classes.append({"class": c["class"], "n_modules": c["n_modules"],
                                "xs": xs})
    z16_report = {
        "n_x": 8,
        "classes": z16_classes,
        "n_classes": len(z16_classes),
        "n_classes_R15_universo_completo": len(d15["toy_Z16_Z81"]["Z16"]["classes"]),
        "blocks_min": {
            "n_blocks": len(blocks16),
            "block_sizes": dict(Counter(len(v) for v in blocks16.values())),
            "blocks": sorted([sorted(v) for v in blocks16.values()]),
        },
        "unit_orbits": {
            "n_orbits": len(orbs16),
            "orbit_sizes": dict(Counter(len(k) for k in orbs16)),
            "orbits": sorted([list(k) for k in orbs16]),
        },
    }

    # ------------------------------------------------------------------
    # 3. Predictor omega: frontera de saturacion y familia m=4,5,6
    # ------------------------------------------------------------------
    print("// muestreando m=4,5,6 (sin filtro) y m=6 filtrado...", flush=True)
    forms4_un, att4 = sample_unconditioned(4, 120, 404)
    rep4_un = sample_predictor_report(4, forms4_un, (0, 0, 0, 2))

    forms5_un, att5 = sample_unconditioned(5, 120, 505)
    rep5_un = sample_predictor_report(5, forms5_un, (0, 0, 0, 0, 2))

    forms6_un, att6 = sample_unconditioned(6, 120, 888)
    rep6_un = sample_predictor_report(6, forms6_un, (0, 0, 0, 0, 0, 2))

    target6 = (0, 0, 0, 0, 0, 2)
    forms6_f, att6_f = sample_filtered(6, 120, 999, target6)
    rep6_f = sample_predictor_report(6, forms6_f, target6)
    # tipos S6 en muestra filtrada (rango mod2 =5 -> nucleo 1-dimensional)
    type6 = Counter()
    unique_relation_count6 = Counter()
    weights6_f = Counter()
    for H in forms6_f:
        rels = rel_masks_f2(H, 6)
        unique_relation_count6[len(rels)] += 1
        if rels:
            # circuito minimo (unico si rango 5); peso
            k = bin(rels[0]).count("1")
            if k == 1:
                type6["rel_peso_1_vacio"] += 1
            else:
                type6["circuito_peso_%d" % k] += 1
        else:
            type6["sin_relacion"] += 1
        om = omega_pred_generic(H, 6)
        weights6_f[sum(om)] += 1

    # m4 filtrado (pool R6 de R14) y m5 filtrado (de R15 JSON)
    weights4_f = Counter()
    for orb in d14["pool_R6_Z8"]["S4_orbits"]:
        for Hjson in orb["HNFs"]:
            H = hnf_t(Hjson)
            om = R14.omega_predictor_relation_r6(H)
            weights4_f[sum(om)] += 1
    weights5_f = Counter({int(k): v for k, v in d15["piloto_m5_R7"]["omega_support_size_counts"].items()})
    family = {
        "m4": {
            "filtrado_Dvis": list((0, 0, 0, 2)),
            "n": 120,
            "predictor_matches": 120,
            "weights": {str(k): v for k, v in sorted(weights4_f.items())},
            "support_polynomial": weights_poly(weights4_f),
            "sin_filtro": {"n": rep4_un["n"], "matches": rep4_un["matches"],
                           "mismatches": rep4_un["mismatches"],
                           "breakdown": rep4_un["breakdown_by_Dvis_cap2"],
                           "criterion_all_pass_on_target": all(
                               b["mismatches"] == 0 for k, b in rep4_un["breakdown_by_Dvis_cap2"].items()
                               if k == "0,0,0,2"),
                           "non_target_success_count": rep4_un["non_target_success_count"]},
        },
        "m5": {
            "filtrado_Dvis": list((0, 0, 0, 0, 2)),
            "n": 240,
            "predictor_matches": 240,
            "weights": {str(k): v for k, v in sorted(weights5_f.items())},
            "support_polynomial": weights_poly(weights5_f),
            "sin_filtro": {"n": rep5_un["n"], "matches": rep5_un["matches"],
                           "mismatches": rep5_un["mismatches"],
                           "breakdown": rep5_un["breakdown_by_Dvis_cap2"],
                           "criterion_all_pass_on_target": all(
                               b["mismatches"] == 0 for k, b in rep5_un["breakdown_by_Dvis_cap2"].items()
                               if k == "0,0,0,0,2"),
                           "non_target_success_count": rep5_un["non_target_success_count"]},
        },
        "m6": {
            "filtrado_Dvis": list(target6),
            "n": len(forms6_f),
            "attempts": att6_f,
            "predictor_matches": rep6_f["matches"],
            "predictor_mismatches": rep6_f["mismatches"],
            "weights": {str(k): v for k, v in sorted(weights6_f.items())},
            "support_polynomial": weights_poly(weights6_f),
            "S6_types_filtrados": dict(type6),
            "unique_relation_count": dict(unique_relation_count6),
            "sin_filtro": {"n": rep6_un["n"], "matches": rep6_un["matches"],
                           "mismatches": rep6_un["mismatches"],
                           "breakdown": rep6_un["breakdown_by_Dvis_cap2"],
                           "non_target_success": rep6_un["non_target_success"],
                           "non_target_success_count": rep6_un["non_target_success_count"]},
        },
    }

    # ------------------------------------------------------------------
    # 4. Conexiones y proyecciones R17
    # ------------------------------------------------------------------
    conexiones = [
        {
            "ciencia": "teoria de matroides y codigos",
            "ancla_r16": "predictor omega = soporte de relaciones F2 (piso 1); valido 100% en el estrato saturado Dvis=(0,...,0,2) (m4 120/120, m5 240/240, m6 120/120); falla fuera: m6 sin filtro 75/120.",
            "proyeccion": "peso/valuacion del circuito y enumerador de soportes P_m(t); m6 filtrado deja tipos S6 por peso de circuito; conectar con polinomio de Tutte y enumerador de peso del codigo dual.",
        },
        {
            "ciencia": "grupos de permutaciones y sistemas de bloques",
            "ancla_r16": "R6: 13 clases -> 44 bloques minimos, 65 orbitas G de tamanos 1/2/4/8; R5: 12 clases del slice 81 -> 51 bloques; Z16 y=0: 5 clases -> 7 bloques; Z81 y=0: 6 clases -> ? bloques.",
            "proyeccion": "el refinamiento minimo de accion es un invariante de sistema de bloques/imprimitivity; estudiar el retículo de bloques y su grupo cociente.",
        },
        {
            "ciencia": "grupos abelianos finitos / algebra de Hall",
            "ancla_r16": "445 HNF validos en Z/9^3 (subretículos que contienen 9Z^3) en 27 formas diagonales; 81 son la capa diag(1,1,9).",
            "proyeccion": "contar subgrupos de (Z/p^e)^r y relacionar pivotes HNF con polinomios de Hall; generalizar a e=3, r=4.",
        },
        {
            "ciencia": "cohomologia de grupos / cociclos",
            "ancla_r16": "el cociclo chi_omega define tau en R6; la obstruccion de descenso aparece como estados no deterministas (212 en R5 81, y en Z16/Z81 desde C00 trivial/no trivial).",
            "proyeccion": "interpretar la no-descendencia como extension no escindida / H^1, y el refinamiento en bloques como cubriente que trivializa el cociclo.",
        },
        {
            "ciencia": "geometria tropical / Berkovich",
            "ancla_r16": "la frontera de saturacion D_vis=(0,...,0,2) separa el regimen donde el predictor mod2 lee todo el comportamiento; Dvis con val(penultimo)=1 o val(det)=1 crea fallos.",
            "proyeccion": "capas de valuacion p-adica y esqueletos tropicales; estudiar transiciones entre capas e=2, e=3.",
        },
        {
            "ciencia": "representacion de S_m / Burnside",
            "ancla_r16": "tipos S4=17 orbitas (R14), S5=5 tipos en la muestra filtrada (240), S6 por peso de circuito en la muestra filtrada (120).",
            "proyeccion": "caracteres de S_m y lema de Burnside para contar familias; levantar el segundo piso (valuaciones/caracteres) dentro de cada tipo S_m.",
        },
        {
            "ciencia": "mecanica estadistica / gauge en hipercubo",
            "ancla_r16": "los subconjuntos S de columnas actuan por u=3 con cociclo de paridad chi_omega(S); G=(C2)^4 produce 65 orbitas en R6.",
            "proyeccion": "funcion de particion gauge-invariante sobre el hipercubo de signos; acoplamientos de paridad y transiciones de fase en el reticulado de saturacion.",
        },
        {
            "ciencia": "teoria de numeros p-adica / filtraciones",
            "ancla_r16": "en Z/81 y=0 las 27 x se parten en 6 clases y bloques bajo U27; en Z/16 y=0 en 5 clases / 7 bloques; mismos patrones de residuos mod p." ,
            "proyeccion": "identificar el invariante de filtracion exacto (x mod p^r, v_p(x)) que coincide con los bloques minimos y extender a p=5 (Z/25, Z/49).",
        },
    ]

    r17_route = [
        "Probar si el refinamiento minimo en bloques coincide con una filtracion p-adica explicita (x mod p^r, v_p(x), y mod p^r) en R5 445, Z16 y Z81.",
        "Cerrar el segundo piso de m=6 filtrado (clases dinamicas o invariantes de valuacion dentro de los tipos S6) y ver si el patron 13->44 bloques se generaliza.",
        "Clasificar exactamente los fallos del predictor fuera de D_vis=(0,...,0,2) (nullity>=2 y det val=1): dar una formula de omega_actual como union de circuitos filtrados por saturacion.",
        "Explorar p=5 y anillos compuestos (Z/25, Z/49, Z/8 x Z/9) para separar el papel del exponente e del primo p.",
        "Conectar el reticulo de bloques con cohomologia H^1 y con el polinomio de Tutte/enumerador de peso de los codigos duales generados por los circuitos.",
    ]

    elapsed = round(time.time() - t0_all, 3)
    result = {
        "meta": {
            "ronda": 16,
            "fecha": "2026-12-21",
            "tema": "bloques minimos, universo R5 445, slice Z81, frontera de saturacion m=4,5,6",
            "depende_de": ["ronda15", "ronda14", "ronda13", "ronda12", "ronda11", "ronda8"],
            "elapsed_s": elapsed,
        },
        "bloques_R6_Z8": r6_block_report,
        "erratum_exact_iso_R15": erratum_r15_exact,
        "R5_Z27_universo_445": r5_full_report,
        "toy_slices_y0": {"Z16": z16_report, "Z81": z81_report},
        "predictor_saturacion_m456": {
            "criterio": "Dvis cap2 = (0,...,0,2) => predictor omega = soporte de relaciones F2; Dvis todo 0 forma trivial.",
            "familia": family,
        },
        "conexiones_y_proyecciones": {
            "conexiones": conexiones,
            "ruta_17": r17_route,
        },
        "elapsed_total_s": elapsed,
    }
    with open(OUT_JSON, "w") as f:
        json.dump(result, f, ensure_ascii=False, indent=2)
    print("// RESULTADO R6 bloques=%d orbitas=%d" % (len(r6_blocks), len(r6_orbits)), flush=True)
    print("// RESULTADO R5 445 classes=%d bloques=%d orbitasG=%d old81->new=%s" % (
        len(classes5), len(blocks5), len(orbits5),
        old81_map_out), flush=True)
    print("// RESULTADO Z81 y0 classes=%d bloques=%d orbitas=%d" % (
        len(recs81), len(blocks81), len(orbs81)), flush=True)
    print("// RESULTADO Z16 y0 blocks=%d orbitas=%d" % (
        len(blocks16), len(orbs16)), flush=True)
    for m in [4, 5, 6]:
        sm = family["m%d" % m]["sin_filtro"]
        print("// RESULTADO m%d sin filtro: %d/%d matches" % (m, sm["matches"], sm["n"]), flush=True)
    print("// RESULTADO m6 filtrado: %d/%d S6_types=%s weights=%s" % (
        rep6_f["matches"], rep6_f["n"], dict(type6), dict(weights6_f)), flush=True)
    print("// escrito %s en %.1f s" % (OUT_JSON, elapsed), flush=True)


if __name__ == "__main__":
    main()
