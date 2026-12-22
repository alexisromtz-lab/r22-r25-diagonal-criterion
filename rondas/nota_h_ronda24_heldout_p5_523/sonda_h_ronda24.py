#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Ronda 24: held-out preregistrado (5,2,3), clases R16 y frontera 2-primaria.

Mide sobre (p=5,K=2,m=3), anillo Z/125, level q=25:
  1. Universo de 2607 HNF validas y estrato saturado D_vis=(0,0,2) de 775.
  2. Clases exactas R16 para p=5: (n_modules, iso_sig_fixed) refinado por
     isomorfismo exacto (module_key_fixed / backtrack_fixed de R16).
  3. Bloques minimos R16 por firma de clases sobre el cociente proyectivo
     P(U_25^3) de 400 reps (equivale a las 20^3=8000 triplas porque
     Delta(U_25) actua trivialmente sobre las 2607 formas).
  4. Tres grupos preregistrados en R23: P(S_{p'}^3) (mansa pura),
     P(S_p^3) (Bockstein puro) y P(U_25^3) completo.
  5. Censo exhaustivo de los 15 x 8 = 120 subgrupos de
     P(U_25^3) = C4^2 x C5^2 y prueba de H_FRONTERA_2PRIMARIA:
     dependencia de rect/wc respecto de la proyeccion 2-primaria H2.
"""
from __future__ import annotations

import os
import sys

if __name__ == "__main__" and os.environ.get("PYTHONHASHSEED") != "0":
    _env = dict(os.environ)
    _env["PYTHONHASHSEED"] = "0"
    os.execve(sys.executable,
              [sys.executable, "-B", os.path.abspath(__file__)] + sys.argv[1:],
              _env)

import itertools
import json
import math
import multiprocessing as mp
import struct
import time
from array import array
from collections import Counter, defaultdict, deque
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
LIB = os.path.join(HERE, "lib")
if LIB not in sys.path:
    sys.path.insert(0, LIB)

import verificador_h_unif as V
import sonda_h_snf_truncada as SP
import sonda_h_howell_necesidad as N
import sonda_h_howell_perm as HP
import sonda_h_ronda14 as R14
import sonda_h_ronda16 as R16

OUT_JSON = os.path.join(HERE, "resultado_h_ronda24.json")
P, K, M, Q = 5, 2, 3, 25
LEVEL = 25
RING = V.ZMod(5, 3)
U25 = tuple(sorted(a for a in range(1, 25) if math.gcd(a, 25) == 1))
UNIT_INV = {a: pow(a, -1, 25) for a in U25}
FORMS = []
FORM_INDEX = {}
ACTIONS = {}


def egcd(a, b):
    old_r, r = a, b
    old_s, s = 1, 0
    old_t, t = 0, 1
    while r != 0:
        q = old_r // r
        old_r, r = r, old_r - q * r
        old_s, s = s, old_s - q * s
        old_t, t = t, old_t - q * t
    if old_r < 0:
        old_r, old_s, old_t = -old_r, -old_s, -old_t
    return old_r, old_s, old_t


def row_hnf(rows, d):
    Mx = [[int(x) for x in r] for r in rows if any(x != 0 for x in r)]
    m = len(Mx)
    r = 0
    for j in range(d):
        if r >= m:
            break
        i = r
        while i < m and Mx[i][j] == 0:
            i += 1
        if i == m:
            continue
        Mx[r], Mx[i] = Mx[i], Mx[r]
        for i in range(r + 1, m):
            if Mx[i][j] == 0:
                continue
            a, b = Mx[r][j], Mx[i][j]
            g, s, t = egcd(a, b)
            oldr, oldi = Mx[r], Mx[i]
            Mx[r] = [s * oldr[k] + t * oldi[k] for k in range(d)]
            Mx[i] = [(-b // g) * oldr[k] + (a // g) * oldi[k] for k in range(d)]
        if Mx[r][j] < 0:
            Mx[r] = [-x for x in Mx[r]]
        pv = Mx[r][j]
        for i in range(r):
            if Mx[i][j] != 0:
                q = Mx[i][j] // pv
                if q != 0:
                    Mx[i] = [Mx[i][k] - q * Mx[r][k] for k in range(d)]
        r += 1
    out = [row for row in Mx if any(x != 0 for x in row)]
    if len(out) != d:
        raise ValueError("row_hnf: rango insuficiente %d != %d" % (len(out), d))
    return tuple(tuple(row) for row in out)


def canonical_hnf(H, q=Q):
    d = len(H)
    rows = [[int(x) % q for x in r] for r in H]
    I = [[q if i == j else 0 for j in range(d)] for i in range(d)]
    return row_hnf(rows + I, d)


def enumerate_forms(p=P, K=K, m=M):
    q = p ** K
    divs = [p ** i for i in range(K + 1)]
    out = []
    for diag in itertools.product(divs, repeat=m):
        ranges = [range(diag[j]) for j in range(m) for i in range(j)]
        for vals in itertools.product(*ranges):
            H = [[0] * m for _ in range(m)]
            it = iter(vals)
            for j in range(m):
                H[j][j] = diag[j]
                for i in range(j):
                    H[i][j] = next(it)
            Ht = tuple(tuple(r) for r in H)
            if canonical_hnf(Ht, q) == Ht:
                out.append(Ht)
    out.sort()
    return out


def det_int(Mx):
    n = len(Mx)
    if n == 0:
        return 1
    if n == 1:
        return int(Mx[0][0])
    A = [[int(x) for x in row] for row in Mx]
    sign = 1
    prev = 1
    for k in range(n - 1):
        if A[k][k] == 0:
            piv = None
            for i in range(k + 1, n):
                if A[i][k] != 0:
                    piv = i
                    break
            if piv is None:
                return 0
            A[k], A[piv] = A[piv], A[k]
            sign = -sign
        pv = A[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * pv - A[i][k] * A[k][j]) // prev
        prev = pv
    return sign * A[n - 1][n - 1]


def vp_exact(x, p):
    x = abs(int(x))
    if x == 0:
        return None
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return v


def valuaciones_minores(H, p=P, K=K, m=M):
    Mx = [[int(x) for x in r] for r in H]
    exact_D = [0]
    for k in range(1, m + 1):
        best = None
        for rs in itertools.combinations(range(m), k):
            for cs in itertools.combinations(range(m), k):
                mnor = [[Mx[r][c] for c in cs] for r in rs]
                v = vp_exact(det_int(mnor), p)
                if v is not None and (best is None or v < best):
                    best = v
        if best is None:
            best = 0
        exact_D.append(best)
    exps = tuple(exact_D[k] - exact_D[k - 1] for k in range(1, m + 1))
    dvis = tuple(min(x, K) for x in exact_D[1:])
    return dvis, exps


def scaled_hnf(H, g):
    Mu = [[(H[r][c] * g[c]) % Q for c in range(M)] for r in range(M)]
    return canonical_hnf(Mu, Q)


def proj_norm(g):
    inv = UNIT_INV[g[0] % Q]
    return tuple((x * inv) % Q for x in g)


def mul_proj(a, b):
    return (1, (a[1] * b[1]) % Q, (a[2] * b[2]) % Q)


def group_closure_proj(gens):
    ident = (1, 1, 1)
    seen = {ident}
    dq = deque([ident])
    gens_n = sorted(set(gens))
    while dq:
        x = dq.popleft()
        for g in gens_n:
            y = mul_proj(x, g)
            if y not in seen:
                seen.add(y)
                dq.append(y)
    return frozenset(seen)


def all_subgroups_proj(base):
    ident = (1, 1, 1)
    subs = {frozenset([ident])}
    dq = deque([frozenset([ident])])
    while dq:
        H = dq.popleft()
        for g in base:
            if g not in H:
                H2 = group_closure_proj(list(H) + [g])
                if H2 not in subs:
                    subs.add(H2)
                    dq.append(H2)
    return sorted(subs, key=lambda s: (len(s), sorted(s)))


def permute_proj(g, perm):
    raw = (1, g[1], g[2])
    p = tuple(raw[perm[i]] for i in range(3))
    return proj_norm(p)


def perm_invariant_proj(G):
    gs = set(G)
    for perm in itertools.permutations(range(3)):
        for g in gs:
            if permute_proj(g, perm) not in gs:
                return False
    return True


def subgroup_label(S):
    if len(S) == 1:
        return "1"
    if len(S) == 16:
        return "C4^2"
    if len(S) == 25:
        return "C5^2"
    gen = sorted(x for x in S if x != (1, 1, 1))[0]
    return "ord%d:gen(%d,%d)" % (len(S), gen[1], gen[2])


def diag_groups_u25():
    out = []
    for d in (1, 2, 4, 5, 10, 20):
        g = pow(2, 20 // d, 25)
        elems = []
        x = 1
        for _ in range(d):
            elems.append(x)
            x = (x * g) % 25
        out.append(frozenset((1, h, h) for h in elems))
    return out


def orbit_partition(G, n_forms):
    orbit_of = [-1] * n_forms
    comps = []
    for start in range(n_forms):
        if orbit_of[start] != -1:
            continue
        oi = len(comps)
        comp = {start}
        orbit_of[start] = oi
        stack = [start]
        while stack:
            x = stack.pop()
            for g in G:
                y = ACTIONS[g][x]
                if orbit_of[y] == -1:
                    orbit_of[y] = oi
                    comp.add(y)
                    stack.append(y)
        comps.append(comp)
    order = sorted(range(len(comps)), key=lambda i: (len(comps[i]), min(comps[i])))
    remap = {old: new for new, old in enumerate(order)}
    comps_sorted = [comps[i] for i in order]
    orbit_of = [remap[o] for o in orbit_of]
    return comps_sorted, orbit_of


def incidence_stats(subset, block_of, orbit_of):
    edges = Counter((block_of[i], orbit_of[i]) for i in subset)
    blocks_sub = sorted({block_of[i] for i in subset})
    orbits_sub = sorted({orbit_of[i] for i in subset})
    adjB = defaultdict(set)
    adjO = defaultdict(set)
    for (bi, oi) in edges:
        adjB[bi].add(oi)
        adjO[oi].add(bi)
    seenB = set()
    components = []
    for b0 in blocks_sub:
        if b0 in seenB:
            continue
        dq = deque([("B", b0)])
        cb = {b0}
        co = set()
        seenB.add(b0)
        while dq:
            typ, idx = dq.popleft()
            if typ == "B":
                for oi in adjB[idx]:
                    if oi not in co:
                        co.add(oi)
                        dq.append(("O", oi))
            else:
                for bi in adjO[idx]:
                    if bi not in cb:
                        cb.add(bi)
                        seenB.add(bi)
                        dq.append(("B", bi))
        ws = [edges[(bi, oi)] for bi in cb for oi in adjB[bi] if oi in co]
        b, o = len(cb), len(co)
        e_comp = len(ws)
        complete = (e_comp == b * o)
        weight_const = (min(ws) == max(ws)) if ws else False
        beta_comp = e_comp - (b + o) + 1
        components.append({
            "b": b, "o": o, "edges": e_comp, "weight_sum": sum(ws),
            "weight_min": min(ws) if ws else None,
            "weight_max": max(ws) if ws else None,
            "weight_const": weight_const,
            "complete_bipartite": complete,
            "star": min(b, o) == 1,
            "beta": beta_comp,
        })
    Vv = len(blocks_sub) + len(orbits_sub)
    Ee = len(edges)
    Cc = len(components)
    beta = Ee - Vv + Cc
    poly = sum((c["b"] - 1) * (c["o"] - 1) for c in components)
    types = Counter((c["b"], c["o"],
                     c["weight_min"] if c["weight_const"] else "mixed")
                    for c in components)
    nonstar = [c for c in components if not c["star"]]
    return {
        "n_blocks": len(blocks_sub),
        "n_orbits": len(orbits_sub),
        "V": Vv, "E": Ee, "C": Cc,
        "beta": beta,
        "beta_poly": poly,
        "beta_eq_poly": beta == poly,
        "all_rectangular": all(c["complete_bipartite"] and c["weight_const"]
                               for c in components),
        "all_weight_const": all(c["weight_const"] for c in components),
        "all_complete_bipartite": all(c["complete_bipartite"] for c in components),
        "star_forest": all(c["star"] for c in components),
        "n_nonstar_components": len(nonstar),
        "nonstar_components": nonstar[:20],
        "component_types": {
            "K_%d_%d_w_%s" % (b, o, w): cnt
            for (b, o, w), cnt in sorted(types.items(), key=lambda x: str(x[0]))
        },
        "edge_weights": {str(k): v for k, v in sorted(Counter(edges.values()).items())},
        "sum_weights": sum(edges.values()),
    }


def equivariance_fast(G, blocks, block_of, n_forms):
    total_pairs = len(G) * len(blocks)
    preserved_pairs = 0
    max_img = 1
    img_hist = Counter()
    rupturas = []
    total_pairs_forms = sum(len(blk) * (len(blk) - 1) // 2 for blk in blocks) * len(G)
    preserved_pairs_forms = 0
    for g in G:
        act = ACTIONS[g]
        for bi, blk in enumerate(blocks):
            imgs = {block_of[act[i]] for i in blk}
            img_hist[len(imgs)] += 1
            if len(imgs) == 1:
                preserved_pairs += 1
                preserved_pairs_forms += len(blk) * (len(blk) - 1) // 2
            else:
                max_img = max(max_img, len(imgs))
                if len(rupturas) < 5:
                    rupturas.append({"g": list(g), "block": bi,
                                     "block_size": len(blk),
                                     "image_blocks": sorted(imgs)})
    frac = Fraction(preserved_pairs, total_pairs)
    return {
        "elementos_grupo": len(G),
        "bloques_total": len(blocks),
        "pares_bloque_g_total": total_pairs,
        "pares_bloque_g_preservados": preserved_pairs,
        "fraccion_bloques_preservados": "%d/%d" % (frac.numerator, frac.denominator),
        "tasa_ruptura": "%d/%d" % (total_pairs - preserved_pairs, total_pairs),
        "max_bloques_imagen": max_img,
        "hist_tamano_imagen": {str(k): v for k, v in sorted(img_hist.items())},
        "pares_dentro_bloque_total": total_pairs_forms,
        "pares_dentro_bloque_preservados": preserved_pairs_forms,
        "rupturas_ejemplos": rupturas,
    }


def compute_rec(i):
    H = FORMS[i]
    Mx = N.mat_from_hnf(H, LEVEL)
    phis = SP.columns_from_rows(Mx)
    rec = HP.close_record(RING, M, phis)
    return rec, R14.iso_sig_fixed(rec["_tab"])


def classify_chunk(idxs):
    out = []
    for i in idxs:
        t0 = time.time()
        rec, sig = compute_rec(i)
        out.append((i, rec["n_modules"], sig, round(time.time() - t0, 4)))
    return out


def action_chunk(gs):
    out = []
    for g in gs:
        act = array("H")
        for H in FORMS:
            act.append(FORM_INDEX[scaled_hnf(H, g)])
        out.append((g, act.tobytes()))
    return out


def main():
    t0 = time.time()
    global FORMS, FORM_INDEX, ACTIONS
    FORMS = enumerate_forms()
    n_forms = len(FORMS)
    assert n_forms == 2607, n_forms
    FORM_INDEX = {H: i for i, H in enumerate(FORMS)}

    print("// R24 held-out (5,2,3): forms=%d; clasificando R16 p=5..." % n_forms, flush=True)
    ctx = mp.get_context("fork")
    chunks = [list(range(k, n_forms, 8)) for k in range(8)]
    records = []
    with ctx.Pool(8) as pool:
        for part in pool.map(classify_chunk, chunks):
            records.extend(part)
    records.sort(key=lambda x: x[0])
    assert len(records) == n_forms
    sig_key = {}
    elapsed_classes_total = 0.0
    for i, nmod, sig, dt in records:
        sig_key[i] = (nmod, sig)
        elapsed_classes_total += dt
    groups = defaultdict(list)
    for i in range(n_forms):
        groups[sig_key[i]].append(i)
    print("// firmas R16 distintas=%d; refinando por isomorfismo exacto..."
          % len(groups), flush=True)

    exact_tests = 0
    noniso_tests = 0
    unresolved_tests = 0
    methods = Counter()
    classes_local = []
    for key in sorted(groups.keys(), key=lambda k: (k[0], k[1])):
        members = sorted(groups[key])
        print("// refinando grupo n_modules=%d tam=%d" % (key[0], len(members)),
              flush=True)
        local = []
        for i in members:
            rec, _ = compute_rec(i)
            tab, mods = rec["_tab"], rec["_mods"]
            placed = False
            for cl in local:
                ok, method, steps = R16.exact_iso_fixed(
                    cl["tab"], cl["mods"], tab, mods)
                exact_tests += 1
                methods[method] += 1
                if ok is True:
                    cl["members"].append(i)
                    placed = True
                    break
                if ok is None:
                    unresolved_tests += 1
                else:
                    noniso_tests += 1
            if not placed:
                local.append({"n": key[0], "sig": key[1],
                              "tab": tab, "mods": mods, "members": [i]})
        classes_local.extend(local)

    classes_local.sort(key=lambda c: (c["n"], c["sig"], -len(c["members"]),
                                      min(c["members"])))
    n_classes = len(classes_local)
    class_of = [-1] * n_forms
    class_members = []
    for ci, cl in enumerate(classes_local):
        mem = sorted(cl["members"])
        class_members.append(mem)
        for i in mem:
            class_of[i] = ci
    assert all(c >= 0 for c in class_of)
    class_labels = ["R25F%03d" % ci for ci in range(n_classes)]
    class_sizes = Counter(len(m) for m in class_members)
    print("// clases exactas=%d; tests_iso=%d noiso=%d unresolved=%d"
          % (n_classes, exact_tests, noniso_tests, unresolved_tests), flush=True)

    dvis_of = []
    for H in FORMS:
        dv, _ = valuaciones_minores(H)
        dvis_of.append(dv)
    sat = sorted(i for i, dv in enumerate(dvis_of) if dv == (0, 0, 2))
    assert len(sat) == 775, len(sat)
    dvis_const_class = all(
        len({dvis_of[i] for i in mem}) == 1 for mem in class_members
    )
    dvis_hist = {str(k): v for k, v in sorted(Counter(dvis_of).items())}
    class_dvis_hist = []
    for mem in class_members:
        class_dvis_hist.append({
            str(k): v for k, v in sorted(Counter(dvis_of[i] for i in mem).items())
        })

    # Acciones proyectivas P(U_25^3) = U_25^3 / Delta(U_25), 400 reps (1,b,c).
    proj_reps = sorted({proj_norm(g) for g in itertools.product(U25, repeat=3)})
    assert len(proj_reps) == 400, len(proj_reps)
    g_chunks = [proj_reps[k::8] for k in range(8)]
    raw_actions = []
    with ctx.Pool(8) as pool:
        for part in pool.map(action_chunk, g_chunks):
            raw_actions.extend(part)
    ACTIONS = {g: array("H", data) for g, data in raw_actions}
    assert len(ACTIONS) == 400
    for g, act in ACTIONS.items():
        assert len(act) == n_forms

    diag_triples = [(d, d, d) for d in U25]
    diag_trivial = all(scaled_hnf(H, d) == H for H in FORMS for d in diag_triples)
    kernel_proj = [g for g in proj_reps
                   if all(ACTIONS[g][i] == i for i in range(n_forms))]

    # Bloques R16: firma de clases sobre 400 reps proyectivos.
    # Cada rep representa 20 triplas por la diagonal trivial -> 8000 triplas.
    if n_classes <= 65535:
        sig_fmt = "H"
    else:
        raise ValueError("clases > 65535")
    sig_bytes = []
    for i in range(n_forms):
        buf = array(sig_fmt, (class_of[ACTIONS[g][i]] for g in proj_reps))
        sig_bytes.append(buf.tobytes())
    sig_groups = defaultdict(list)
    for i, sig in enumerate(sig_bytes):
        sig_groups[sig].append(i)
    blocks = list(sig_groups.values())
    blocks.sort(key=lambda b: (len(b), min(b)))
    block_of = [0] * n_forms
    for bi, blk in enumerate(blocks):
        for i in blk:
            block_of[i] = bi
    block_sizes = Counter(len(b) for b in blocks)
    blocks_refine_classes = all(
        len({class_of[i] for i in blk}) == 1 for blk in blocks
    )
    sat_blocks = sorted({block_of[i] for i in sat})
    sat_union_blocks = all(
        all(i in sat for i in blk) or all(i not in sat for i in blk)
        for blk in blocks
    )
    print("// bloques=%d sizes=%s sat_blocks=%d sat_union_blocks=%s diag_triv=%s kernel_proj=%d"
          % (len(blocks), dict(sorted(block_sizes.items())), len(sat_blocks),
             sat_union_blocks, diag_trivial, len(kernel_proj)), flush=True)

    # Grupos preregistrados.
    Spp = [1, 7, 18, 24]
    Sp = [1, 6, 11, 16, 21]
    P_Spp_3 = sorted((1, b, c) for b in Spp for c in Spp)
    P_Sp_3 = sorted((1, b, c) for b in Sp for c in Sp)
    P_U25_3 = proj_reps
    assert len(P_Spp_3) == 16 and len(P_Sp_3) == 25 and len(P_U25_3) == 400
    for G in (P_Spp_3, P_Sp_3, P_U25_3):
        gs = set(G)
        assert all(mul_proj(a, b) in gs for a in G for b in G)

    subset_idx = {
        "universo_2607": list(range(n_forms)),
        "saturado_775": sat,
    }

    def eval_group(G):
        G = sorted(set(G))
        comps, orbit_of = orbit_partition(G, n_forms)
        eq = equivariance_fast(G, blocks, block_of, n_forms)
        subsets_out = {}
        for sname, sidx in subset_idx.items():
            st = incidence_stats(set(sidx), block_of, orbit_of)
            subsets_out[sname] = st
        return {
            "orden_efectivo": len(G),
            "perm3_invariante": perm_invariant_proj(G),
            "orbit_sizes_2607": {str(k): v for k, v in
                                 sorted(Counter(len(c) for c in comps).items())},
            "equivariancia_R16": eq,
            "subsets": subsets_out,
        }

    grupos = {
        "P_Spp_3": eval_group(P_Spp_3),
        "P_Sp_3": eval_group(P_Sp_3),
        "P_U25_3": eval_group(P_U25_3),
    }
    print("// grupos prereg:", {k: {"ord": v["orden_efectivo"],
          "rect": v["subsets"]["universo_2607"]["all_rectangular"],
          "wc": v["subsets"]["universo_2607"]["all_weight_const"],
          "beta": v["subsets"]["universo_2607"]["beta"],
          "sat_beta": v["subsets"]["saturado_775"]["beta"]}
          for k, v in grupos.items()}, flush=True)

    # Censo exhaustivo de 120 subgrupos de C4^2 x C5^2.
    base2 = [(1, b, c) for b in Spp for c in Spp]
    base3 = [(1, b, c) for b in Sp for c in Sp]
    subs2 = all_subgroups_proj(base2)
    subs3 = all_subgroups_proj(base3)
    assert len(subs2) == 15 and len(subs3) == 8

    census = []
    for H2 in subs2:
        for H3 in subs3:
            G = sorted({mul_proj(a, b) for a in H2 for b in H3})
            assert len(G) == len(H2) * len(H3)
            comps, orbit_of = orbit_partition(G, n_forms)
            st_u = incidence_stats(set(range(n_forms)), block_of, orbit_of)
            st_s = incidence_stats(set(sat), block_of, orbit_of)
            census.append({
                "H2": subgroup_label(H2),
                "H3": subgroup_label(H3),
                "orden_H2": len(H2),
                "orden_H3": len(H3),
                "orden": len(G),
                "H2_elems": [list(x) for x in sorted(H2)],
                "H3_elems": [list(x) for x in sorted(H3)],
                "perm3_invariante": perm_invariant_proj(G),
                "rect_2607": st_u["all_rectangular"],
                "wc_2607": st_u["all_weight_const"],
                "star_2607": st_u["star_forest"],
                "beta_2607": st_u["beta"],
                "B_2607": st_u["n_blocks"],
                "O_2607": st_u["n_orbits"],
                "E_2607": st_u["E"],
                "C_2607": st_u["C"],
                "rect_775": st_s["all_rectangular"],
                "wc_775": st_s["all_weight_const"],
                "star_775": st_s["star_forest"],
                "beta_775": st_s["beta"],
                "B_775": st_s["n_blocks"],
                "O_775": st_s["n_orbits"],
                "E_775": st_s["E"],
                "C_775": st_s["C"],
            })

    # Dependencia respecto de H2: mismo H2 debe dar mismo (rect,wc) en todos H3.
    por_h2 = defaultdict(list)
    for row in census:
        por_h2[tuple(map(tuple, row["H2_elems"]))].append(row)
    depende_solo_H2 = all(
        len({(r["rect_2607"], r["wc_2607"]) for r in rows}) == 1
        and len({(r["rect_775"], r["wc_775"]) for r in rows}) == 1
        for rows in por_h2.values()
    )
    consistentes_2607_775 = all(
        (r["rect_2607"], r["wc_2607"]) == (r["rect_775"], r["wc_775"])
        for r in census
    )
    pass_rows = [r for r in census if r["rect_2607"] and r["wc_2607"]]
    fail_rows = [r for r in census if not (r["rect_2607"] and r["wc_2607"])]
    pass_h2_ordenes = sorted(Counter(r["orden_H2"] for r in pass_rows).items())
    fail_h2_ordenes = sorted(Counter(r["orden_H2"] for r in fail_rows).items())
    perm_inv_rows = [r for r in census if r["perm3_invariante"]]
    nonperm_pass = [r for r in pass_rows if not r["perm3_invariante"]]
    perm_inv_fail = [r for r in fail_rows if r["perm3_invariante"]]
    perm3_suficiente = len(perm_inv_fail) == 0
    perm3_necesaria = len(nonperm_pass) == 0
    diag_subs = diag_groups_u25()
    pass_sets = set()
    for r in pass_rows:
        H2e = {tuple(x) for x in r["H2_elems"]}
        H3e = {tuple(x) for x in r["H3_elems"]}
        pass_sets.add(frozenset(mul_proj(a, b) for a in H2e for b in H3e))
    pass_all_diag = len(pass_rows) == 6 and pass_sets == set(diag_subs)

    tres_ok = all(
        v["subsets"]["universo_2607"]["all_rectangular"]
        and v["subsets"]["universo_2607"]["all_weight_const"]
        for v in (grupos["P_Spp_3"], grupos["P_Sp_3"], grupos["P_U25_3"])
    )
    eq_all = all(
        v["equivariancia_R16"]["fraccion_bloques_preservados"] == "1/1"
        and v["equivariancia_R16"]["max_bloques_imagen"] == 1
        for v in grupos.values()
    )

    veredictos = {
        "diagonal_actua_trivial": diag_trivial,
        "kernel_proyectivo_es_identidad": len(kernel_proj) == 1,
        "dvis_constante_en_clase": dvis_const_class,
        "bloques_refinan_clases": blocks_refine_classes,
        "saturado_union_de_bloques": sat_union_blocks,
        "equivariancia_R16_100_en_grupos_prereg": eq_all,
        "P_Spp_3_rect_peso_constante": (
            grupos["P_Spp_3"]["subsets"]["universo_2607"]["all_rectangular"]
            and grupos["P_Spp_3"]["subsets"]["universo_2607"]["all_weight_const"]),
        "P_Sp_3_rect_peso_constante": (
            grupos["P_Sp_3"]["subsets"]["universo_2607"]["all_rectangular"]
            and grupos["P_Sp_3"]["subsets"]["universo_2607"]["all_weight_const"]),
        "P_U25_3_rect_peso_constante": (
            grupos["P_U25_3"]["subsets"]["universo_2607"]["all_rectangular"]
            and grupos["P_U25_3"]["subsets"]["universo_2607"]["all_weight_const"]),
        "tres_grupos_prereg_rect_peso_constante": tres_ok,
        "H_FRONTERA_2PRIMARIA_depende_solo_H2": depende_solo_H2,
        "rect_wc_consistentes_2607_775": consistentes_2607_775,
        "H_NORMALIDAD_PERM3_suficiente_en_censo_120": perm3_suficiente,
        "H_NORMALIDAD_PERM3_necesaria_en_censo_120": perm3_necesaria,
        "n_subgrupos": len(census),
        "n_rect_peso_constante": len(pass_rows),
        "n_no_rect": len(fail_rows),
        "n_rect_no_perm3_invariantes": len(nonperm_pass),
        "n_perm3_invariantes": len(perm_inv_rows),
        "censo_pasan_son_diagonales_1hh": pass_all_diag,
        "unresolved_exact_iso_tests": unresolved_tests,
    }

    hipotesis_estado = "SOSTENIDA" if (
        depende_solo_H2
        and grupos["P_Sp_3"]["subsets"]["universo_2607"]["all_rectangular"]
        and grupos["P_Sp_3"]["subsets"]["universo_2607"]["all_weight_const"]
    ) else "FALSADA"

    result = {
        "meta": {
            "ronda": 24,
            "fecha": "2026-12-21",
            "tema": "held-out prerrejistrado (5,2,3): clases R16 p=5, bloques y frontera 2-primaria",
            "dependencias": [16, 18, 21, 22, 23],
            "entrada": "R16/Z125 generico; preregistro R23 (5,2,3)",
            "elapsed_s_total": None,
        },
        "base_523": {
            "p": P, "K": K, "m": M, "q": Q,
            "n_forms": n_forms,
            "n_classes": n_classes,
            "class_sizes": {str(k): v for k, v in sorted(class_sizes.items())},
            "n_sat": len(sat),
            "dvis_hist": dvis_hist,
            "dvis_constante_clase": dvis_const_class,
            "exact_iso": {
                "exact_tests": exact_tests,
                "noniso_tests": noniso_tests,
                "unresolved_tests": unresolved_tests,
                "methods": dict(methods),
            },
            "n_projective_reps": len(proj_reps),
            "n_triples_full": len(U25) ** 3,
            "diagonal_actua_trivial": diag_trivial,
            "kernel_proyectivo_es_identidad": len(kernel_proj) == 1,
            "kernel_proy_size": len(kernel_proj),
            "n_blocks": len(blocks),
            "block_sizes": {str(k): v for k, v in sorted(block_sizes.items())},
            "n_sat_blocks": len(sat_blocks),
            "saturado_union_de_bloques": sat_union_blocks,
            "bloques_refinan_clases": blocks_refine_classes,
            "clases": [
                {"label": class_labels[i], "n_modules": classes_local[i]["n"],
                 "sig": classes_local[i]["sig"], "size": len(class_members[i]),
                 "dvis_hist": class_dvis_hist[i],
                 "members": [[list(r) for r in FORMS[j]] for j in class_members[i]]}
                for i in range(n_classes)
            ],
        },
        "grupos_prereg": grupos,
        "censo_subgrupos_120": {
            "n_subgrupos": len(census),
            "n_sub_H2": len(subs2),
            "n_sub_H3": len(subs3),
            "n_rect_peso_constante": len(pass_rows),
            "n_no_rect": len(fail_rows),
            "pass_h2_ordenes": pass_h2_ordenes,
            "fail_h2_ordenes": fail_h2_ordenes,
            "depende_solo_H2": depende_solo_H2,
            "rect_y_wc_consistentes_2607_775": consistentes_2607_775,
            "n_perm3_invariantes": len(perm_inv_rows),
            "n_rect_no_perm3_invariantes": len(nonperm_pass),
            "perm3_invariancia_suficiente": perm3_suficiente,
            "perm3_invariancia_necesaria": perm3_necesaria,
            "pasan_son_diagonales_1hh": pass_all_diag,
            "subgrupos": census,
        },
        "hipotesis_preregistrada": {
            "origen": "R23 preregistro_heldout.candidato_523.prediccion_preregistrada",
            "enunciado": (
                "En (5,2,3) la rectangularidad depende de la proyeccion "
                "2-primaria S_{p'}, no de la Perm(3)-normalidad; S_p puro "
                "(Bockstein) no deberia romper por si solo."
            ),
            "estado": hipotesis_estado,
            "P_Spp_3_rect_peso_constante": veredictos[
                "P_Spp_3_rect_peso_constante"],
            "P_Sp_3_rect_peso_constante": veredictos[
                "P_Sp_3_rect_peso_constante"],
            "P_U25_3_rect_peso_constante": veredictos[
                "P_U25_3_rect_peso_constante"],
            "depende_solo_H2": depende_solo_H2,
            "censo_pasan_son_diagonales_1hh": pass_all_diag,
        },
        "veredictos": veredictos,
    }
    result["meta"]["elapsed_s_total"] = round(time.time() - t0, 2)
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(result, f, ensure_ascii=False, indent=1)

    print("// veredictos:", json.dumps(veredictos, ensure_ascii=False), flush=True)
    print("// hipotesis preregistrada:", hipotesis_estado, flush=True)
    ok = (
        n_forms == 2607 and len(sat) == 775
        and len(proj_reps) == 400 and len(ACTIONS) == 400
        and diag_trivial and len(kernel_proj) == 1
        and blocks_refine_classes and eq_all
        and unresolved_tests == 0
        and consistentes_2607_775
        and len(census) == 120
        and len(pass_rows) + len(fail_rows) == 120
    )
    print("// ALL_CHECKS_PASSED" if ok else "// CHECKS_FAILED", flush=True)
    print("// escrito %s en %.2f s" % (OUT_JSON, time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
