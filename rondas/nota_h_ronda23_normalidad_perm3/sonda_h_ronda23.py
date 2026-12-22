#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Ronda 23: H_NORMALIDAD_PERM3 y anatomia de bloques R16.

Sobre R5/Z27 (p=3,K=2,m=3; 445 HNF, 64 clases exactas R16, 324 bloques,
117 saturadas D_vis=(0,0,2)):

1. Equivariancia directa de la particion R16 bajo los grupos:
   P(U_9^3), P(C_3^3), P(C_2^3), L_0=<(1,4,7)>, eje_2=<(8,1,1)>,
   eje_3=<(4,1,1)>, P(C_2^3)xL_0, asym_col0_ord6, asym_pair01_simul_ord6.
2. Grafo de incidencia bloque x orbita (B,O,V,E,C,beta,rect,star,
   histogramas) en 445 y 117 saturadas.
3. Retículo completo Perm(3)-invariante:
   {1}, L_0, P(C_2^3), P(C_3^3), P(C_2^3)xL_0, P(U_9^3)
   + controles puros eje_2 (manso) y eje_3 (Bockstein).
4. Anatomia de las 36 celdas criticas en:
   - P(C_2^3) sobre 117 sat: 3 x K_(4,3) (12 bloques, 36 HNF).
   - P(C_3^3) sobre 445: 6 x K_(3,2) (18 bloques, 36 HNF).
5. Verificacion explicita de isomorfismo via (0<->2) entre los dos
   subgrupos asimetricos de R22.
6. Preregistro de held-out (5,2,3), con separacion S_{p'} / S_p; se
   verifica que m=2 es degenerado (P(U^2) rango 1).

Python puro, int/Fraction, cero floats en invariantes algebraicos.
"""

import itertools
import json
import os
import time
from collections import Counter, defaultdict, deque
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_JSON = os.path.join(HERE, "resultado_h_ronda23.json")
CLASES_JSON = os.path.join(HERE, "clases_r16_445.json")
if not os.path.exists(CLASES_JSON):
    CLASES_JSON = (
        "/Users/marlene/archivo-frio/"
        "nota_h_ronda22_geometria_rectangular_holografica/clases_r16_445.json"
    )

P, K, M, Q = 3, 2, 3, 9
U9 = [1, 2, 4, 5, 7, 8]
UNIT_INV = {1: 1, 2: 5, 4: 7, 5: 2, 7: 4, 8: 8}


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
    M = [[int(x) for x in r] for r in rows if any(x != 0 for x in r)]
    m = len(M)
    r = 0
    for j in range(d):
        if r >= m:
            break
        i = r
        while i < m and M[i][j] == 0:
            i += 1
        if i == m:
            continue
        M[r], M[i] = M[i], M[r]
        for i in range(r + 1, m):
            if M[i][j] == 0:
                continue
            a, b = M[r][j], M[i][j]
            g, s, t = egcd(a, b)
            oldr, oldi = M[r], M[i]
            newr = [s * oldr[k] + t * oldi[k] for k in range(d)]
            c1 = (-b) // g
            c2 = a // g
            newi = [c1 * oldr[k] + c2 * oldi[k] for k in range(d)]
            M[r], M[i] = newr, newi
        if M[r][j] < 0:
            M[r] = [-x for x in M[r]]
        pv = M[r][j]
        for i in range(r):
            if M[i][j] != 0:
                q = M[i][j] // pv
                if q != 0:
                    M[i] = [M[i][k] - q * M[r][k] for k in range(d)]
        r += 1
    out = [row for row in M if any(x != 0 for x in row)]
    if len(out) != d:
        raise ValueError("row_hnf: rango insuficiente %d != %d" % (len(out), d))
    return tuple(tuple(row) for row in out)


def canonical_hnf(H, q):
    d = len(H)
    rows = [[int(x) % q for x in r] for r in H]
    I = [[q if i == j else 0 for j in range(d)] for i in range(d)]
    return row_hnf(rows + I, d)


def enumerate_forms(p, K, m):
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


def det_int(M):
    n = len(M)
    if n == 0:
        return 1
    if n == 1:
        return int(M[0][0])
    A = [[int(x) for x in row] for row in M]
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


def valuaciones_minores(H, p, K, m):
    M = [[int(x) for x in r] for r in H]
    exact_D = [0]
    for k in range(1, m + 1):
        best = None
        for rs in itertools.combinations(range(m), k):
            for cs in itertools.combinations(range(m), k):
                minor = [[M[r][c] for c in cs] for r in rs]
                v = vp_exact(det_int(minor), p)
                if v is not None and (best is None or v < best):
                    best = v
        if best is None:
            best = 0
        exact_D.append(best)
    exps = tuple(exact_D[k] - exact_D[k - 1] for k in range(1, m + 1))
    dvis = tuple(min(x, K) for x in exact_D[1:])
    return dvis, exps


def scaled_hnf(H, q, vec, m):
    Mu = [[(H[r][c] * vec[c]) % q for c in range(m)] for r in range(m)]
    return canonical_hnf(Mu, q)


def permute_cols_hnf(H, q, perm):
    d = len(H)
    N = [[0] * d for _ in range(d)]
    for r in range(d):
        for c in range(d):
            N[r][perm[c]] = H[r][c]
    return canonical_hnf(tuple(tuple(r) for r in N), q)


def proj_norm(g):
    inv = UNIT_INV[g[0] % Q]
    return tuple((x * inv) % Q for x in g)


def mul_triple(a, b):
    return tuple((a[i] * b[i]) % Q for i in range(3))


def group_closure(gens):
    identity = (1, 1, 1)
    seen = {identity}
    dq = deque([identity])
    gens_n = [proj_norm(g) for g in gens]
    while dq:
        x = dq.popleft()
        for g in gens_n:
            y = proj_norm(mul_triple(x, g))
            if y not in seen:
                seen.add(y)
                dq.append(y)
    return sorted(seen)


def permute_group_element(g, perm):
    return proj_norm(tuple(g[perm[i]] for i in range(3)))


def perm_invariant(G):
    gs = set(G)
    perms = list(itertools.permutations(range(3)))
    for p in perms:
        for g in G:
            if permute_group_element(g, p) not in gs:
                return False
    return True


def all_subgroups_of_base(base):
    """Todos los subgrupos del grupo elemental abeliano `base` (C2^2 o C3^2)."""
    identity = (1, 1, 1)
    subs = {frozenset([identity])}
    for g in base:
        if g != identity:
            subs.add(frozenset(group_closure([g])))
    subs.add(frozenset(base))
    return sorted(subs, key=lambda s: (len(s), sorted(s)))


def subgroup_label(S, kind):
    if len(S) == 1:
        return "1"
    if kind == "C2":
        if len(S) == 4:
            return "C2^2"
    if kind == "C3":
        if len(S) == 9:
            return "C3^2"
    gen = sorted(x for x in S if x != (1, 1, 1))[0]
    return "gen(%d,%d,%d)" % gen


def orbit_partition(G, actions, n_forms):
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
                y = actions[g][x]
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
        forms_comp = sorted(i for i in subset
                            if block_of[i] in cb and orbit_of[i] in co)
        components.append({
            "b": b, "o": o, "edges": e_comp, "weight_sum": sum(ws),
            "weight_min": min(ws) if ws else None,
            "weight_max": max(ws) if ws else None,
            "weight_const": weight_const,
            "complete_bipartite": complete,
            "star": min(b, o) == 1,
            "beta": beta_comp,
            "blocks": sorted(cb),
            "orbits": sorted(co),
            "forms": forms_comp,
        })
    V = len(blocks_sub) + len(orbits_sub)
    E = len(edges)
    C = len(components)
    beta = E - V + C
    poly = sum((c["b"] - 1) * (c["o"] - 1) for c in components)
    types = Counter((c["b"], c["o"],
                     c["weight_min"] if c["weight_const"] else "mixed")
                    for c in components)
    nonstar = [c for c in components if not c["star"]]
    all_rectangular = all(c["complete_bipartite"] and c["weight_const"]
                          for c in components)
    star_forest = all(c["star"] for c in components)
    hist_b_o = Counter((c["b"], c["o"]) for c in components)
    hist_w = Counter(c["weight_min"] for c in components if c["weight_const"])
    return {
        "n_blocks": len(blocks_sub),
        "n_orbits": len(orbits_sub),
        "V": V, "E": E, "C": C,
        "beta": beta,
        "beta_poly": poly,
        "beta_eq_poly": beta == poly,
        "all_rectangular": all_rectangular,
        "all_weight_const": all(c["weight_const"] for c in components),
        "all_complete_bipartite": all(c["complete_bipartite"] for c in components),
        "star_forest": star_forest,
        "n_nonstar_components": len(nonstar),
        "nonstar_components": [
            {k: c[k] for k in ("b", "o", "edges", "weight_min",
                               "weight_max", "weight_const", "beta")}
            for c in nonstar
        ],
        "component_types": {
            "K_%d_%d_w_%s" % (b, o, w): cnt
            for (b, o, w), cnt in sorted(types.items(), key=lambda x: str(x[0]))
        },
        "hist_b_o": {"%d,%d" % k: v for k, v in sorted(hist_b_o.items())},
        "hist_component_weights": {str(k): v for k, v in sorted(hist_w.items())},
        "edge_weights": {str(k): v for k, v in
                         sorted(Counter(edges.values()).items())},
        "sum_weights": sum(edges.values()),
        "_components": components,
    }


def equivariance_test(G, actions, blocks, block_of, n_forms):
    total_pairs = 0
    preserved_pairs = 0
    img_size_hist = Counter()
    max_img = 1
    ruptured_examples = []
    for g in G:
        act = actions[g]
        for bi, blk in enumerate(blocks):
            imgs = {block_of[act[i]] for i in blk}
            total_pairs += 1
            img_size_hist[len(imgs)] += 1
            if len(imgs) == 1:
                preserved_pairs += 1
            else:
                max_img = max(max_img, len(imgs))
                if len(ruptured_examples) < 5:
                    ruptured_examples.append({
                        "g": list(g), "block": bi,
                        "block_size": len(blk),
                        "image_blocks": sorted(imgs),
                    })
    total_pairs_forms = 0
    preserved_pairs_forms = 0
    for g in G:
        act = actions[g]
        for blk in blocks:
            for i, x in enumerate(blk):
                bx = block_of[act[x]]
                for y in blk[i + 1:]:
                    total_pairs_forms += 1
                    if block_of[act[y]] == bx:
                        preserved_pairs_forms += 1
    frac = Fraction(preserved_pairs, total_pairs)
    return {
        "elementos_grupo": len(G),
        "bloques_total": len(blocks),
        "pares_bloque_g_total": total_pairs,
        "pares_bloque_g_preservados": preserved_pairs,
        "fraccion_bloques_preservados": "%d/%d" % (frac.numerator, frac.denominator),
        "tasa_ruptura": "%d/%d" % ((total_pairs - preserved_pairs),
                                   total_pairs),
        "max_bloques_imagen": max_img,
        "hist_tamano_imagen": {str(k): v for k, v in sorted(img_size_hist.items())},
        "pares_dentro_bloque_total": total_pairs_forms,
        "pares_dentro_bloque_preservados": preserved_pairs_forms,
        "rupturas_ejemplos": ruptured_examples,
    }


def main():
    t0 = time.time()
    forms = enumerate_forms(P, K, M)
    n_forms = len(forms)
    assert n_forms == 445, n_forms
    form_index = {H: i for i, H in enumerate(forms)}

    with open(CLASES_JSON) as f:
        cj = json.load(f)
    labels = [c["label"] for c in cj["classes"]]
    label_to_id = {lab: i for i, lab in enumerate(labels)}
    class_of = {}
    for c in cj["classes"]:
        for H in c["members"]:
            Ht = tuple(tuple(int(x) for x in row) for row in H)
            class_of[Ht] = c["label"]
    assert len(labels) == 64
    assert set(class_of) == set(forms)
    class_id = [label_to_id[class_of[H]] for H in forms]

    # C_vis: saturado (0,0,2)
    dvis_of = {}
    sat = set()
    for i, H in enumerate(forms):
        dv, _ = valuaciones_minores(H, P, K, M)
        dvis_of[i] = dv
        if dv == (0, 0, 2):
            sat.add(i)
    assert len(sat) == 117

    # Grupo completo U_9^3 (216 triples) y tabla de acciones.
    triples = list(itertools.product(U9, repeat=3))
    triple_to_idx = {g: i for i, g in enumerate(triples)}
    action_raw = {}
    for g in triples:
        act = [form_index[scaled_hnf(H, Q, list(g), M)] for H in forms]
        action_raw[g] = act

    # Verificar que la diagonal Delta(U_9) actua trivialmente punto a punto
    # y que el nucleo global de U_9^3 sobre las 445 formas es exactamente Delta.
    diag_triples = {(d, d, d) for d in U9}
    diag_trivial = all(action_raw[g][i] == i
                       for g in diag_triples for i in range(n_forms))
    kernel = [g for g in triples
              if all(action_raw[g][i] == i for i in range(n_forms))]
    kernel_is_diag = set(kernel) == diag_triples
    assert diag_trivial and kernel_is_diag

    # Tabla de acciones indexada por representante proyectivo normalizado.
    proj_reps = sorted({proj_norm(g) for g in triples})
    assert len(proj_reps) == 36
    actions = {g: action_raw[g] for g in proj_reps}

    # Bloques R16: firma exacta de clases sobre las 216 triplas.
    sig_groups = defaultdict(list)
    sig_of_form = {}
    for i, H in enumerate(forms):
        sig = bytes(class_id[action_raw[u][i]] for u in triples)
        sig_groups[sig].append(i)
        sig_of_form[i] = sig
    blocks = list(sig_groups.values())
    blocks.sort(key=lambda b: (len(b), min(b)))
    block_of = [0] * n_forms
    block_sigs = []
    for bi, b in enumerate(blocks):
        block_sigs.append(sig_of_form[b[0]])
        for i in b:
            block_of[i] = bi
    assert len(blocks) == 324
    block_sizes = Counter(len(b) for b in blocks)
    assert dict(block_sizes) == {1: 265, 2: 36, 3: 18, 6: 1, 12: 4}
    sat_blocks = sorted({block_of[i] for i in sat})
    assert len(sat_blocks) == 69

    # Grupos del reticulo Perm(3)-invariante y controles.
    C2 = {1, 8}
    C3 = {1, 4, 7}
    P_C2 = sorted((1, x, y) for x in C2 for y in C2)
    P_C3 = sorted((1, x, y) for x in C3 for y in C3)
    P_U = proj_reps
    L0 = group_closure([(1, 4, 7)])
    eje2 = group_closure([(8, 1, 1)])
    eje3 = group_closure([(4, 1, 1)])
    PC2_L0 = group_closure(list(P_C2) + [(1, 4, 7)])
    asym_col0 = group_closure([(2, 1, 1)])
    asym_pair = group_closure([(2, 2, 1)])

    assert len(P_U) == 36 and len(P_C3) == 9 and len(P_C2) == 4
    assert len(L0) == 3 and len(eje2) == 2 and len(eje3) == 3
    assert len(PC2_L0) == 12
    assert len(asym_col0) == 6 and len(asym_pair) == 6

    GROUPS = [
        ("P_U9_3", P_U, ["proyectivo U_9^3 / Delta(U_9)"], True),
        ("P_C3_3", P_C3, ["C_3^3 / Delta(C_3)"], True),
        ("P_C2_3", P_C2, ["C_2^3 / Delta(C_2)"], True),
        ("L0_147", L0, ["<(1,4,7)> mod Delta"], True),
        ("P_C2_3_x_L0", PC2_L0, ["P(C_2^3)", "L_0"], True),
        ("eje_2_811", eje2, ["<(8,1,1)>"], False),
        ("eje_3_411", eje3, ["<(4,1,1)>"], False),
        ("asym_col0_ord6", asym_col0, ["<(2,1,1)>"], False),
        ("asym_pair01_simul_ord6", asym_pair, ["<(2,2,1)>"], False),
    ]
    # coherencia con R22: sim_full_S_ord6 == P_U9_3, sim_S_ord3 == P_C3_3,
    # sim_S_ord2 == P_C2_3 (mismos subgrupos efectivos)
    assert P_C2 == sorted(group_closure([(1, 8, 8), (1, 1, 8)]))
    assert P_C3 == sorted(group_closure([(1, 4, 4), (1, 1, 4)]))

    subset_idx = {
        "universo_445": list(range(n_forms)),
        "saturado_117": sorted(sat),
    }

    casos = {}
    orbits_cache = {}
    for label, G, gens, expected_perm_inv in GROUPS:
        G = sorted(G)
        comps, orbit_of = orbit_partition(G, actions, n_forms)
        orbits_cache[label] = (comps, orbit_of)
        sat_orbit_homog = all(
            (all(i in sat for i in comp) or all(i not in sat for i in comp))
            for comp in comps
        )
        eq = equivariance_test(G, actions, blocks, block_of, n_forms)
        pi = perm_invariant(G)
        subsets_out = {}
        for sname, sidx in subset_idx.items():
            st = incidence_stats(set(sidx), block_of, orbit_of)
            comps_detail = st.pop("_components")
            subsets_out[sname] = st
            if label in ("P_C2_3", "P_C3_3"):
                # guardar componentes para anatomia
                orbits_cache[label + "::" + sname] = (comps_detail, orbit_of)
        casos[label] = {
            "orden_efectivo": len(G),
            "generadores_etiqueta": gens,
            "perm3_invariante": pi,
            "orbit_sizes_445": {str(k): v for k, v in
                                sorted(Counter(len(c) for c in comps).items())},
            "sat_orbits_homogeneous": sat_orbit_homog,
            "equivariancia_R16": eq,
            "subsets": subsets_out,
        }
        assert pi == expected_perm_inv, (label, pi)

    # Verificaciones R22 reproducidas literalmente (universo y sat).
    def chk(label, sname, expect):
        s = casos[label]["subsets"][sname]
        got = (s["n_blocks"], s["n_orbits"], s["V"], s["E"], s["C"],
               s["beta"], s["all_rectangular"], s["all_weight_const"],
               s["star_forest"])
        assert got == expect, (label, sname, got, expect)

    chk("P_U9_3", "universo_445", (324, 103, 427, 358, 69, 0, True, True, True))
    chk("P_U9_3", "saturado_117", (69, 19, 88, 78, 10, 0, True, True, True))
    chk("P_C3_3", "universo_445", (324, 241, 565, 421, 156, 12, True, True, False))
    chk("P_C3_3", "saturado_117", (69, 49, 118, 93, 25, 0, True, True, True))
    chk("P_C2_3", "universo_445", (324, 163, 487, 382, 123, 18, True, True, False))
    chk("P_C2_3", "saturado_117", (69, 39, 108, 102, 24, 18, True, True, False))
    chk("asym_col0_ord6", "universo_445", (324, 185, 509, 415, 130, 36, False, False, False))
    chk("asym_col0_ord6", "saturado_117", (69, 41, 110, 107, 23, 20, False, False, False))
    chk("asym_pair01_simul_ord6", "universo_445", (324, 185, 509, 415, 130, 36, False, False, False))
    chk("asym_pair01_simul_ord6", "saturado_117", (69, 41, 110, 107, 23, 20, False, False, False))

    # ------------------------------------------------------------------
    # Censo exhaustivo de los 30 subgrupos de P(U9^3)=C2^2 x C3^2
    # ------------------------------------------------------------------
    subs2 = all_subgroups_of_base(P_C2)
    subs3 = all_subgroups_of_base(P_C3)
    assert [len(s) for s in subs2] == [1, 2, 2, 2, 4]
    assert [len(s) for s in subs3] == [1, 3, 3, 3, 3, 9]
    census = []
    seen_G = set()
    for S2 in subs2:
        for S3 in subs3:
            Gset = frozenset(proj_norm(mul_triple(a, b))
                             for a in S2 for b in S3)
            assert len(Gset) == len(S2) * len(S3)
            seen_G.add(Gset)
            G = sorted(Gset)
            comps, orbit_of = orbit_partition(G, actions, n_forms)
            st445 = incidence_stats(set(range(n_forms)), block_of, orbit_of)
            st445.pop("_components")
            st117 = incidence_stats(set(sat), block_of, orbit_of)
            st117.pop("_components")
            sat_homog = all(
                (all(i in sat for i in comp) or all(i not in sat for i in comp))
                for comp in comps
            )
            h2_ord, h3_ord = len(S2), len(S3)
            census.append({
                "H2": subgroup_label(S2, "C2"),
                "H3": subgroup_label(S3, "C3"),
                "orden_H2": h2_ord,
                "orden_H3": h3_ord,
                "orden": len(G),
                "perm3_invariante": perm_invariant(G),
                "es_cubo_S3": (h2_ord in (1, 4) and h3_ord in (1, 9)),
                "sat_orbits_homogeneous": sat_homog,
                "orbit_sizes_445": {str(k): v for k, v in
                                    sorted(Counter(len(c) for c in comps).items())},
                "rect_445": st445["all_rectangular"],
                "wc_445": st445["all_weight_const"],
                "star_445": st445["star_forest"],
                "beta_445": st445["beta"],
                "B_445": st445["n_blocks"],
                "O_445": st445["n_orbits"],
                "E_445": st445["E"],
                "C_445": st445["C"],
                "rect_117": st117["all_rectangular"],
                "wc_117": st117["all_weight_const"],
                "star_117": st117["star_forest"],
                "beta_117": st117["beta"],
                "B_117": st117["n_blocks"],
                "O_117": st117["n_orbits"],
                "E_117": st117["E"],
                "C_117": st117["C"],
                "component_types_445": st445["component_types"],
                "hist_b_o_445": st445["hist_b_o"],
                "edge_weights_445": st445["edge_weights"],
                "nonstar_components_445": st445["n_nonstar_components"],
            })
    assert len(seen_G) == 30
    census.sort(key=lambda r: (r["orden"], r["H2"], r["H3"]))
    rect_rows = [r for r in census if r["rect_445"] and r["wc_445"]]
    fail_rows = [r for r in census if not (r["rect_445"] and r["wc_445"])]
    criterio_h2 = all(
        (r["orden_H2"] in (1, 4)) == (r["rect_445"] and r["wc_445"])
        for r in census
    )
    criterio_h2_sat = all(
        (r["orden_H2"] in (1, 4)) == (r["rect_117"] and r["wc_117"])
        for r in census
    )
    rect_consistent_445_117 = all(
        (r["rect_445"] == r["rect_117"])
        and (r["wc_445"] == r["wc_117"])
        for r in census
    )
    perm_inv_rows = [r for r in census if r["perm3_invariante"]]
    rect_nonperm = [r for r in rect_rows if not r["perm3_invariante"]]
    assert len(rect_rows) == 12 and len(fail_rows) == 18
    assert criterio_h2 and criterio_h2_sat and rect_consistent_445_117
    assert len(perm_inv_rows) == 6
    assert all(r["rect_445"] and r["wc_445"] for r in perm_inv_rows)
    assert len(rect_nonperm) == 6
    censo_resumen = {
        "grupo_ambiente": "P(U_9^3) = C_2^2 x C_3^2",
        "n_subgrupos": 30,
        "n_rect_peso_constante": len(rect_rows),
        "n_no_rect": len(fail_rows),
        "criterio_H2_trivial_o_full_C2^2": criterio_h2,
        "criterio_mismo_en_117_sat": criterio_h2_sat,
        "rect_y_wc_consistentes_445_117": rect_consistent_445_117,
        "subgrupos_perm3_invariantes": [
            {"H2": r["H2"], "H3": r["H3"], "orden": r["orden"]}
            for r in perm_inv_rows
        ],
        "n_perm3_invariantes": len(perm_inv_rows),
        "perm3_invariancia_suficiente_en_censo": True,
        "perm3_invariancia_necesaria_en_censo": False,
        "n_rect_no_perm3_invariantes": len(rect_nonperm),
        "rect_no_perm3_invariantes": [
            {"H2": r["H2"], "H3": r["H3"], "orden": r["orden"],
             "beta_445": r["beta_445"]}
            for r in rect_nonperm
        ],
        "no_rect_resumen": {
            "todos_H2_orden_2": all(r["orden_H2"] == 2 for r in fail_rows),
            "todos_rompen_peso_constante": all(not r["wc_445"] for r in fail_rows),
            "todos_rompen_rect": all(not r["rect_445"] for r in fail_rows),
        },
        "H_FRONTERA_2PRIMARIA": {
            "enunciado": "En R5/Z27, para G=H2 x H3 <= P(U_9^3)=C_2^2 x C_3^2, el grafo bloque x orbita es rectangular con peso constante (en 445 y 117 sat) sii H2 es trivial o C_2^2; H3 es arbitrario. Falla sii H2 es una linea de orden 2.",
            "estado": "Medido exhaustivamente sobre los 30 subgrupos de P(U_9^3) en R5; regularidad exacta en este universo, no teorema general.",
            "prediccion_para_heldout": "En (5,2,3) se sustituye C_2^2 por la proyeccion 2-primaria (mansa) de P(U_25^3) y C_3^2 por la proyeccion p (Bockstein); se preregistra que la rectangularidad depende de la proyeccion 2-primaria, no de Perm(3)-normalidad.",
        },
    }

    # ------------------------------------------------------------------
    # Isomorfismo explicito (0<->2) entre los dos subgrupos asimetricos.
    # ------------------------------------------------------------------
    swap = (2, 1, 0)
    sigma = [form_index[permute_cols_hnf(H, Q, swap)] for H in forms]
    sigma_bijection = len(set(sigma)) == n_forms
    sigma_preserves_blocks = all(
        len({block_of[sigma[i]] for i in blk}) == 1 for blk in blocks
    )
    _, orb_col0 = orbits_cache["asym_col0_ord6"]
    _, orb_pair = orbits_cache["asym_pair01_simul_ord6"]
    sigma_maps_orbits = all(
        orb_pair[sigma[i]] == orb_col0[i] for i in range(n_forms)
    )
    sigma_maps_orbits_sets = all(
        set(sigma[j] for j in range(n_forms) if orb_col0[j] == orb_col0[i])
        == set(j for j in range(n_forms) if orb_pair[j] == orb_pair[sigma[i]])
        for i in range(n_forms)
    )
    # Isomorfismo explicito de grafos bipartitos inducido por sigma:
    # vertices B -> B y vertices O -> O; se verifica que cada arista
    # (block_of[i], orb_col0[i]) se envia a la arista de pair01 de sigma(i).
    block_map = {}
    for b, blk in enumerate(blocks):
        imgs = {block_of[sigma[i]] for i in blk}
        if len(imgs) != 1:
            block_map = None
            break
        block_map[b] = next(iter(imgs))
    block_map_bijection = (
        block_map is not None and len(set(block_map.values())) == len(blocks)
    )
    orbit_map = {}
    for i in range(n_forms):
        orbit_map.setdefault(orb_col0[i], orb_pair[sigma[i]])
    orbit_map_bijection = len(set(orbit_map.values())) == len(orbit_map)
    edge_map_ok = bool(block_map) and all(
        block_map[block_of[i]] == block_of[sigma[i]]
        and orbit_map[orb_col0[i]] == orb_pair[sigma[i]]
        for i in range(n_forms)
    )
    grafos_isomorfos = bool(
        sigma_bijection and sigma_preserves_blocks and block_map_bijection
        and orbit_map_bijection and edge_map_ok
    )
    iso_info = {
        "swap": list(swap),
        "sigma_biyeccion_en_445": sigma_bijection,
        "sigma_preserva_bloques_R16": sigma_preserves_blocks,
        "sigma_mapea_orbitas_col0_a_pair01_igual_indice": sigma_maps_orbits,
        "sigma_mapea_orbitas_como_conjuntos": sigma_maps_orbits_sets,
        "block_map_biyeccion": block_map_bijection,
        "orbit_map_biyeccion": orbit_map_bijection,
        "edge_map_ok": edge_map_ok,
        "grafos_isomorfos_via_swap": grafos_isomorfos,
        "stats_identicos": {
            "universo_445": {
                k: casos["asym_col0_ord6"]["subsets"]["universo_445"][k]
                == casos["asym_pair01_simul_ord6"]["subsets"]["universo_445"][k]
                for k in ("n_blocks", "n_orbits", "V", "E", "C", "beta")
            }
        },
    }

    # ------------------------------------------------------------------
    # Anatomia de las 36 celdas criticas.
    # ------------------------------------------------------------------
    # Caso A: P(C2^3) en 117 sat: 3 x K_(4,3), 12 bloques, 36 HNF.
    comps_c2_sat, orb_c2 = orbits_cache["P_C2_3::saturado_117"]
    nonstar_c2 = [c for c in comps_c2_sat if not c["star"]]
    assert len(nonstar_c2) == 3
    forms_c2_36 = sorted({i for c in nonstar_c2 for i in c["forms"]})
    blocks_c2_12 = sorted({i for c in nonstar_c2 for i in c["blocks"]})
    orbits_c2_9 = sorted({i for c in nonstar_c2 for i in c["orbits"]})
    assert len(forms_c2_36) == 36 and len(blocks_c2_12) == 12
    assert all(len(c["forms"]) == 12 for c in nonstar_c2)
    # estabilizadores en P(C2^3) de cada una de las 36 formas
    stab_sizes_c2 = []
    for i in forms_c2_36:
        st = sum(1 for g in P_C2 if actions[g][i] == i)
        stab_sizes_c2.append(st)
    assert all(s == 1 for s in stab_sizes_c2), Counter(stab_sizes_c2)
    # accion de P(C3^3) sobre los 12 bloques
    block_orbits_c3_on_12 = set()
    block_orbit_sizes_c3 = []
    unseen_b = set(blocks_c2_12)
    while unseen_b:
        b0 = min(unseen_b)
        comp = {b0}
        unseen_b.remove(b0)
        dq = deque([b0])
        while dq:
            b = dq.popleft()
            # imagen de un bloque bajo un g de P_C3 (sigma preserva bloques)
            Hrep = blocks[b][0]
            for g in P_C3:
                img_i = actions[g][Hrep]
                b2 = block_of[img_i]
                if b2 not in comp:
                    comp.add(b2)
                    unseen_b.discard(b2)
                    dq.append(b2)
        block_orbit_sizes_c3.append(len(comp))
        block_orbits_c3_on_12.add(len(comp))
    # accion de P(U_9^3) sobre las 36 formas
    orb_full_c2 = []
    unseen_i = set(forms_c2_36)
    while unseen_i:
        x0 = min(unseen_i)
        comp = {x0}
        unseen_i.remove(x0)
        dq = deque([x0])
        while dq:
            x = dq.popleft()
            for g in P_U:
                y = actions[g][x]
                if y not in comp:
                    comp.add(y)
                    unseen_i.discard(y)
                    dq.append(y)
        orb_full_c2.append(len(comp))
    # bloques de 12 bajo P(U9^3)
    orb_full_on_blocks_c2 = []
    unseen_b = set(blocks_c2_12)
    while unseen_b:
        b0 = min(unseen_b)
        comp = {b0}
        unseen_b.remove(b0)
        dq = deque([b0])
        while dq:
            b = dq.popleft()
            Hrep = blocks[b][0]
            for g in P_U:
                b2 = block_of[actions[g][Hrep]]
                if b2 not in comp:
                    comp.add(b2)
                    unseen_b.discard(b2)
                    dq.append(b2)
        orb_full_on_blocks_c2.append(len(comp))

    anat_c2 = {
        "componentes_K": [
            {"b": c["b"], "o": c["o"], "forms": len(c["forms"]),
             "blocks": c["blocks"], "orbits": c["orbits"]}
            for c in nonstar_c2
        ],
        "n_forms_36": len(forms_c2_36),
        "n_bloques_12": len(blocks_c2_12),
        "n_orbitas_P_C2_9": len(orbits_c2_9),
        "estabilizadores_en_P_C2": {str(k): v for k, v in
                                    sorted(Counter(stab_sizes_c2).items())},
        "tamano_orbitas_P_C2_en_36": {str(k): v for k, v in sorted(Counter(
            sum(1 for j in forms_c2_36 if orb_c2[j] == orb_c2[i])
            for i in forms_c2_36).items())},
        "accion_P_C3_sobre_12_bloques": {
            "n_orbitas": len(block_orbit_sizes_c3),
            "tamanos": sorted(block_orbit_sizes_c3),
            "forman_una_orbita": len(block_orbit_sizes_c3) == 1,
        },
        "accion_P_U9_sobre_36_formas": {
            "n_orbitas": len(orb_full_c2),
            "tamanos": sorted(orb_full_c2),
            "es_1_orbita_36": sorted(orb_full_c2) == [36],
            "es_3_orbitas_12": sorted(orb_full_c2) == [12, 12, 12],
        },
        "accion_P_U9_sobre_12_bloques": {
            "n_orbitas": len(orb_full_on_blocks_c2),
            "tamanos": sorted(orb_full_on_blocks_c2),
        },
    }

    # Caso B: P(C3^3) en 445: 6 x K_(3,2), 18 bloques, 36 HNF.
    comps_c3_445, orb_c3 = orbits_cache["P_C3_3::universo_445"]
    nonstar_c3 = [c for c in comps_c3_445 if not c["star"]]
    assert len(nonstar_c3) == 6
    forms_c3_36 = sorted({i for c in nonstar_c3 for i in c["forms"]})
    blocks_c3_18 = sorted({i for c in nonstar_c3 for i in c["blocks"]})
    orbits_c3_12 = sorted({i for c in nonstar_c3 for i in c["orbits"]})
    assert len(forms_c3_36) == 36 and len(blocks_c3_18) == 18
    forms_c3_sat = [i for i in forms_c3_36 if i in sat]
    blocks_c3_fully_sat = [b for b in blocks_c3_18
                           if all(i in sat for i in blocks[b])]
    blocks_c3_fully_nonsat = [b for b in blocks_c3_18
                              if all(i not in sat for i in blocks[b])]
    orbits_c3_fully_sat = [o for o in orbits_c3_12
                           if all(i in sat for i in range(n_forms)
                                  if orb_c3[i] == o)]
    # accion de P(C2^3) sobre las 36 formas
    orb_c2_on_c3_36 = []
    unseen_i = set(forms_c3_36)
    while unseen_i:
        x0 = min(unseen_i)
        comp = {x0}
        unseen_i.remove(x0)
        dq = deque([x0])
        while dq:
            x = dq.popleft()
            for g in P_C2:
                y = actions[g][x]
                if y not in comp:
                    comp.add(y)
                    unseen_i.discard(y)
                    dq.append(y)
        orb_c2_on_c3_36.append(len(comp))
    # accion de P(C2^3) sobre los 18 bloques
    orb_c2_on_blocks_c3 = []
    unseen_b = set(blocks_c3_18)
    while unseen_b:
        b0 = min(unseen_b)
        comp = {b0}
        unseen_b.remove(b0)
        dq = deque([b0])
        while dq:
            b = dq.popleft()
            Hrep = blocks[b][0]
            for g in P_C2:
                b2 = block_of[actions[g][Hrep]]
                if b2 not in comp:
                    comp.add(b2)
                    unseen_b.discard(b2)
                    dq.append(b2)
        orb_c2_on_blocks_c3.append(len(comp))
    # accion de P(U9^3) sobre las 36 formas
    orb_full_c3 = []
    unseen_i = set(forms_c3_36)
    while unseen_i:
        x0 = min(unseen_i)
        comp = {x0}
        unseen_i.remove(x0)
        dq = deque([x0])
        while dq:
            x = dq.popleft()
            for g in P_U:
                y = actions[g][x]
                if y not in comp:
                    comp.add(y)
                    unseen_i.discard(y)
                    dq.append(y)
        orb_full_c3.append(len(comp))

    orbit_sizes_c3_36 = sorted(Counter(orb_c3[i] for i in forms_c3_36).values())
    anat_c3 = {
        "componentes_K": [
            {"b": c["b"], "o": c["o"], "forms": len(c["forms"]),
             "blocks": c["blocks"], "orbits": c["orbits"]}
            for c in nonstar_c3
        ],
        "n_forms_36": len(forms_c3_36),
        "n_bloques_18": len(blocks_c3_18),
        "n_orbitas_P_C3_12": len(orbits_c3_12),
        "orbit_sizes_P_C3_en_36": orbit_sizes_c3_36,
        "forms_en_saturado_117": len(forms_c3_sat),
        "forms_en_445_menos_117": len(forms_c3_36) - len(forms_c3_sat),
        "bloques_totalmente_sat": len(blocks_c3_fully_sat),
        "bloques_totalmente_no_sat": len(blocks_c3_fully_nonsat),
        "orbitas_totalmente_sat": len(orbits_c3_fully_sat),
        "saturacion_corta_bloques": (len(blocks_c3_fully_sat)
                                     + len(blocks_c3_fully_nonsat)
                                     != len(blocks_c3_18)),
        "tamano_bloques_18": {str(k): v for k, v in
                              sorted(Counter(len(blocks[b]) for b in blocks_c3_18).items())},
        "accion_P_C2_sobre_36_formas": {
            "n_orbitas": len(orb_c2_on_c3_36),
            "tamanos": sorted(orb_c2_on_c3_36),
        },
        "accion_P_C2_sobre_18_bloques": {
            "n_orbitas": len(orb_c2_on_blocks_c3),
            "tamanos": sorted(orb_c2_on_blocks_c3),
        },
        "accion_P_U9_sobre_36_formas": {
            "n_orbitas": len(orb_full_c3),
            "tamanos": sorted(orb_full_c3),
        },
    }

    # Firmas R16 exactas de los bloques criticos vs resto.
    def sig_hist(bi):
        labs = [labels[x] for x in block_sigs[bi]]
        return Counter(labs)

    crit3 = sorted(set(blocks_c2_12))   # bloques tamano 3, saturados
    crit2 = sorted(set(blocks_c3_18))   # bloques tamano 2, no saturados
    crit3_sizes = Counter(len(blocks[b]) for b in crit3)
    crit2_sizes = Counter(len(blocks[b]) for b in crit2)
    assert set(crit3_sizes) == {3}
    assert set(crit2_sizes) == {2}
    rest_blocks = sorted(set(range(len(blocks))) - set(crit3) - set(crit2))

    import hashlib

    def canonical_sig_repr(bi):
        # representacion textual exacta de la firma de 216 etiquetas
        return ",".join(labels[x] for x in block_sigs[bi])

    def exact_hist_tuple(bi):
        return tuple(sorted(Counter(labels[x] for x in block_sigs[bi]).items()))

    crit3_hists = {exact_hist_tuple(b) for b in crit3}
    crit2_hists = {exact_hist_tuple(b) for b in crit2}
    rest_hists = {exact_hist_tuple(b) for b in rest_blocks}
    assert len(crit3_hists) == 1, crit3_hists
    assert len(crit2_hists) == 1, crit2_hists
    hist_crit3 = next(iter(crit3_hists))
    hist_crit2 = next(iter(crit2_hists))
    crit3_exclusiva = hist_crit3 not in rest_hists
    crit2_exclusiva = hist_crit2 not in rest_hists
    assert crit3_exclusiva and crit2_exclusiva and hist_crit3 != hist_crit2

    def make_sig_meta(name, ls, max_reps):
        hists = [Counter(labels[x] for x in block_sigs[b]) for b in ls]
        n_dist = [len(h) for h in hists]
        hist_multiset = Counter(tuple(sorted(h.items())) for h in hists)
        reps = ls[:max_reps]
        return {
            "n_bloques": len(ls),
            "tamanos_bloque": {str(k): v for k, v in
                               sorted(Counter(len(blocks[b]) for b in ls).items())},
            "n_distinct_class_labels_dist": {str(k): v for k, v in
                                             sorted(Counter(n_dist).items())},
            "hist_class_multiset_dist": [
                {"hist": dict(h), "n_bloques": cnt}
                for h, cnt in sorted(hist_multiset.items(),
                                     key=lambda x: (-x[1], x[0]))
            ],
            "todas_mismo_hist_de_clases": len(hist_multiset) == 1,
            "ejemplo_firma_hist": dict(sorted(hists[0].items())) if hists else {},
            "ejemplo_block_index": ls[0] if ls else None,
            "firmas_exactas_muestra": [
                {
                    "block_index": b,
                    "block_size": len(blocks[b]),
                    "hist_class_labels": dict(sorted(sig_hist(b).items())),
                    "signature_labels_sha256": hashlib.sha256(
                        canonical_sig_repr(b).encode()).hexdigest(),
                    "signature_labels": canonical_sig_repr(b) if b == ls[0] else None,
                }
                for b in reps
            ],
        }

    sig_meta = {
        "crit3_sat": make_sig_meta("crit3_sat", crit3, 20),
        "crit2_no_sat": make_sig_meta("crit2_no_sat", crit2, 20),
        "resto": make_sig_meta("resto", rest_blocks, 3),
    }

    def n_dist_hist(ls):
        return {str(k): v for k, v in sorted(Counter(
            len(set(block_sigs[b])) for b in ls).items())}

    firmas_info = {
        "crit3_sat_12_bloques": sig_meta["crit3_sat"],
        "crit2_no_sat_18_bloques": sig_meta["crit2_no_sat"],
        "resto_294_bloques": sig_meta["resto"],
        "hist_comun_crit3": dict(hist_crit3),
        "hist_comun_crit2": dict(hist_crit2),
        "hist_crit3_exclusiva_fuera_de_crit3": crit3_exclusiva,
        "hist_crit2_exclusiva_fuera_de_crit2": crit2_exclusiva,
        "separador_n_distinct_labels": {
            "crit3": n_dist_hist(crit3),
            "crit2": n_dist_hist(crit2),
            "resto": n_dist_hist(rest_blocks),
        },
        "firma_exacta_primer_crit3": canonical_sig_repr(crit3[0]),
        "firma_exacta_primer_crit2": canonical_sig_repr(crit2[0]),
        "firma_exacta_primer_resto": canonical_sig_repr(rest_blocks[0]),
        "sha256_firmas_crit3": {
            str(b): hashlib.sha256(canonical_sig_repr(b).encode()).hexdigest()
            for b in crit3
        },
        "sha256_firmas_crit2": {
            str(b): hashlib.sha256(canonical_sig_repr(b).encode()).hexdigest()
            for b in crit2
        },
    }

    anatomia = {
        "sim_S_ord2_sat_K4_3": anat_c2,
        "sim_S_ord3_445_K3_2": anat_c3,
        "firmas_R16": firmas_info,
    }

    # ------------------------------------------------------------------
    # Held-out preregistro: (5,2,3) con S_{p'} (mansa) y S_p (Bockstein).
    # Verificar degeneracion de m=2 para p=3 y p=5.
    # ------------------------------------------------------------------
    def test_diag_m2(p):
        import math
        q = p ** 2
        forms2 = enumerate_forms(p, 2, 2)
        units = [x for x in range(1, q) if math.gcd(x, q) == 1]
        diag_triv = all(
            scaled_hnf(H, q, [d, d], 2) == H
            for H in forms2 for d in units
        )
        return {
            "p": p, "K": 2, "m": 2, "q": q,
            "n_forms": len(forms2),
            "n_units": len(units),
            "delta_actua_trivial_en_forms": diag_triv,
            "P_U2_orden": len(units),
            "rango_proyectivo": 1,
            "degenerado_para_frontera_sim_asym": True,
        }

    m2_info = {"(3,2,2)": test_diag_m2(3), "(5,2,2)": test_diag_m2(5)}

    # (5,2,3): estructura de U_25 = C4 (mansa) x C5 (Bockstein), cuenta
    # exacta de formas y accion trivial de la diagonal. El grafo completo
    # bloque x orbita queda PENDIENTE porque requiere clases exactas R16 de
    # (5,2,3), no disponibles en cache y con firma sobre 20^3=8000 triplas.
    import math
    U25 = [x for x in range(1, 25) if math.gcd(x, 25) == 1]
    tame4 = sorted({pow(2, 5 * k, 25) for k in range(4)})   # <7> orden 4
    bock5 = sorted({pow(6, k, 25) for k in range(5)})       # <6> orden 5
    assert len(tame4) == 4 and len(bock5) == 5
    assert sorted({(a * b) % 25 for a in tame4 for b in bock5}) == U25
    forms_523 = enumerate_forms(5, 2, 3)
    n_forms_523 = len(forms_523)
    assert n_forms_523 == 2607
    diag_triv_523 = all(
        scaled_hnf(H, 25, [d, d, d], 3) == H
        for H in forms_523 for d in U25
    )
    n_candidates_523 = (3 * (1 + 5 + 25) * (1 + 25 + 625))
    assert n_candidates_523 == 60543
    prereg_heldout = {
        "m2_rechazados": m2_info,
        "candidato_523": {
            "p": 5, "K": 2, "m": 3, "q": 25,
            "n_candidates_upper_tri": n_candidates_523,
            "n_forms": n_forms_523,
            "n_forms_445_spec": 445,
            "delta_actua_trivial_en_2607_forms": diag_triv_523,
            "U25_order": len(U25),
            "S_{p'}_mansa": {"grupo": tame4, "orden": len(tame4),
                             "generador": 7},
            "S_p_Bockstein": {"grupo": bock5, "orden": len(bock5),
                              "generador": 6},
            "factorizacion_U25": "C4 x C5 (gcd(4,5)=1)",
            "grupos_previstos": [
                "S_{p'}^3 proyectivo (mansa pura)",
                "S_p^3 proyectivo (Bockstein puro)",
                "diagonal projectivo completo U_25^3/Delta(U_25)",
            ],
            "estado": "PENDIENTE_DE_CLASES_R16_PARA_P5",
            "motivo": "2607 formas verificadas; la firma de bloque R16 sobre 20^3=8000 triplas exige clases exactas R16 de (5,2,3), no disponibles en cache; se congela como held-out preregistrado.",
            "prediccion_preregistrada": "Si H_FRONTERA_2PRIMARIA se sostiene, la rectangularidad en (5,2,3) dependera de la proyeccion 2-primaria S_{p'}, no de la Perm(3)-normalidad; S_p puro (Bockstein) no deberia romper por si solo.",
        },
        "regla_decision_preregistrada": "H_NORMALIDAD_PERM3 se adopta si en R5 L0 y P(C2^3)xL0 son rect=True con peso constante y ambos ejes puros rompen rect o pesos; si L0 rompe rect, se mantiene la frontera S^3.",
    }

    # ------------------------------------------------------------------
    # Veredictos H_NORMALIDAD_PERM3
    # ------------------------------------------------------------------
    def pass_rect(label):
        out = {}
        for s in ("universo_445", "saturado_117"):
            st = casos[label]["subsets"][s]
            out[s] = st["all_rectangular"] and st["all_weight_const"]
        return all(out.values()), out

    l0_ok, l0_detail = pass_rect("L0_147")
    pc2l0_ok, pc2l0_detail = pass_rect("P_C2_3_x_L0")
    e2_ok, e2_detail = pass_rect("eje_2_811")
    e3_ok, e3_detail = pass_rect("eje_3_411")
    # comprobar roturas de los ejes puros (rect o weight)
    def break_info(label):
        st = casos[label]["subsets"]
        return {
            "universo_rect": st["universo_445"]["all_rectangular"],
            "universo_wc": st["universo_445"]["all_weight_const"],
            "sat_rect": st["saturado_117"]["all_rectangular"],
            "sat_wc": st["saturado_117"]["all_weight_const"],
            "rompe_alguno": any(not st[s][k]
                                for s in ("universo_445", "saturado_117")
                                for k in ("all_rectangular", "all_weight_const")),
        }

    # Equivariancia R16 para todos los grupos
    equiv_all_100 = all(
        casos[l]["equivariancia_R16"]["fraccion_bloques_preservados"] == "1/1"
        for l, _, _, _ in GROUPS
    )
    # retículo Perm(3)-invariante: los 6 elementos + ejes puros
    perm3_table = []
    for label, G, gens, exp_inv in GROUPS:
        if not exp_inv:
            continue
        st = casos[label]["subsets"]
        perm3_table.append({
            "grupo": label,
            "orden": casos[label]["orden_efectivo"],
            "es_cubo_S3": label in ("P_U9_3", "P_C3_3", "P_C2_3"),
            "perm3_invariante": casos[label]["perm3_invariante"],
            "universo_rect": st["universo_445"]["all_rectangular"],
            "universo_wc": st["universo_445"]["all_weight_const"],
            "universo_beta": st["universo_445"]["beta"],
            "sat_rect": st["saturado_117"]["all_rectangular"],
            "sat_wc": st["saturado_117"]["all_weight_const"],
            "sat_beta": st["saturado_117"]["beta"],
        })

    e2_break = break_info("eje_2_811")
    e3_break = break_info("eje_3_411")
    ambos_ejes_rompen = bool(e2_break["rompe_alguno"] and e3_break["rompe_alguno"])
    regla_estricta_adopta = bool(l0_ok and pc2l0_ok and ambos_ejes_rompen)
    verdicts = {
        "equivariancia_R16_100_en_todos_los_grupos": equiv_all_100,
        "L0_es_rect_peso_constante": l0_ok,
        "P_C2_3_x_L0_es_rect_peso_constante": pc2l0_ok,
        "eje_2_puro_rompe": e2_break["rompe_alguno"],
        "eje_3_puro_rompe": e3_break["rompe_alguno"],
        "premisa_ambos_ejes_puros_rompen": ambos_ejes_rompen,
        "regla_estricta_preinscrita_adopta_H_NORMALIDAD_PERM3":
            regla_estricta_adopta,
        "prediccion_L0_y_PC2L0_rectangulares_confirmada":
            bool(l0_ok and pc2l0_ok),
        "H_NORMALIDAD_PERM3_suficiente_en_censo_30":
            censo_resumen["perm3_invariancia_suficiente_en_censo"],
        "H_NORMALIDAD_PERM3_necesaria_en_censo_30":
            censo_resumen["perm3_invariancia_necesaria_en_censo"],
        "criterio_H2_trivial_o_full_C2_2_exacto_en_30":
            censo_resumen["criterio_H2_trivial_o_full_C2^2"],
        "n_subgrupos_rect_peso_constante": len(rect_rows),
        "n_subgrupos_no_rect": len(fail_rows),
        "n_rect_no_perm3_invariantes": len(rect_nonperm),
        "diagonal_actua_trivial": diag_trivial,
        "kernel_U9_3_es_diagonal": kernel_is_diag,
        "n_forms_523": n_forms_523,
        "delta_actua_trivial_en_2607_forms_523": diag_triv_523,
    }

    result = {
        "meta": {
            "ronda": 23,
            "fecha": "2026-12-21",
            "tema": "H_NORMALIDAD_PERM3 y anatomia de bloques R16",
            "dependencias": [16, 18, 19, 20, 21, 22],
            "entrada": "clases_r16_445.json (sha256 837198fc...c7a2e)",
            "elapsed_s_total": None,
        },
        "verificaciones_base": {
            "n_forms": n_forms,
            "n_classes": len(labels),
            "n_blocks": len(blocks),
            "block_sizes": {str(k): v for k, v in sorted(block_sizes.items())},
            "n_sat": len(sat),
            "n_sat_blocks": len(sat_blocks),
            "diagonal_actua_trivial": diag_trivial,
            "kernel_size": len(kernel),
            "kernel_es_diagonal": kernel_is_diag,
            "n_projective_group_elements": len(proj_reps),
        },
        "casos": casos,
        "isomorfismo_asim_via_swap": iso_info,
        "anatomia_36": anatomia,
        "reticulo_perm3_invariante": perm3_table,
        "censo_subgrupos_30": {**censo_resumen, "subgrupos": census},
        "veredictos": verdicts,
        "preregistro_heldout": prereg_heldout,
    }
    result["meta"]["elapsed_s_total"] = round(time.time() - t0, 2)
    with open(OUT_JSON, "w") as f:
        json.dump(result, f, ensure_ascii=False, indent=1)

    # ------------------------------------------------------------------
    # Salida literal
    # ------------------------------------------------------------------
    print("// R23 H_NORMALIDAD_PERM3")
    print("// base: forms=%d classes=%d blocks=%d sat=%d diag_trivial=%s kernel_diag=%s"
          % (n_forms, len(labels), len(blocks), len(sat), diag_trivial, kernel_is_diag))
    for label, G, _, _ in GROUPS:
        c = casos[label]
        for s in ("universo_445", "saturado_117"):
            st = c["subsets"][s]
            print("// %-26s %-13s O=%d V=%d E=%d C=%d beta=%d rect=%s wc=%s star=%s"
                  % (label, s, st["n_orbits"], st["V"], st["E"], st["C"],
                     st["beta"], st["all_rectangular"], st["all_weight_const"],
                     st["star_forest"]), flush=True)
        eq = c["equivariancia_R16"]
        print("//   equivR16 frac=%s ruptura=%s maxImg=%d perm3Inv=%s ord=%d o445=%s"
              % (eq["fraccion_bloques_preservados"], eq["tasa_ruptura"],
                 eq["max_bloques_imagen"], c["perm3_invariante"],
                 c["orden_efectivo"], c["orbit_sizes_445"]), flush=True)
    print("// isomorfismo swap(0<->2): biy=%s presBlq=%s bmapBiy=%s omapBiy=%s edges=%s isomo=%s"
          % (iso_info["sigma_biyeccion_en_445"],
             iso_info["sigma_preserva_bloques_R16"],
             iso_info["block_map_biyeccion"],
             iso_info["orbit_map_biyeccion"],
             iso_info["edge_map_ok"],
             iso_info["grafos_isomorfos_via_swap"]), flush=True)
    print("// anatomia C2_sat:", json.dumps(anat_c2, ensure_ascii=False), flush=True)
    print("// anatomia C3_445:", json.dumps(anat_c3, ensure_ascii=False), flush=True)
    print("// firmas hist crit3:", json.dumps(firmas_info["hist_comun_crit3"], ensure_ascii=False), flush=True)
    print("// firmas hist crit2:", json.dumps(firmas_info["hist_comun_crit2"], ensure_ascii=False), flush=True)
    print("// firmas exclusivas fuera de crit3/crit2: crit3=%s crit2=%s"
          % (firmas_info["hist_crit3_exclusiva_fuera_de_crit3"],
             firmas_info["hist_crit2_exclusiva_fuera_de_crit2"]), flush=True)
    print("// firmas separador n_distinct:", json.dumps(firmas_info["separador_n_distinct_labels"], ensure_ascii=False), flush=True)
    print("// firma crit3[0]:", firmas_info["firma_exacta_primer_crit3"], flush=True)
    print("// firma crit2[0]:", firmas_info["firma_exacta_primer_crit2"], flush=True)
    print("// firma resto[0]:", firmas_info["firma_exacta_primer_resto"], flush=True)
    print("// m2:", json.dumps(m2_info, ensure_ascii=False), flush=True)
    print("// heldout:", json.dumps(prereg_heldout["candidato_523"], ensure_ascii=False), flush=True)
    print("// censo30 resumen:", json.dumps(censo_resumen, ensure_ascii=False), flush=True)
    for r in census:
        print("// censo30 %2d H2=%-10s H3=%-10s perm=%-5s rect=%-5s wc=%-5s star=%-5s beta=%2d sat_rect=%-5s sat_beta=%2d"
              % (r["orden"], r["H2"], r["H3"], r["perm3_invariante"],
                 r["rect_445"], r["wc_445"], r["star_445"], r["beta_445"],
                 r["rect_117"], r["beta_117"]), flush=True)
    print("// veredictos:", json.dumps(verdicts, ensure_ascii=False), flush=True)
    print("// reticulo:", json.dumps(perm3_table, ensure_ascii=False), flush=True)
    ok = (
        equiv_all_100 and diag_trivial and kernel_is_diag
        and iso_info["grafos_isomorfos_via_swap"]
        and censo_resumen["criterio_H2_trivial_o_full_C2^2"]
        and censo_resumen["criterio_mismo_en_117_sat"]
        and censo_resumen["rect_y_wc_consistentes_445_117"]
        and len(rect_rows) == 12 and len(fail_rows) == 18
        and len(rect_nonperm) == 6
        and firmas_info["hist_crit3_exclusiva_fuera_de_crit3"]
        and firmas_info["hist_crit2_exclusiva_fuera_de_crit2"]
        and diag_triv_523
        and all(v["delta_actua_trivial_en_forms"]
                for v in m2_info.values())
    )
    print("// ALL_CHECKS_PASSED" if ok else "// CHECKS_FAILED", flush=True)
    print("// escrito %s en %.2f s" % (OUT_JSON, time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
