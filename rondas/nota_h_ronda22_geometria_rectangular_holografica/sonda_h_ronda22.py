#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Ronda 22: geometria proyectiva de la incidencia bloque x orbita.

Hipotesis H_RECTANGULAR_SIMETRICO:
  Sobre R5/Z27 (445 HNF; 64 clases exactas; 324 bloques minimos R16), para
  todo subgrupo simetrico S^3 de U_9^3 (S=<g>, g=2,4,8; orden 6,3,2) aplicado
  por igual a las 3 coordenadas, cada componente conexa del grafo bipartito
  bloque x orbita es un K_(b,o) completo con peso de interseccion constante w.
  El defecto ciclico beta=E-V+C = suma (b-1)(o-1) mide la no-anidacion.
  Para S=U_9 (grupo completo) se especializa a bosque de estrellas beta=0.

Control falsador de frontera:
  Subgrupos asimetricos (S en una o dos columnas) rompen la rectangularidad y
  la constancia de pesos; se miden como testigos de fallo fuera de alcance.

Se evaluan universo 445 y estrato saturado 117 para los 6 grupos (3 simetricos
+ 3 controles/asesores).
"""

import itertools
import json
import os
import time
from collections import Counter, defaultdict, deque

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_JSON = os.path.join(HERE, "resultado_h_ronda22.json")
CLASES_JSON = os.path.join(HERE, "clases_r16_445.json")

GROUPS = [
    ("sim_full_S_ord6", "symmetric", 2),
    ("sim_S_ord3", "symmetric", 4),
    ("sim_S_ord2", "symmetric", 8),
    ("ctrl_diagonal_ord6", "diagonal", 2),
    ("asym_col0_ord6", "col0", 2),
    ("asym_pair01_simul_ord6", "pair01_simul", 2),
]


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


def neighbors(H, kind, g, q, m):
    out = []
    if kind == "symmetric":
        for j in range(m):
            v = [1] * m
            v[j] = g
            out.append(scaled_hnf(H, q, v, m))
    elif kind == "col0":
        v = [1] * m
        v[0] = g
        out.append(scaled_hnf(H, q, v, m))
    elif kind in ("diagonal", "pair01_simul"):
        v = [1] * m
        if kind == "diagonal":
            v = [g] * m
        else:
            v[0] = g
            v[1] = g
        out.append(scaled_hnf(H, q, v, m))
    else:
        raise ValueError(kind)
    return out


def orbits_of(forms, kind, g, q, m):
    unseen = set(forms)
    orbits = []
    while unseen:
        start = min(unseen)
        dq = deque([start])
        comp = {start}
        unseen.remove(start)
        while dq:
            H = dq.popleft()
            for Ht in neighbors(H, kind, g, q, m):
                if Ht not in comp:
                    comp.add(Ht)
                    unseen.remove(Ht)
                    dq.append(Ht)
        orbits.append(comp)
    orbits.sort(key=lambda c: (len(c), min(c)))
    orbit_of = {}
    for oi, comp in enumerate(orbits):
        for H in comp:
            orbit_of[H] = oi
    return orbits, orbit_of


def import_blocks(forms, cj):
    class_of = {}
    for c in cj["classes"]:
        for H in c["members"]:
            Ht = tuple(tuple(int(x) for x in row) for row in H)
            class_of[Ht] = c["label"]
    if set(class_of) != set(forms):
        raise RuntimeError("clases_r16_445 no coincide con las formas R5")
    units = [1, 2, 4, 5, 7, 8]
    triples = list(itertools.product(units, repeat=3))
    sig_groups = defaultdict(list)
    for H in forms:
        sig = tuple(class_of[scaled_hnf(H, 9, list(u), 3)] for u in triples)
        sig_groups[sig].append(H)
    blocks = list(sig_groups.values())
    blocks.sort(key=lambda b: (len(b), min(b)))
    block_of = {}
    for bi, b in enumerate(blocks):
        for H in b:
            block_of[H] = bi
    return class_of, blocks, block_of


def incidence_stats(subset, block_of, blocks, orbit_of, orbits):
    edges = Counter((block_of[H], orbit_of[H]) for H in subset)
    blocks_sub = sorted({block_of[H] for H in subset})
    orbits_sub = sorted({orbit_of[H] for H in subset})
    bset = set(blocks_sub)
    oset = set(orbits_sub)
    adjB = defaultdict(set)
    adjO = defaultdict(set)
    for (bi, oi) in edges:
        adjB[bi].add(oi)
        adjO[oi].add(bi)
    # componentes conexas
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
        ws = []
        for bi in cb:
            for oi in adjB[bi]:
                if oi in co:
                    ws.append(edges[(bi, oi)])
        b, o, w = len(cb), len(co), sum(ws)
        e_comp = len(ws)
        complete = (e_comp == b * o)
        weight_const = (min(ws) == max(ws)) if ws else False
        beta_comp = e_comp - (b + o) + 1
        components.append({
            "b": b, "o": o, "edges": e_comp, "weight_sum": w,
            "weight_min": min(ws) if ws else None,
            "weight_max": max(ws) if ws else None,
            "weight_const": weight_const,
            "complete_bipartite": complete,
            "star": min(b, o) == 1,
            "beta": beta_comp,
        })
    V = len(blocks_sub) + len(orbits_sub)
    E = len(edges)
    C = len(components)
    beta = E - V + C
    poly = sum((c["b"] - 1) * (c["o"] - 1) for c in components)
    types = Counter((c["b"], c["o"], c["weight_min"] if c["weight_const"] else "mixed")
                    for c in components)
    nonstar = [c for c in components if not c["star"]]
    all_rectangular = all(c["complete_bipartite"] and c["weight_const"]
                          for c in components)
    star_forest = all(c["star"] for c in components)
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
        "nonstar_components": nonstar,
        "component_types": {
            "K_%d_%d_w_%s" % (b, o, w): cnt
            for (b, o, w), cnt in sorted(types.items(), key=lambda x: str(x[0]))
        },
        "edge_weights": {str(k): v for k, v in sorted(Counter(edges.values()).items())},
        "sum_weights": sum(edges.values()),
    }


def main():
    t0 = time.time()
    forms = enumerate_forms(3, 2, 3)
    with open(CLASES_JSON) as f:
        cj = json.load(f)
    class_of, blocks, block_of = import_blocks(forms, cj)
    sat = set()
    for H in forms:
        dv, _ = valuaciones_minores(H, 3, 2, 3)
        if dv == (0, 0, 2):
            sat.add(H)
    subsets = {
        "universo_445": set(forms),
        "saturado_117": sat,
    }
    out = {}
    for label, kind, g in GROUPS:
        orb, orbit_of = orbits_of(forms, kind, g, 9, 3)
        # todas las orbitas son homogeneas en D_vis (verificado abajo)
        sat_orbit_ok = True
        for comp in orb:
            has_sat = any(H in sat for H in comp)
            has_non = any(H not in sat for H in comp)
            if has_sat and has_non:
                sat_orbit_ok = False
        out[label] = {
            "kind": kind,
            "generator": g,
            "n_orbits_total": len(orb),
            "n_orbits_sat": len({orbit_of[H] for H in sat}),
            "sat_orbits_homogeneous": sat_orbit_ok,
            "subsets": {},
        }
        for sub_name, sub in subsets.items():
            out[label]["subsets"][sub_name] = incidence_stats(
                sub, block_of, blocks, orbit_of, orb)

    # veredictos R22
    sim_labels = [l for l, k, _ in GROUPS if k == "symmetric"]
    sym_rect = all(out[l]["subsets"][s]["all_rectangular"]
                   for l in sim_labels for s in subsets)
    sym_weight = all(out[l]["subsets"][s]["all_weight_const"]
                     for l in sim_labels for s in subsets)
    sym_complete = all(out[l]["subsets"][s]["all_complete_bipartite"]
                       for l in sim_labels for s in subsets)
    sym_beta_poly = all(out[l]["subsets"][s]["beta_eq_poly"]
                        for l in sim_labels for s in subsets)
    full_star = (out["sim_full_S_ord6"]["subsets"]["universo_445"]["star_forest"]
                 and out["sim_full_S_ord6"]["subsets"]["saturado_117"]["star_forest"]
                 and out["sim_full_S_ord6"]["subsets"]["universo_445"]["beta"] == 0
                 and out["sim_full_S_ord6"]["subsets"]["saturado_117"]["beta"] == 0)
    asym_labels = ["asym_col0_ord6", "asym_pair01_simul_ord6"]
    asym_break = all(not out[l]["subsets"][s]["all_rectangular"]
                     for l in asym_labels for s in subsets)
    asym_break_weight = all(not out[l]["subsets"][s]["all_weight_const"]
                            for l in asym_labels for s in subsets)
    sat_homog = all(out[l]["sat_orbits_homogeneous"] for l, _, _ in GROUPS)

    verdicts = {
        "simetricos_rectangulares_todos": sym_rect,
        "simetricos_peso_constante_todos": sym_weight,
        "simetricos_completos_bipartitos_todos": sym_complete,
        "simetricos_beta_eq_suma_poligonal_todos": sym_beta_poly,
        "grupo_completo_bosque_estrellas_beta_0": full_star,
        "asimetricos_rompen_rectangularidad": asym_break,
        "asimetricos_rompen_peso_constante": asym_break_weight,
        "orbitas_homogeneas_Dvis_todos": sat_homog,
        "n_grupos": len(GROUPS),
    }

    result = {
        "meta": {
            "ronda": 22,
            "fecha": "2026-12-21",
            "tema": "H_RECTANGULAR_SIMETRICO: geometria proyectiva del grafo bloque x orbita; frontera asimetrica",
            "dependencias": [16, 18, 19, 20, 21],
            "entrada": "clases_r16_445.json (64 clases exactas R16)",
            "elapsed_s_total": None,
        },
        "HIPOTESIS_RECTANGULAR_SIMETRICO": {
            "enunciado": "En R5/Z27, para S=<g> subgrupo de U_9 y accion simetrica S^3 por columnas (g=2,4,8), cada componente conexa del grafo bipartito bloque x orbita es un K_(b,o) completo con peso de interseccion constante w. El defecto ciclico beta=E-V+C=sum (b-1)(o-1). Para S=U_9 el grafo es bosque de estrellas beta=0. Subgrupos asimetricos rompen la propiedad.",
            "grupos_evaluados": GROUPS,
        },
        "casos": out,
        "veredictos": verdicts,
    }
    result["meta"]["elapsed_s_total"] = round(time.time() - t0, 2)
    with open(OUT_JSON, "w") as f:
        json.dump(result, f, ensure_ascii=False, indent=1)

    for label, kind, g in GROUPS:
        o = out[label]
        for sub in subsets:
            s = o["subsets"][sub]
            print("// %-20s %-13s B=%d O=%d V=%d E=%d C=%d beta=%d rect=%s wc=%s star=%s"
                  % (label, sub, s["n_blocks"], s["n_orbits"], s["V"], s["E"],
                     s["C"], s["beta"], s["all_rectangular"], s["all_weight_const"],
                     s["star_forest"]), flush=True)
    print("// veredictos:", json.dumps(verdicts, ensure_ascii=False), flush=True)
    ok = (sym_rect and sym_weight and sym_complete and sym_beta_poly
          and full_star and asym_break and asym_break_weight and sat_homog)
    print("// ALL_CHECKS_PASSED" if ok else "// CHECKS_FAILED", flush=True)
    print("// escrito %s en %.2f s" % (OUT_JSON, time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
