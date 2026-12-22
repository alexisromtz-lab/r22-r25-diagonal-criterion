#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Sonda H_SNF_TRUNCADA (ronda 5, pestaña 8).

Objetivos:
  1) Verificar el ModuleOps HNF contra las tablas selladas de la ronda 4.
  2) R^5 (Z/27): falsador limpio con perfil y D3 fijos, D2 in {1,2,3}.
  3) R^6 (Z/8, matriz de parametros 4x4): Familias controladas que aislan
     D2, D3 y D4 con perfil fijo y el resto de D_k fijos.
  4) Invariancia por partes unitarias (2 vs 6 en Z/8; 4 vs 12 en Z/16).
  5) Falsificador de la conjetura "SNF truncada + perfil determina la tabla":
     dos matrices 4x4 en Z/8 con mismo perfil y mismos D_k^vis pero distinta
     HNF de filas mod pi^(e-1)=4 -> tablas distintas.
     Control: dos matrices con misma HNF de filas mod 4 -> misma tabla.
  6) Chequeo de invariancia GL_4(Z/4) (levantada a Z/8).

Todo en Python puro (int/Fraction); sin dependencias externas.
"""
import hashlib
import itertools
import json
import sys
import time

sys.path.insert(0, ".")
import verificador_h_unif as V
from module_ops_hnf import FastModuleOps, row_hnf


# ---------- utilidades aritmeticas / de perfil ----------

def json_key(obj):
    return json.dumps(obj, sort_keys=True, ensure_ascii=False)


def sha256_str(s):
    return hashlib.sha256(s.encode("utf-8")).hexdigest()


def val_full(R, x):
    x %= R.n
    if x == 0:
        return R.e
    v = 0
    while x % R.p == 0:
        x //= R.p
        v += 1
    return v


def val_trunc(R, x):
    if isinstance(R, V.ZMod):
        x %= R.n
        if x == 0:
            return R.e - 1
        v = 0
        while x % R.p == 0:
            x //= R.p
            v += 1
        return min(v, R.e - 1)
    raise TypeError("val_trunc solo para ZMod")


def vstar(R, vec):
    return min(val_trunc(R, x) for x in vec)


def vdiff(R, u, v):
    return min(val_trunc(R, R.add(a, R.neg(b))) for a, b in zip(u, v))


def profile(R, phis):
    out = [vstar(R, p) for p in phis]
    for i in range(len(phis)):
        for j in range(i + 1, len(phis)):
            out.append(vdiff(R, phis[i], phis[j]))
    return tuple(out)


def det_int(mat):
    n = len(mat)
    if n == 1:
        return mat[0][0]
    if n == 2:
        return mat[0][0] * mat[1][1] - mat[0][1] * mat[1][0]
    total = 0
    for j in range(n):
        sub = [row[:j] + row[j + 1:] for row in mat[1:]]
        total += ((-1) ** j) * mat[0][j] * det_int(sub)
    return total


def determinantal_valuations(R, vectors):
    """vectors: columnas (phis) de longitud n. D_1,...,D_m valuaciones de
    los ideales determinantes (gcd de menores k x k)."""
    m = len(vectors)
    n = len(vectors[0])
    D = []
    for k in range(1, m + 1):
        vals = []
        for rows in itertools.combinations(range(n), k):
            for cols in itertools.combinations(range(m), k):
                mat = [[vectors[c][r] for c in cols] for r in rows]
                vals.append(val_full(R, det_int(mat)))
        D.append(min(vals))
    alphas = [D[0]] + [D[i] - D[i - 1] for i in range(1, len(D))]
    return D, alphas


def F_d(R, d):
    g = [R.zero] * d
    g[d - 1] = R.one
    return tuple(g)


def S_phi_d_plain(R, d, phi):
    g1 = [R.zero] * d
    for i, x in enumerate(phi):
        g1[i] = R.mul(R.pi, x)
    g1[d - 1] = R.one
    g2 = [R.zero] * d
    g2[d - 2] = R.pi
    return [tuple(g1), tuple(g2)]


def canonical_sig(tab):
    colon_sizes = {k: len(v) for k, v in sorted(tab["colon"].items())}
    return json_key({
        "n": tab["n"],
        "sizes": tab["sizes"],
        "sum": tab["sum"],
        "cap": tab["cap"],
        "pi": tab["pi"],
        "colon_sizes": colon_sizes,
    })


def columns_from_rows(M):
    rows = len(M)
    cols = len(M[0])
    return [tuple(M[r][c] for r in range(rows)) for c in range(cols)]


def mod_level_row_hnf(R, phis):
    """HNF de filas de la matriz de parametros (coords x phis) modulo
    level = p^(e-1); devuelve tuplas int."""
    if not phis:
        return []
    cols = len(phis)
    rows_coords = len(phis[0])
    level = R.p ** (R.e - 1)
    rows = [[phis[c][r] % level for c in range(cols)]
            for r in range(rows_coords)]
    I = [[level if i == j else 0 for j in range(cols)] for i in range(cols)]
    return [list(r) for r in row_hnf(rows + I, cols)]


def run_case(R, d, phis):
    ops = FastModuleOps(R, d)
    F = ops.generated([F_d(R, d)])
    mods = [F] + [ops.generated(S_phi_d_plain(R, d, p)) for p in phis]
    t0 = time.time()
    tab, _ = ops.closure(mods)
    dt = time.time() - t0
    D, alpha = determinantal_valuations(R, phis)
    prof = profile(R, phis)
    key = json_key(tab)
    sig = canonical_sig(tab)
    return {
        "_key": key,
        "ring": R.name,
        "d": d,
        "phis": [list(p) for p in phis],
        "profile": list(prof),
        "determinantal_D": D,
        "snf_alpha": alpha,
        "D_vis_cap_e_minus_1": [min(x, R.e - 1) for x in D],
        "mod_level_row_hnf": mod_level_row_hnf(R, phis),
        "n_modules": tab["n"],
        "sizes": tab["sizes"],
        "table_sha256": sha256_str(key),
        "canonical_sig_sha256": sha256_str(sig),
        "elapsed_s": round(dt, 3),
    }


def clean(obj):
    if isinstance(obj, dict):
        return {k: clean(v) for k, v in obj.items() if not k.startswith("_")}
    if isinstance(obj, list):
        return [clean(x) for x in obj]
    return obj


def summarize_group(rows):
    names = list(rows)
    keys = {n: rows[n]["_key"] for n in names}
    sigs = {n: rows[n]["canonical_sig_sha256"] for n in names}
    profs = {n: tuple(rows[n]["profile"]) for n in names}
    dvis = {n: tuple(rows[n]["D_vis_cap_e_minus_1"]) for n in names}
    return {
        "all_same_profile": len(set(profs.values())) == 1,
        "all_same_D_vis": len(set(dvis.values())) == 1,
        "profiles": {n: list(v) for n, v in profs.items()},
        "D_vis": {n: list(v) for n, v in dvis.items()},
        "pairwise_same_table": {
            f"{a}|{b}": keys[a] == keys[b]
            for i, a in enumerate(names) for b in names[i + 1:]
        },
        "pairwise_same_sig": {
            f"{a}|{b}": sigs[a] == sigs[b]
            for i, a in enumerate(names) for b in names[i + 1:]
        },
    }


# ---------- familias ----------

def case_round4():
    out = {}
    cases = [
        (V.ZMod(2, 3), 5, [
            ("B_D1", [(1, 0, 0), (3, 0, 0), (2, 2, 0)]),
            ("B_D2", [(1, 0, 0), (3, 0, 0), (2, 4, 0)]),
            ("B_D3", [(1, 0, 0), (3, 0, 0), (2, 0, 0)]),
        ], "R5_Z8"),
        (V.ZMod(2, 4), 5, [
            ("C_D2", [(1, 0, 0), (3, 0, 0), (2, 4, 0)]),
            ("C_D3", [(1, 0, 0), (3, 0, 0), (2, 8, 0)]),
            ("C_D4", [(1, 0, 0), (3, 0, 0), (2, 0, 0)]),
        ], "R5_Z16"),
    ]
    for R, d, cs, group in cases:
        out[group] = {}
        for name, phis in cs:
            out[group][name] = run_case(R, d, phis)
    try:
        with open("resultado_h_snf_plucker.json", encoding="utf-8") as fh:
            old = json.load(fh)
        checks = {}
        for group in ("R5_Z8", "R5_Z16"):
            for name in out[group]:
                rec = out[group][name]
                oldcase = old[group]["cases"][name]
                checks[f"{group}:{name}"] = {
                    "n_match": rec["n_modules"] == oldcase["n_modules"],
                    "sizes_match": rec["sizes"] == oldcase["sizes"],
                    "sig_match": (rec["canonical_sig_sha256"] ==
                                  sha256_str(oldcase["canonical_sig"]))
                    if "canonical_sig" in oldcase else None,
                }
        out["validation_vs_round4_json"] = checks
    except FileNotFoundError:
        out["validation_vs_round4_json"] = "resultado_h_snf_plucker.json ausente"
    return out


def case_r5_z27():
    R = V.ZMod(3, 3)
    cases = [
        ("D2_v1", [(1, 0, 0), (4, 0, 0), (3, 3, 0)]),
        ("D2_v2", [(1, 0, 0), (4, 0, 0), (3, 9, 0)]),
        ("D2_v3", [(1, 0, 0), (4, 0, 0), (3, 0, 0)]),
    ]
    rows = {}
    for name, phis in cases:
        rows[name] = run_case(R, 5, phis)
    return {"cases": rows, "summary": summarize_group(rows),
            "prediction": "D2=1 separa; D2>=2 colapsa (cap e-1=2)"}


def case_r6_z8_controlled():
    R = V.ZMod(2, 3)
    d = 6
    families = {
        "D2_var": [
            ("D2_v1", [(1, 0, 0, 0), (3, 0, 0, 0), (2, 2, 0, 0), (0, 0, 4, 0)]),
            ("D2_v2", [(1, 0, 0, 0), (3, 0, 0, 0), (2, 4, 0, 0), (0, 0, 4, 0)]),
            ("D2_v3", [(1, 0, 0, 0), (3, 0, 0, 0), (2, 0, 0, 0), (0, 0, 4, 0)]),
        ],
        "D3_var": [
            ("D3_v1", [(1, 0, 0, 0), (3, 1, 0, 0), (2, 0, 2, 0), (0, 0, 0, 0)]),
            ("D3_v2", [(1, 0, 0, 0), (3, 1, 0, 0), (2, 0, 4, 0), (0, 0, 0, 0)]),
            ("D3_v3", [(1, 0, 0, 0), (3, 1, 0, 0), (2, 0, 0, 0), (0, 0, 0, 0)]),
        ],
        "D4_var": [
            ("D4_v1", [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (2, 0, 0, 2)]),
            ("D4_v2", [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (2, 0, 0, 4)]),
            ("D4_v3", [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (2, 0, 0, 0)]),
        ],
    }
    out = {}
    for fam, cases in families.items():
        rows = {}
        for name, phis in cases:
            rows[name] = run_case(R, d, phis)
        out[fam] = {"cases": rows, "summary": summarize_group(rows)}
    return out


def case_unit_invariance():
    tests = [
        ("R5_Z8_t2_vs_t6", V.ZMod(2, 3), 5,
         ("t2", [(1, 0, 0), (3, 0, 0), (2, 2, 0)]),
         ("t6", [(1, 0, 0), (3, 0, 0), (2, 6, 0)])),
        ("R5_Z16_t4_vs_t12", V.ZMod(2, 4), 5,
         ("t4", [(1, 0, 0), (3, 0, 0), (2, 4, 0)]),
         ("t12", [(1, 0, 0), (3, 0, 0), (2, 12, 0)])),
        ("R6_Z8_D2_t2_vs_t6", V.ZMod(2, 3), 6,
         ("t2", [(1, 0, 0, 0), (3, 0, 0, 0), (2, 2, 0, 0), (0, 0, 4, 0)]),
         ("t6", [(1, 0, 0, 0), (3, 0, 0, 0), (2, 6, 0, 0), (0, 0, 4, 0)])),
        ("R6_Z8_D3_t2_vs_t6", V.ZMod(2, 3), 6,
         ("t2", [(1, 0, 0, 0), (3, 1, 0, 0), (2, 0, 2, 0), (0, 0, 0, 0)]),
         ("t6", [(1, 0, 0, 0), (3, 1, 0, 0), (2, 0, 6, 0), (0, 0, 0, 0)])),
    ]
    out = {}
    for label, R, d, ca, cb in tests:
        ra = run_case(R, d, ca[1])
        rb = run_case(R, d, cb[1])
        out[label] = {
            "cases": {ca[0]: ra, cb[0]: rb},
            "same_profile": ra["profile"] == rb["profile"],
            "same_D_vis": ra["D_vis_cap_e_minus_1"] == rb["D_vis_cap_e_minus_1"],
            "same_table": ra["_key"] == rb["_key"],
        }
    return out


def case_extra_invariant():
    R = V.ZMod(2, 3)
    d = 6
    pair1 = [
        [[2, 4, 0, 0], [5, 2, 7, 0], [4, 5, 1, 1], [0, 4, 7, 0]],
        [[6, 4, 0, 0], [5, 2, 3, 0], [4, 3, 5, 5], [0, 4, 3, 0]],
    ]
    pair2 = [
        [[0, 0, 0, 2], [0, 0, 0, 5], [2, 7, 5, 2], [4, 0, 4, 2]],
        [[0, 0, 0, 2], [0, 0, 0, 3], [2, 5, 7, 6], [4, 0, 4, 6]],
    ]
    out = {}
    for label, Ms in (("falsifier_pair1", pair1), ("control_pair2", pair2)):
        rows = {}
        for idx, M in enumerate(Ms):
            phis = columns_from_rows(M)
            rows[f"M{idx}"] = run_case(R, d, phis)
        out[label] = {"cases": rows, "summary": summarize_group(rows),
                      "mod4_row_hnf_equal":
                          rows["M0"]["mod_level_row_hnf"] ==
                          rows["M1"]["mod_level_row_hnf"]}
    # GL_4(Z/4) invariance sobre pair2 M0 con U no trivial (det 1)
    U = [[1, 2, 0, 0], [0, 1, 0, 0], [0, 1, 1, 0], [0, 0, 0, 1]]
    M0 = pair2[0]
    MU = [[sum(U[r][t] * M0[t][c] for t in range(4)) % 4 for c in range(4)]
          for r in range(4)]
    r_gl = run_case(R, d, columns_from_rows(MU))
    r_base = out["control_pair2"]["cases"]["M0"]
    out["GL4_Z4_invariance"] = {
        "U_mod4": U,
        "transformed_matrix_mod4": MU,
        "base": r_base,
        "transformed": r_gl,
        "same_table": r_base["_key"] == r_gl["_key"],
        "same_profile": r_base["profile"] == r_gl["profile"],
    }
    return out


def main():
    t0 = time.time()
    out = {"meta": {
        "ronda": 5,
        "pestana": 8,
        "fecha": "2026-12-18",
        "descripcion": "H_SNF_TRUNCADA + falsificador de suficiencia de D_k^vis",
        "nota": ("ModuleOps HNF entero (reticulo + dual) validado contra "
                 "tablas selladas ronda 4."),
    }}
    out["round4_validation"] = case_round4()
    print("round4:", json.dumps(
        clean(out["round4_validation"]).get("validation_vs_round4_json"),
        ensure_ascii=False, sort_keys=True), flush=True)

    out["R5_Z27"] = case_r5_z27()
    print("R5_Z27:", json.dumps(out["R5_Z27"]["summary"],
                                ensure_ascii=False, sort_keys=True), flush=True)
    for n, r in out["R5_Z27"]["cases"].items():
        print("  ", n, "D", r["determinantal_D"], "Dvis",
              r["D_vis_cap_e_minus_1"], "n", r["n_modules"], flush=True)

    out["R6_Z8_controlled"] = case_r6_z8_controlled()
    for fam, block in out["R6_Z8_controlled"].items():
        print("R6_Z8", fam, json.dumps(block["summary"],
                                       ensure_ascii=False, sort_keys=True),
              flush=True)
        for n, r in block["cases"].items():
            print("  ", n, "D", r["determinantal_D"], "Dvis",
                  r["D_vis_cap_e_minus_1"], "n", r["n_modules"], flush=True)

    out["unit_invariance"] = case_unit_invariance()
    print("unit_invariance:", json.dumps(
        {k: {kk: vv for kk, vv in v.items() if kk != "cases"}
         for k, v in out["unit_invariance"].items()},
        ensure_ascii=False, sort_keys=True), flush=True)

    out["R6_Z8_extra_invariant"] = case_extra_invariant()
    for label in ("falsifier_pair1", "control_pair2"):
        print(label, json.dumps(
            out["R6_Z8_extra_invariant"][label]["summary"],
            ensure_ascii=False, sort_keys=True), flush=True)
        for n, r in out["R6_Z8_extra_invariant"][label]["cases"].items():
            print("  ", n, "D", r["determinantal_D"], "Dvis",
                  r["D_vis_cap_e_minus_1"], "n", r["n_modules"],
                  "HNFmod4", r["mod_level_row_hnf"], flush=True)
    print("GL4:", json.dumps({
        "same_table": out["R6_Z8_extra_invariant"]["GL4_Z4_invariance"]["same_table"],
        "same_profile": out["R6_Z8_extra_invariant"]["GL4_Z4_invariance"]["same_profile"],
    }, ensure_ascii=False, sort_keys=True), flush=True)

    out["conclusions"] = {
        "H_SNF_TRUNCADA_weak": (
            "R5/Z27 confirma: con perfil y D3 fijos, D2=1 distinto de "
            "D2=2=D2=3 (cap e-1=2). En R6/Z8 las familias controladas "
            "separan D2^vis, D3^vis y D4^vis, y colapsan los niveles >= e-1."
        ),
        "H_SNF_TRUNCADA_falsified_strong": (
            "FALSO que perfil + SNF truncada (D_k^vis) determine la tabla: "
            "falsifier_pair1 tiene mismo perfil y mismo Dvis=(0,0,0,2) "
            "(D=(0,0,0,3)) pero distinta HNF de filas mod4 y tablas "
            "distintas (n=147 vs 119; sizes y sig distintos)."
        ),
        "refined_invariant": (
            "La tabla depende de la matriz de parametros mod pi^(e-1) "
            "(mod4 en Z/8), no solo de sus invariantes de Smith; la HNF de "
            "filas / forma de Howell mod pi^(e-1) separa pair1. Control "
            "pair2: misma HNF de filas mod4 -> misma tabla exacta."
        ),
        "mechanism": (
            "S_{phi + pi^(e-1)u} = S_phi porque pi*pi^(e-1)u = 0; por eso "
            "todo lo que excede el nivel e-1 colapsa. D_k^vis es solo la "
            "sombra de Smith/Fitting de la matriz truncada."
        ),
    }
    out["elapsed_total_s"] = round(time.time() - t0, 3)

    with open("resultado_h_snf_truncada.json", "w", encoding="utf-8") as fh:
        json.dump(clean(out), fh, ensure_ascii=False, sort_keys=True, indent=2)
    print("// resultado_h_snf_truncada.json escrito; total",
          out["elapsed_total_s"], "s", flush=True)


if __name__ == "__main__":
    main()
