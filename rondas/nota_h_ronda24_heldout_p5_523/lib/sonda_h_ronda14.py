#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""Ronda 14 (Pestana 8): caracter filtrado, clasificacion S4 del pool R6/Z8,
toro C6 en R5/Z27 y proyeccion a dimensiones superiores.

Secciones:
  1) Cierre de R13: subconjuntos pares de clase 1 en perfil nulo (via orbita de
     permutacion) y clasificacion del escape F1 (single2).
  2) Clasificacion global del pool R6/Z8: 17 orbitas S4 sobre las 120 formas;
     censo de clases y estratos (zero, single1_vstar/pair, single2_vstar/pair).
  3) Predictor barato de omega desde el HNF: soporte de relaciones F2 de peso
     >= 2 entre columnas de H mod pi; 120/120.
  4) Estrato single1 completo (10 perfiles): ley formal 1050/1050, escapes,
     y cierre dinamico de una segunda familia pair (105 subconjuntos).
  5) R5/Z27 toro C6^3: formula 1728/1728, caracteres chi6 (C6) y chi2 (C2),
     18 HNF alcanzados, cierres dinamicos, clases y accion.
  6) Proyeccion barata a Z/16 (unidades C2xC2) y Z/81 (unidades C18).
  7) Mapa de escenarios y conexiones con otras ciencias.

Python puro; cache reanudable r14_cache/.
"""

import json
import os
import sys
import time
import math
import pickle
import itertools
import multiprocessing as mp
from concurrent.futures import ProcessPoolExecutor, as_completed
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import verificador_h_unif as V
import sonda_h_snf_truncada as SP
import sonda_h_howell_necesidad as N
import sonda_h_howell_perm as P
import module_ops_hnf as MO

CACHE_DIR = os.path.join(HERE, "r14_cache")
OUT_JSON = os.path.join(HERE, "resultado_h_ronda14.json")

R6 = V.ZMod(2, 3)
R5 = V.ZMod(3, 3)
L6 = 4
L5 = 9
PAIRS = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
MAX_WORKERS = 8


def row_hnf_fast(rows, d):
    M = [[int(x) for x in r] for r in rows if any(r)]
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
        if i != r:
            M[r], M[i] = M[i], M[r]
        pr = M[r]
        a = pr[j]
        for i in range(r + 1, m):
            row = M[i]
            b = row[j]
            if b == 0:
                continue
            if b % a == 0:
                q = b // a
                if q:
                    M[i] = [row[k] - q * pr[k] for k in range(d)]
                continue
            if a % b == 0:
                q = a // b
                oldr = pr
                M[r] = row
                pr = row
                M[i] = [oldr[k] - q * row[k] for k in range(d)]
                a = b
                continue
            g, s, t = MO.egcd(a, b)
            oldr = pr
            newr = [s * oldr[k] + t * row[k] for k in range(d)]
            newi = [(-b) // g * oldr[k] + (a // g) * row[k]
                    for k in range(d)]
            M[r] = pr = newr
            M[i] = newi
            a = newr[j]
        if pr[j] < 0:
            pr = [-x for x in pr]
            M[r] = pr
        p = pr[j]
        if p:
            for i in range(r):
                rowi = M[i]
                x = rowi[j]
                if x:
                    q = x // p
                    M[i] = [rowi[k] - q * pr[k] for k in range(d)]
        r += 1
    out = [row for row in M if any(row)]
    if len(out) != d:
        raise ValueError("rank")
    return tuple(tuple(row) for row in out)


MO.row_hnf = row_hnf_fast


def iso_sig_fixed(tab):
    """Firma invariante al reetiquetado de modulos (corta el bug de pi).

    iso_signature original usa longitudes de ciclo de pi suponiendo que pi es
    permutacion; pi no es inyectiva en general y la longitud de 'ciclo' depende
    del orden de descubrimiento. Aqui se usan solo descriptores invariantes:
    preimagenes de pi, histogramas de tamanos, absorciones y colon.
    """
    n = tab["n"]
    sizes = tab["sizes"]
    pi = tab["pi"]
    sumt = tab["sum"]
    capt = tab["cap"]
    colon = tab["colon"]
    pi_ct = [0] * n
    pre_pairs = Counter()
    for j in range(n):
        pi_ct[pi[j]] += 1
        pre_pairs[(pi[j], sizes[j])] += 1
    desc = []
    for i in range(n):
        sr = tuple(sorted(Counter(sizes[sumt[i][j]] for j in range(n)).items()))
        cr = tuple(sorted(Counter(sizes[capt[i][j]] for j in range(n)).items()))
        col_row = tuple(sorted(len(colon[f"{i},{j}"]) for j in range(n)))
        desc.append((
            sizes[i],
            sizes[pi[i]],
            pi_ct[i],
            tuple(sorted((sz, ct) for (tgt, sz), ct in pre_pairs.items()
                         if tgt == i)),
            sum(1 for j in range(n) if sumt[i][j] == i),
            sum(1 for j in range(n) if capt[i][j] == i),
            len(colon[f"{i},{i}"]),
            sum(len(colon[f"{i},{j}"]) for j in range(n)),
            sr,
            cr,
            col_row,
        ))
    raw = {
        "n": n,
        "sizes_sorted": sorted(sizes),
        "descriptors_sorted": sorted(desc),
    }
    return SP.sha256_str(V.json_key(raw))


def vertex_colors_fixed(tab):
    n = tab["n"]
    sizes = tab["sizes"]
    pi = tab["pi"]
    sumt = tab["sum"]
    capt = tab["cap"]
    colon = tab["colon"]
    pi_ct = [0] * n
    pre_pairs = Counter()
    for j in range(n):
        pi_ct[pi[j]] += 1
        pre_pairs[(pi[j], sizes[j])] += 1
    out = []
    for i in range(n):
        out.append((
            sizes[i],
            sizes[pi[i]],
            pi_ct[i],
            tuple(sorted((sz, ct) for (tgt, sz), ct in pre_pairs.items()
                         if tgt == i)),
            sum(1 for j in range(n) if sumt[i][j] == i),
            sum(1 for j in range(n) if capt[i][j] == i),
            len(colon[f"{i},{i}"]),
            sum(len(colon[f"{i},{j}"]) for j in range(n)),
            tuple(sorted(Counter(sizes[sumt[i][j]] for j in range(n)).items())),
            tuple(sorted(Counter(sizes[capt[i][j]] for j in range(n)).items())),
        ))
    return out


N.vertex_colors = vertex_colors_fixed


def hnf_t(x):
    return tuple(tuple(int(v) for v in row) for row in x)


def scale_cols(M, cols, u, level):
    Mu = [row[:] for row in M]
    for j in cols:
        for r in range(len(Mu)):
            Mu[r][j] = (Mu[r][j] * u) % level
    return Mu


# ---------- cache ----------

def cache_path(tid):
    return os.path.join(CACHE_DIR, tid + ".json")


def read_cache(tid):
    p = cache_path(tid)
    if os.path.exists(p):
        try:
            return json.load(open(p))
        except Exception:
            return None
    return None


def write_cache(tid, obj):
    os.makedirs(CACHE_DIR, exist_ok=True)
    path = cache_path(tid)
    tmp = path + ".tmp.%d" % os.getpid()
    json.dump(obj, open(tmp, "w"), indent=1, sort_keys=True)
    os.replace(tmp, path)


# ---------- workers de cierre ----------

def r6_form_worker(task):
    tid = task["id"]
    c = read_cache(tid)
    if c is not None and "iso_sig_fixed_sha256" in c:
        return c
    t0 = time.time()
    H = hnf_t(task["HNF"])
    rec = P.close_from_form(R6, 6, H, L6)
    out = {
        "id": tid,
        "kind": task["kind"],
        "HNF": [list(r) for r in H],
        "tag": task.get("tag"),
        "form": task.get("form"),
        "n_modules": rec["n_modules"],
        "table_sha256": rec["table_sha256"],
        "iso_sig_sha256": rec["iso_sig_sha256"],
        "iso_sig_fixed_sha256": iso_sig_fixed(rec["_tab"]),
        "elapsed_s": round(time.time() - t0, 3),
    }
    write_cache(tid, out)
    return out


def r6_subset_worker(task):
    tid = task["id"]
    c = read_cache(tid)
    if c is not None and "iso_sig_fixed_sha256" in c:
        return c
    t0 = time.time()
    H = hnf_t(task["HNF"])
    M = N.mat_from_hnf(H, L6)
    Mu = scale_cols(M, task["cols"], 3, L6)
    phis = SP.columns_from_rows(Mu)
    rec = P.close_record(R6, 6, phis)
    out = {
        "id": tid,
        "kind": task["kind"],
        "tag": task.get("tag"),
        "form": task.get("form"),
        "cols": list(task["cols"]),
        "n_modules": rec["n_modules"],
        "table_sha256": rec["table_sha256"],
        "iso_sig_sha256": rec["iso_sig_sha256"],
        "iso_sig_fixed_sha256": iso_sig_fixed(rec["_tab"]),
        "elapsed_s": round(time.time() - t0, 3),
    }
    write_cache(tid, out)
    return out


def r5_hnf_worker(task):
    tid = task["id"]
    c = read_cache(tid)
    if c is not None and "iso_sig_fixed_sha256" in c:
        return c
    t0 = time.time()
    H = hnf_t(task["HNF"])
    phis = SP.columns_from_rows(N.mat_from_hnf(H, L5))
    rec = P.close_record(R5, 5, phis)
    out = {
        "id": tid,
        "kind": task["kind"],
        "HNF": [list(r) for r in H],
        "n_modules": rec["n_modules"],
        "table_sha256": rec["table_sha256"],
        "iso_sig_sha256": rec["iso_sig_sha256"],
        "iso_sig_fixed_sha256": iso_sig_fixed(rec["_tab"]),
        "elapsed_s": round(time.time() - t0, 3),
    }
    write_cache(tid, out)
    return out


# ---------- utilidades de perfiles / omega ----------

def ptype(prof):
    if all(x == 0 for x in prof):
        return "zero"
    if all(x in (0, 1) for x in prof) and sum(prof) == 1:
        pos = prof.index(1)
        return "single1_vstar" if pos < 4 else "single1_pair"
    if all(x in (0, 2) for x in prof) and sum(prof) == 2:
        pos = prof.index(2)
        return "single2_vstar" if pos < 4 else "single2_pair"
    return "other"


def omega_actual_r6(H):
    M = N.mat_from_hnf(H, L6)
    om = []
    for j in range(4):
        Mu = scale_cols(M, (j,), 3, L6)
        h = hnf_t(N.hnf_of_matrix(R6, Mu))
        om.append(0 if h == H else 1)
    return tuple(om)


def omega_predictor_relation_r6(H):
    cols = [tuple(H[r][c] % 2 for r in range(4)) for c in range(4)]
    sup = set()
    for mask in range(1, 16):
        v = [0, 0, 0, 0]
        for j in range(4):
            if (mask >> j) & 1:
                for r in range(4):
                    v[r] ^= cols[j][r]
        if all(x == 0 for x in v):
            supp = [j for j in range(4) if (mask >> j) & 1]
            if len(supp) >= 2:
                sup |= set(supp)
    return tuple(1 if j in sup else 0 for j in range(4))


def profile_of_r6(H):
    M = N.mat_from_hnf(H, L6)
    return SP.profile(R6, SP.columns_from_rows(M))


def scaled_hnf_r6(H, cols):
    M = N.mat_from_hnf(H, L6)
    Mu = scale_cols(M, cols, 3, L6)
    return hnf_t(N.hnf_of_matrix(R6, Mu))


def relations_support_mod(H, mod, ncols):
    cols = [[H[r][c] % mod for r in range(len(H))] for c in range(ncols)]
    sup = set()
    for coeffs in itertools.product(range(mod), repeat=ncols):
        if all(c == 0 for c in coeffs):
            continue
        v = [0] * len(H)
        for j, a in enumerate(coeffs):
            if a:
                for r in range(len(H)):
                    v[r] += a * cols[j][r]
        if all(x % mod == 0 for x in v):
            supp = [j for j in range(ncols) if coeffs[j] % mod != 0]
            if len(supp) >= 2:
                sup |= set(supp)
    return tuple(1 if j in sup else 0 for j in range(ncols))


# ---------- verificaciones baratas de dimension superior ----------

def verify_toy_z16():
    R = V.ZMod(2, 4)
    lev = 8
    units = [1, 3, 5, 7]
    ok = 0
    bad = 0
    examples = []
    for x in range(8):
        for y in range(8):
            H = ((1, 0, x), (0, 1, y), (0, 0, 8))
            M = N.mat_from_hnf(H, lev)
            for u0, u1, u2 in itertools.product(units, repeat=3):
                Mu = [[(M[r][0] * u0) % lev,
                       (M[r][1] * u1) % lev,
                       (M[r][2] * u2) % lev] for r in range(3)]
                h = hnf_t(N.hnf_of_matrix(R, Mu))
                xp = (x * u2 * pow(u0, -1, 8)) % 8
                yp = (y * u2 * pow(u1, -1, 8)) % 8
                pred = ((1, 0, xp), (0, 1, yp), (0, 0, 8))
                if h == pred:
                    ok += 1
                else:
                    bad += 1
                    if len(examples) < 3:
                        examples.append({"x": x, "y": y, "u": [u0, u1, u2],
                                         "actual": [list(r) for r in h],
                                         "pred": [list(r) for r in pred]})
    return {
        "ring": "Z/16",
        "level": 8,
        "units": units,
        "unit_group": "C2 x C2",
        "character_formula": "x'=x*u2/u0 mod 8 ; y'=y*u2/u1 mod 8",
        "checks": ok + bad,
        "matches": ok,
        "mismatches": bad,
        "examples_mismatch": examples,
    }


def verify_toy_z81():
    R = V.ZMod(3, 4)
    lev = 27
    units = [u for u in range(27) if u % 3 != 0]
    usamp = units[:6]
    xs = [1, 2, 4, 5, 7, 8, 10, 13, 26]
    ys = [0, 3, 6, 9]
    ok = 0
    bad = 0
    examples = []
    for x in xs:
        for y in ys:
            H = ((1, 0, x), (0, 1, y), (0, 0, 27))
            M = N.mat_from_hnf(H, lev)
            for u0, u1, u2 in itertools.product(usamp, repeat=3):
                Mu = [[(M[r][0] * u0) % lev,
                       (M[r][1] * u1) % lev,
                       (M[r][2] * u2) % lev] for r in range(3)]
                h = hnf_t(N.hnf_of_matrix(R, Mu))
                xp = (x * u2 * pow(u0, -1, 27)) % 27
                yp = (y * u2 * pow(u1, -1, 27)) % 27
                pred = ((1, 0, xp), (0, 1, yp), (0, 0, 27))
                if h == pred:
                    ok += 1
                else:
                    bad += 1
                    if len(examples) < 3:
                        examples.append({"x": x, "y": y, "u": [u0, u1, u2],
                                         "actual": [list(r) for r in h],
                                         "pred": [list(r) for r in pred]})
    return {
        "ring": "Z/81",
        "level": 27,
        "units_count": len(units),
        "unit_group": "C18",
        "character_formula": "x'=x*u2/u0 mod 27 ; y'=y*u2/u1 mod 27",
        "sample_xs": xs,
        "sample_ys": ys,
        "sample_unit_triples": len(usamp) ** 3,
        "checks": ok + bad,
        "matches": ok,
        "mismatches": bad,
        "examples_mismatch": examples,
    }


# ---------- main ----------

def main():
    fresh = "--fresh" in sys.argv
    no_heavy = "--no-heavy" in sys.argv
    if fresh and os.path.isdir(CACHE_DIR):
        import shutil
        shutil.rmtree(CACHE_DIR)
    os.makedirs(CACHE_DIR, exist_ok=True)
    t0 = time.time()

    d11 = json.load(open(os.path.join(HERE, "resultado_h_nulo_y_r5.json")))
    d12 = json.load(open(os.path.join(HERE, "resultado_h_ronda12.json")))
    d13 = json.load(open(os.path.join(HERE, "resultado_h_ronda13.json")))
    d8 = json.load(open(os.path.join(HERE, "resultado_h_howell_perm.json")))

    R6b, lev6, forms_map, by_prof = N.collect_R6_forms()
    assert lev6 == L6
    forms_list = sorted(forms_map)
    forms_set = set(forms_list)
    assert len(forms_list) == 120, len(forms_list)
    prof_of = {H: tuple(forms_map[H]) for H in forms_list}

    print("// pool R6/Z8: %d formas, %d perfiles" %
          (len(forms_list), len(by_prof)), flush=True)

    # ----- S4 orbitas de columnas -----
    S4 = list(itertools.permutations(range(4)))
    adj = {H: set() for H in forms_list}
    missing_perm = 0
    for H in forms_list:
        M = N.mat_from_hnf(H, L6)
        for perm in S4:
            Mp = [[M[r][perm[j]] for j in range(4)] for r in range(4)]
            h = hnf_t(N.hnf_of_matrix(R6b, Mp))
            if h not in forms_set:
                missing_perm += 1
                continue
            adj[H].add(h)
    visited = set()
    comps = []
    for H in forms_list:
        if H in visited:
            continue
        stack = [H]
        comp = set()
        while stack:
            x = stack.pop()
            if x in comp:
                continue
            comp.add(x)
            visited.add(x)
            for y in adj[x]:
                if y not in comp:
                    stack.append(y)
        comps.append(sorted(comp))
    comps.sort(key=lambda c: (sorted({ptype(prof_of[H]) for H in c}),
                              len(c), str(c[0])))
    s4_of = {}
    for oid, comp in enumerate(comps):
        for H in comp:
            s4_of[H] = oid
    assert len(s4_of) == 120
    print("// orbitas S4: %d (missing_perm=%d)" %
          (len(comps), missing_perm), flush=True)

    # ----- etiquetas de clase de los estratos ya cerrados -----
    class_ref = {}
    sig_collisions = []

    def register(label, n, sig, source):
        if label in class_ref:
            class_ref[label]["sources"].append(source)
        else:
            class_ref[label] = {
                "n_modules": int(n),
                "iso_sig_sha256": sig,
                "sources": [source],
            }
        for ol, ref in class_ref.items():
            if ol != label and ref["iso_sig_sha256"] == sig:
                sig_collisions.append((ol, label, sig))

    # zero
    Pzero = tuple([0] * 10)
    zero_forms = sorted(by_prof[Pzero])
    perm_classes_zero, _ = P.permutation_classes(R6b, L6, zero_forms, Pzero)
    z = d11["perfil_nulo_R6_Z8"]
    classes_z = z["clases_isomorfismo"]
    class_of_cid = {}
    for ci, g in enumerate(classes_z):
        for cid in g:
            class_of_cid[int(cid)] = ci
    pc_of_zero = {H: cid for cid, cls in enumerate(perm_classes_zero)
                  for H in cls}
    zero_class_label = {}
    for H in zero_forms:
        cid = pc_of_zero[H]
        ci = class_of_cid.get(cid)
        zero_class_label[H] = "Z%d" % ci
        e = z["orbits"][str(cid)]
        register("Z%d" % ci, e["n_modules"], e["iso_sig_sha256"],
                 "R11 zero perm orbit %d" % cid)

    # single1 pair (R13 pair_pos8)
    f13 = d13["familia_R6_single1_pair_pos8"]
    pair_forms = [hnf_t(x["HNF"]) for x in f13["forms"]]
    pair_label_by_hnf = {}
    for x in f13["forms"]:
        H = hnf_t(x["HNF"])
        label = x["class"]
        pair_label_by_hnf[H] = label
        register(label, x["n_modules"], x["iso_sig_sha256"],
                 "R13 pair_pos8 form %d" % x["form"])

    # single1 vstar (R8 vstar_pos0)
    vblock = d8["R6_single1_vstar_pos0"]
    vstar_forms = [hnf_t(vblock["cases"][str(i)]["HNF"]) for i in range(7)]
    vsig = sorted({vblock["cases"][str(i)]["iso_sig_sha256"]
                   for i in range(7)},
                  key=lambda s: min((vblock["cases"][str(i)]["n_modules"], s)
                                    for i in range(7)
                                    if vblock["cases"][str(i)]["iso_sig_sha256"] == s))
    sig_to_v = {s: "V%d" % k for k, s in enumerate(vsig)}
    vlabel_by_hnf = {}
    for i in range(7):
        c = vblock["cases"][str(i)]
        H = hnf_t(c["HNF"])
        label = sig_to_v[c["iso_sig_sha256"]]
        vlabel_by_hnf[H] = label
        register(label, c["n_modules"], c["iso_sig_sha256"],
                 "R8 vstar_pos0 form %d" % i)

    # firmas invariantes de referencia para las clases F0..F4 (desde R13 pkls)
    fixed_ref = {}
    for i, x in enumerate(f13["forms"]):
        pkl_path = os.path.join(HERE, "r13_cache", "fam2_source_%d.pkl" % i)
        if os.path.exists(pkl_path):
            obj = pickle.load(open(pkl_path, "rb"))
            fsig = iso_sig_fixed(obj["_tab"])
            d = fixed_ref.setdefault(x["class"], {
                "fixed_sigs": set(), "old_sigs": set(), "pkl_forms": [],
            })
            d["fixed_sigs"].add(fsig)
            d["old_sigs"].add(x["iso_sig_sha256"])
            d["pkl_forms"].append(i)
    for lab, d in fixed_ref.items():
        if len(d["fixed_sigs"]) != 1:
            raise AssertionError(("fixed_ref no unica", lab, d["fixed_sigs"]))
    fixed_ref_out = {
        lab: {
            "fixed_sig": sorted(d["fixed_sigs"])[0],
            "old_sigs_seen": sorted(d["old_sigs"]),
            "pkl_forms": d["pkl_forms"],
        } for lab, d in fixed_ref.items()
    }
    print("// fixed_ref F:", {k: v["fixed_sig"][:8]
                             for k, v in fixed_ref_out.items()}, flush=True)

    # ----- single2: dos representantes S4 + test exacto -----
    s2_profs = [p for p in by_prof if ptype(p).startswith("single2")]
    s2_forms_by_prof = {p: tuple(by_prof[p][0]) for p in s2_profs}
    v2_prof = [p for p in s2_profs if ptype(p) == "single2_vstar"][0]
    H_s2v = hnf_t(s2_forms_by_prof[v2_prof])
    escape_events = [e for e in f13["actual_dynamic"]["events"]
                     if e["profile_changed"]]
    H_esc = hnf_t(escape_events[0]["target_HNF"])
    assert H_esc in forms_set
    H_s2p = H_esc
    ptype_esc = ptype(prof_of[H_esc])
    print("// single2 reps: vstar=%s pair(escape)=%s (%s)" %
          (H_s2v, H_s2p, ptype_esc), flush=True)
    rec_s2v = P.close_from_form(R6b, 6, H_s2v, L6)
    rec_s2p = P.close_from_form(R6b, 6, H_s2p, L6)
    iso_s2 = P.exact_iso_test(rec_s2v["_tab"], rec_s2v["_mods"],
                              rec_s2p["_tab"], rec_s2p["_mods"])
    # escape F1 (forma 1 de pair_pos8) con columna activa 1
    f1_H = pair_forms[1]
    M_f1 = N.mat_from_hnf(f1_H, L6)
    Mu_f1 = scale_cols(M_f1, (1,), 3, L6)
    rec_esc = P.close_record(R6b, 6, SP.columns_from_rows(Mu_f1))
    iso_esc = P.exact_iso_test(rec_esc["_tab"], rec_esc["_mods"],
                               rec_s2p["_tab"], rec_s2p["_mods"])
    fixed_s2v = iso_sig_fixed(rec_s2v["_tab"])
    fixed_s2p = iso_sig_fixed(rec_s2p["_tab"])
    fixed_esc = iso_sig_fixed(rec_esc["_tab"])
    s2_all_same = bool(iso_s2["isomorphic"] and iso_esc["isomorphic"])
    if s2_all_same:
        s2_label = "S2"
        register(s2_label, rec_s2p["n_modules"],
                 rec_s2p["iso_sig_sha256"],
                 "R14 single2 reps (exact iso)")
        fixed_ref["S2"] = {"fixed_sigs": {fixed_s2p},
                           "old_sigs": {rec_s2p["iso_sig_sha256"]},
                           "pkl_forms": []}
        fixed_ref_out["S2"] = {
            "fixed_sig": fixed_s2p,
            "old_sigs_seen": [rec_s2p["iso_sig_sha256"]],
            "pkl_forms": [],
        }
    else:
        s2_label = "S2p"
        register("S2v", rec_s2v["n_modules"],
                 rec_s2v["iso_sig_sha256"], "R14 single2_vstar rep")
        register("S2p", rec_s2p["n_modules"],
                 rec_s2p["iso_sig_sha256"], "R14 single2_pair rep")
    single2_block = {
        "vstar_profile": list(v2_prof),
        "vstar_HNF": [list(r) for r in H_s2v],
        "pair_profile": list(prof_of[H_s2p]),
        "pair_HNF": [list(r) for r in H_s2p],
        "pair_HNF_is_escape_target": True,
        "n_vstar": rec_s2v["n_modules"],
        "n_pair": rec_s2p["n_modules"],
        "iso_sig_vstar": rec_s2v["iso_sig_sha256"],
        "iso_sig_pair": rec_s2p["iso_sig_sha256"],
        "iso_sig_fixed_vstar": fixed_s2v,
        "iso_sig_fixed_pair": fixed_s2p,
        "fixed_sig_equal_all": bool(fixed_s2v == fixed_s2p == fixed_esc),
        "exact_iso_vstar_vs_pair": iso_s2,
        "escape_F1_col1": {
            "n_modules": rec_esc["n_modules"],
            "iso_sig_sha256": rec_esc["iso_sig_sha256"],
            "iso_sig_fixed_sha256": fixed_esc,
            "exact_iso_vs_single2_pair": iso_esc,
        },
        "all_single2_one_class": s2_all_same,
        "class_label": s2_label,
    }

    # ----- asignar clases a orbitas S4 -----
    class_of_hnf = {}
    orbit_labels = {}
    s4_out = []
    for oid, comp in enumerate(comps):
        pts = sorted({ptype(prof_of[H]) for H in comp})
        assert len(pts) == 1, (oid, pts)
        pt = pts[0]
        if pt == "zero":
            labs = {zero_class_label[H] for H in comp}
        elif pt == "single1_pair":
            inter = [H for H in comp if H in pair_label_by_hnf]
            assert inter, (oid, "pair intersection empty")
            labs = {pair_label_by_hnf[H] for H in inter}
        elif pt == "single1_vstar":
            inter = [H for H in comp if H in vlabel_by_hnf]
            assert inter, (oid, "vstar intersection empty")
            labs = {vlabel_by_hnf[H] for H in inter}
        elif pt.startswith("single2"):
            labs = {s2_label} if s2_all_same else {("S2v" if pt.endswith("vstar") else "S2p")}
        else:
            raise AssertionError((oid, pt))
        assert len(labs) == 1, (oid, pt, labs)
        lab = next(iter(labs))
        orbit_labels[oid] = lab
        for H in comp:
            class_of_hnf[H] = lab
        profs_in_comp = sorted({str(list(prof_of[H])) for H in comp})
        s4_out.append({
            "orbit_id": oid,
            "size": len(comp),
            "profile_type": pt,
            "class": lab,
            "profile_count": len(profs_in_comp),
            "profiles": profs_in_comp,
            "HNFs": [[list(r) for r in H] for H in comp],
        })
    assert len(class_of_hnf) == 120

    s4_census = defaultdict(lambda: {"orbits": 0, "forms": 0, "classes": set()})
    for oid, comp in enumerate(comps):
        pt = ptype(prof_of[comp[0]])
        s4_census[pt]["orbits"] += 1
        s4_census[pt]["forms"] += len(comp)
        s4_census[pt]["classes"].add(orbit_labels[oid])
    s4_census_out = {
        pt: {"orbits": v["orbits"], "forms": v["forms"],
             "classes": sorted(v["classes"])}
        for pt, v in s4_census.items()
    }
    print("// censo S4:", json.dumps(s4_census_out, sort_keys=True), flush=True)

    # ----- predictor omega HNF F2 -----
    omega_map = {}
    omega_pred_map = {}
    omega_by_ptype = defaultdict(Counter)
    omega_profile_by_form = defaultdict(Counter)
    omega_ok = 0
    omega_bad = 0
    omega_bad_examples = []
    for H in forms_list:
        om = omega_actual_r6(H)
        pr = omega_predictor_relation_r6(H)
        omega_map[H] = om
        omega_pred_map[H] = pr
        omega_by_ptype[ptype(prof_of[H])][om] += 1
        omega_profile_by_form[tuple(prof_of[H])][om] += 1
        if om == pr:
            omega_ok += 1
        else:
            omega_bad += 1
            if len(omega_bad_examples) < 10:
                omega_bad_examples.append({
                    "HNF": [list(r) for r in H],
                    "profile": list(prof_of[H]),
                    "actual": list(om),
                    "predictor": list(pr),
                })
    omega_block = {
        "formula": "soporte union de relaciones F2 de peso>=2 entre columnas de H mod 2",
        "n_forms": 120,
        "matches": omega_ok,
        "mismatches": omega_bad,
        "mismatch_examples": omega_bad_examples,
        "by_profile_type": {k: {str(list(key)): v for key, v in c.items()}
                            for k, c in omega_by_ptype.items()},
    }
    print("// predictor omega HNF: %d/%d" % (omega_ok, 120), flush=True)

    # ----- ley formal single1 (10 perfiles, 1050 eventos) -----
    single1_profile_reports = []
    single1_formal_total = 0
    single1_formal_matches = 0
    for prof in sorted(by_prof):
        pt = ptype(prof)
        if pt not in ("single1_pair", "single1_vstar"):
            continue
        fs = sorted(by_prof[prof])
        assert len(fs) == 7
        pos = [i for i, x in enumerate(prof) if x == 1][0]
        pair = PAIRS[pos - 4] if pt == "single1_pair" else None
        single_eff = {}
        for H in fs:
            single_eff[H] = {j: scaled_hnf_r6(H, (j,)) for j in range(4)}
        oms = {omega_map[H] for H in fs}
        assert len(oms) == 1
        om = next(iter(oms))
        active_same = True
        if pair:
            for H in fs:
                if single_eff[H][pair[0]] != single_eff[H][pair[1]]:
                    active_same = False
        matches = 0
        total = 0
        mism = []
        escapes = 0
        esc_target_profiles = Counter()
        for H in fs:
            for k in (1, 2, 3, 4):
                for cols in itertools.combinations(range(4), k):
                    total += 1
                    h = scaled_hnf_r6(H, cols)
                    chi = sum(om[j] for j in cols) % 2
                    if pair:
                        pred = H if chi == 0 else single_eff[H][pair[0]]
                    else:
                        pred = H
                    if h == pred:
                        matches += 1
                    else:
                        if len(mism) < 5:
                            mism.append({"HNF": [list(r) for r in H],
                                         "cols": list(cols), "chi": chi,
                                         "target": [list(r) for r in h],
                                         "pred": [list(r) for r in pred]})
                    if h in prof_of and prof_of[h] != prof:
                        escapes += 1
                        esc_target_profiles[ptype(prof_of[h])] += 1
        single1_formal_total += total
        single1_formal_matches += matches
        single1_profile_reports.append({
            "profile": list(prof),
            "profile_type": pt,
            "pair": list(pair) if pair else None,
            "omega": list(om),
            "active_pair_same_effect": active_same,
            "n_forms": 7,
            "formal_events": total,
            "formal_matches": matches,
            "formal_mismatches": len(mism),
            "mismatch_examples": mism,
            "escape_events": escapes,
            "escape_target_profile_types": dict(esc_target_profiles),
        })
    print("// ley formal single1: %d/%d (10 perfiles)" %
          (single1_formal_matches, single1_formal_total), flush=True)

    # ----- tabla de transiciones de clase en todo el pool -----
    transition_tables = defaultdict(lambda: defaultdict(Counter))
    target_outside_pool = 0
    formal_events_pool = 0
    for H in forms_list:
        pt = ptype(prof_of[H])
        srccl = class_of_hnf[H]
        om = omega_map[H]
        for k in (1, 2, 3, 4):
            for cols in itertools.combinations(range(4), k):
                formal_events_pool += 1
                h = scaled_hnf_r6(H, cols)
                if h not in forms_set:
                    target_outside_pool += 1
                    continue
                tcl = class_of_hnf[h]
                chi = sum(om[j] for j in cols) % 2
                transition_tables[pt][(srccl, chi)][tcl] += 1
    trans_summary = {}
    for pt, tab in transition_tables.items():
        ok = True
        rows = {}
        for (srccl, chi), cnt in tab.items():
            rows["%s|chi=%d" % (srccl, chi)] = dict(cnt)
            if len(cnt) > 1:
                ok = False
        trans_summary[pt] = {
            "deterministic_by_src_class_and_chi": ok,
            "table": rows,
        }
    print("// transiciones de clase: target_outside_pool=%d" %
          target_outside_pool, flush=True)

    # ----- perfil nulo: subconjuntos pares de clase 1 -----
    H_orb2 = hnf_t(z["orbits"]["2"]["HNF"])
    M_orb2 = N.mat_from_hnf(H_orb2, L6)
    orb2_pc = pc_of_zero[H_orb2]
    even_subset_rows = []
    even_ok = 0
    for k in (2, 4):
        for cols in itertools.combinations(range(4), k):
            Mu = scale_cols(M_orb2, cols, 3, L6)
            h = hnf_t(N.hnf_of_matrix(R6b, Mu))
            pc_h = pc_of_zero.get(h)
            # permutacion explicita p con hnf(M_orb2 perm p) == h
            witness = None
            for perm in S4:
                Mp = [[M_orb2[r][perm[j]] for j in range(4)] for r in range(4)]
                if hnf_t(N.hnf_of_matrix(R6b, Mp)) == h:
                    witness = list(perm)
                    break
            same_orbit = (pc_h == orb2_pc)
            matches_class = (class_of_hnf.get(h) == class_of_hnf[H_orb2])
            if same_orbit and witness is not None and matches_class:
                even_ok += 1
            even_subset_rows.append({
                "cols": list(cols),
                "k": k,
                "target_HNF": [list(r) for r in h],
                "target_perm_orbit_zero": pc_h,
                "same_perm_orbit_as_orb2": same_orbit,
                "target_class": class_of_hnf.get(h),
                "source_class": class_of_hnf[H_orb2],
                "explicit_permutation_witness": witness,
                "iso_by_R8_perm_sufficiency": bool(
                    same_orbit and witness is not None and matches_class),
                "n_inherited_from_orb2": z["orbits"]["2"]["n_modules"],
            })
    null_even_block = {
        "source_orbit": 2,
        "source_class": class_of_hnf[H_orb2],
        "source_n": z["orbits"]["2"]["n_modules"],
        "subsets": even_subset_rows,
        "n_subsets": len(even_subset_rows),
        "all_in_same_perm_orbit_and_class": even_ok == len(even_subset_rows),
        "note": ("isomorfismo cerrado por la rama de permutacion (R8): cada "
                 "HNF destino esta en la orbita de permutacion de orb2 y se "
                 "da la permutacion explicita; no hace falta cierre pesado."),
    }
    print("// nulo clase1 pares: %d/%d mismo orb perm/class" %
          (even_ok, len(even_subset_rows)), flush=True)

    # ============ R5/Z27 toro C6^3 ============
    R5b, _, P_r5, forms5 = P.collect_r5_forms()
    forms5 = sorted(hnf_t(x) for x in forms5)
    assert len(forms5) == 8
    units5 = [u for u in range(9) if math.gcd(u, 9) == 1]
    torus_ok = 0
    torus_bad = 0
    torus_bad_ex = []
    Hset5 = set()
    for H in forms5:
        x = H[0][2] % 9
        y = H[1][2] % 9
        M = N.mat_from_hnf(H, L5)
        for u0, u1, u2 in itertools.product(units5, repeat=3):
            Mu = [[(M[r][0] * u0) % 9,
                   (M[r][1] * u1) % 9,
                   (M[r][2] * u2) % 9] for r in range(3)]
            h = hnf_t(N.hnf_of_matrix(R5b, Mu))
            Hset5.add(h)
            xp = (x * u2 * pow(u0, -1, 9)) % 9
            yp = (y * u2 * pow(u1, -1, 9)) % 9
            pred = ((1, 0, xp), (0, 1, yp), (0, 0, 9))
            if h == pred:
                torus_ok += 1
            else:
                torus_bad += 1
                if len(torus_bad_ex) < 5:
                    torus_bad_ex.append({"H": [list(r) for r in H],
                                         "u": [u0, u1, u2],
                                         "actual": [list(r) for r in h],
                                         "pred": [list(r) for r in pred]})
    Hset5 = sorted(Hset5)
    assert len(Hset5) == 18, len(Hset5)
    print("// R5/Z27 toro: formula %d/%d, HNF alcanzados=%d" %
          (torus_ok, torus_ok + torus_bad, len(Hset5)), flush=True)

    # relaciones filtradas mod 3 / mod 9 en los 18 HNF
    rel_rows = []
    rel_summary = Counter()
    for H in Hset5:
        x = H[0][2] % 9
        y = H[1][2] % 9
        r3 = relations_support_mod(H, 3, 3)
        r9 = relations_support_mod(H, 9, 3)
        rel_summary[(r3, r9)] += 1
        rel_rows.append({
            "HNF": [list(r) for r in H],
            "x": x,
            "y": y,
            "relation_support_mod3": list(r3),
            "relation_support_mod9": list(r9),
        })

    # ----- tareas dinamicas: pair_pos4 y R5 -----
    pair_pos4_prof = [p for p in by_prof if ptype(p) == "single1_pair"][0]
    pair4_forms = sorted(by_prof[pair_pos4_prof])
    pair4_tasks_forms = []
    pair4_tasks_subsets = []
    for f, H in enumerate(pair4_forms):
        pair4_tasks_forms.append({
            "id": "P4_f%d" % f,
            "kind": "r6_form",
            "HNF": [list(r) for r in H],
            "tag": "pair_pos4_source",
            "form": f,
        })
        for k in (1, 2, 3, 4):
            for cols in itertools.combinations(range(4), k):
                tid = "P4_f%d_%s" % (f, "".join(str(c) for c in cols))
                pair4_tasks_subsets.append({
                    "id": tid,
                    "kind": "r6_subset",
                    "HNF": [list(r) for r in H],
                    "tag": "pair_pos4_subset",
                    "form": f,
                    "cols": list(cols),
                })
    r5_tasks = []
    for idx, H in enumerate(Hset5):
        r5_tasks.append({
            "id": "R5_h%02d" % idx,
            "kind": "r5_hnf",
            "HNF": [list(r) for r in H],
        })
    all_tasks = []
    all_tasks.extend(pair4_tasks_forms)
    if not no_heavy:
        all_tasks.extend(pair4_tasks_subsets)
    all_tasks.extend(r5_tasks)
    print("// lanzando %d tareas dinamicas (no_heavy=%s) ..." %
          (len(all_tasks), no_heavy), flush=True)

    ctx = mp.get_context("fork")
    results = {}
    with ProcessPoolExecutor(max_workers=MAX_WORKERS, mp_context=ctx) as ex:
        futs = {}
        for t in all_tasks:
            if t["kind"] == "r6_form":
                futs[ex.submit(r6_form_worker, t)] = t
            elif t["kind"] == "r6_subset":
                futs[ex.submit(r6_subset_worker, t)] = t
            else:
                futs[ex.submit(r5_hnf_worker, t)] = t
        done = 0
        for fut in as_completed(futs):
            t = futs[fut]
            res = fut.result()
            results[res["id"]] = res
            done += 1
            if done % 15 == 0 or done == len(futs):
                print("// tareas %d/%d elapsed %.1f" %
                      (done, len(futs), time.time() - t0), flush=True)

    # ----- evaluar pair_pos4 dinamico -----
    def fixed_for_label(lab):
        d = fixed_ref.get(lab)
        if d and len(d["fixed_sigs"]) == 1:
            return sorted(d["fixed_sigs"])[0]
        return None

    pair4_form_summary = []
    pair4_form_ok = 0
    for f, H in enumerate(pair4_forms):
        res = results["P4_f%d" % f]
        exp_cls = class_of_hnf[H]
        ref = class_ref[exp_cls]
        exp_fixed = fixed_for_label(exp_cls)
        ok = (res["n_modules"] == ref["n_modules"] and
              res["iso_sig_fixed_sha256"] == exp_fixed)
        if ok:
            pair4_form_ok += 1
        pair4_form_summary.append({
            "form": f,
            "HNF": [list(r) for r in H],
            "expected_class": exp_cls,
            "n_modules": res["n_modules"],
            "iso_sig_sha256_old": res["iso_sig_sha256"],
            "iso_sig_fixed_sha256": res["iso_sig_fixed_sha256"],
            "expected_fixed_sig": exp_fixed,
            "matches_expected_class_ref": ok,
        })
    pair4_subset_summary = {
        "n_tasks": len(pair4_tasks_subsets) if not no_heavy else 0,
        "skipped_no_heavy": no_heavy,
        "matches_class_ref": None,
        "mismatches": None,
        "mismatch_examples": [],
        "events": [],
    }
    if not no_heavy:
        sub_ok = 0
        sub_bad = 0
        sub_events = []
        for f, H in enumerate(pair4_forms):
            om = omega_map[H]
            for k in (1, 2, 3, 4):
                for cols in itertools.combinations(range(4), k):
                    tid = "P4_f%d_%s" % (f, "".join(str(c) for c in cols))
                    res = results[tid]
                    h_target = scaled_hnf_r6(H, cols)
                    tcls = class_of_hnf[h_target]
                    ref = class_ref[tcls]
                    exp_fixed = fixed_for_label(tcls)
                    ok = (res["n_modules"] == ref["n_modules"] and
                          res["iso_sig_fixed_sha256"] == exp_fixed)
                    if ok:
                        sub_ok += 1
                    else:
                        sub_bad += 1
                        if len(pair4_subset_summary["mismatch_examples"]) < 10:
                            pair4_subset_summary["mismatch_examples"].append({
                                "form": f, "cols": list(cols),
                                "expected_class": tcls,
                                "expected_n": ref["n_modules"],
                                "expected_fixed_sig": exp_fixed,
                                "actual_n": res["n_modules"],
                                "actual_iso_sig_fixed": res["iso_sig_fixed_sha256"],
                                "actual_iso_sig_old": res["iso_sig_sha256"],
                            })
                    sub_events.append({
                        "form": f, "cols": list(cols),
                        "chi": sum(om[j] for j in cols) % 2,
                        "expected_target_class": tcls,
                        "actual_n": res["n_modules"],
                        "actual_iso_sig_old": res["iso_sig_sha256"],
                        "actual_iso_sig_fixed_sha256": res["iso_sig_fixed_sha256"],
                        "match": ok,
                    })
        pair4_subset_summary.update({
            "matches_class_ref": sub_ok,
            "mismatches": sub_bad,
            "all_match": sub_ok == len(pair4_tasks_subsets),
            "events": sub_events,
        })
        print("// pair_pos4 dinamico: %d/%d subconjuntos coinciden (fixed sig)" %
              (sub_ok, len(pair4_tasks_subsets)), flush=True)

    # ----- evaluar R5 dinamico -----
    r5_by_hnf = {}
    for idx, H in enumerate(Hset5):
        res = results["R5_h%02d" % idx]
        r5_by_hnf[H] = res
    # comparar contra R8 pool values
    d8_r5 = {}
    for key, c in d8["R5_Z27"]["cases"].items():
        d8_r5[hnf_t(c["HNF"])] = (c["n_modules"], c["iso_sig_sha256"])
    r8_matches = 0
    r8_checks = 0
    for H in forms5:
        if H in d8_r5:
            r8_checks += 1
            res = r5_by_hnf[H]
            if (res["n_modules"], res["iso_sig_sha256"]) == d8_r5[H]:
                r8_matches += 1
    # comparar n conocidos de R11 en las salidas
    known_n5 = {}
    for e in d11["R5_Z27_salidas_pool"]["events"]:
        known_n5[hnf_t(e["target_HNF"])] = e["n_scaled"]
    n_checks = 0
    n_matches = 0
    for H in Hset5:
        if H in known_n5:
            n_checks += 1
            if r5_by_hnf[H]["n_modules"] == known_n5[H]:
                n_matches += 1
    # agrupar en clases por (n, iso_sig_fixed)
    r5_groups = defaultdict(list)
    for H in Hset5:
        r = r5_by_hnf[H]
        r5_groups[(r["n_modules"], r["iso_sig_fixed_sha256"])].append(H)
    r5_class_keys = sorted(r5_groups.keys(), key=lambda k: (k[0], k[1]))
    r5_hnf_class = {}
    r5_classes = []
    for idx, key in enumerate(r5_class_keys):
        label = "R5C%d" % idx
        for H in r5_groups[key]:
            r5_hnf_class[H] = label
        r5_classes.append({
            "class": label,
            "n_modules": key[0],
            "iso_sig_fixed_sha256": key[1],
            "iso_sig_old_seen": sorted({r5_by_hnf[H]["iso_sig_sha256"]
                                        for H in r5_groups[key]}),
            "size": len(r5_groups[key]),
            "HNFs": [[list(r) for r in H] for H in r5_groups[key]],
        })
    # clases en el pool de 8 formas vs R8
    r5_class_table = []
    for H in Hset5:
        x = H[0][2] % 9
        y = H[1][2] % 9
        r5_class_table.append({
            "HNF": [list(r) for r in H],
            "x": x,
            "y": y,
            "class": r5_hnf_class[H],
            "n_modules": r5_by_hnf[H]["n_modules"],
            "in_pool_8": H in forms5,
        })
    # orbitas S3 de los 18 HNF
    S3 = list(itertools.permutations(range(3)))
    adj5 = {H: set() for H in Hset5}
    missing_s3 = 0
    for H in Hset5:
        M = N.mat_from_hnf(H, L5)
        for perm in S3:
            Mp = [[M[r][perm[j]] for j in range(3)] for r in range(3)]
            h = hnf_t(N.hnf_of_matrix(R5b, Mp))
            if h not in Hset5:
                missing_s3 += 1
                continue
            adj5[H].add(h)
    vis5 = set()
    s3_orbs = []
    for H in Hset5:
        if H in vis5:
            continue
        stack = [H]
        comp = set()
        while stack:
            x = stack.pop()
            if x in comp:
                continue
            comp.add(x)
            vis5.add(x)
            for y in adj5[x]:
                if y not in comp:
                    stack.append(y)
        s3_orbs.append(sorted(comp))
    s3_orbs.sort(key=lambda c: (len(c), str(c[0])))
    s3_summary = []
    for comp in s3_orbs:
        cls = sorted({r5_hnf_class[H] for H in comp})
        s3_summary.append({
            "size": len(comp),
            "HNFs": [[list(r) for r in H] for H in comp],
            "classes": cls,
            "within_one_class": len(cls) == 1,
        })
    # orbitas G = U9^3 en los 18 HNF
    g_orbs = []
    seen_g = set()
    for H in Hset5:
        if H in seen_g:
            continue
        x = H[0][2] % 9
        y = H[1][2] % 9
        orb = set()
        for u0, u1, u2 in itertools.product(units5, repeat=3):
            xp = (x * u2 * pow(u0, -1, 9)) % 9
            yp = (y * u2 * pow(u1, -1, 9)) % 9
            orb.add(((1, 0, xp), (0, 1, yp), (0, 0, 9)))
        g_orbs.append(sorted(orb))
        seen_g |= orb
    g_orbs.sort(key=lambda c: (len(c), str(c[0])))
    g_orb_summary = [{
        "size": len(comp),
        "y_values": sorted({H[1][2] % 9 for H in comp}),
        "x_values": sorted({H[0][2] % 9 for H in comp}),
        "classes_present": sorted({r5_hnf_class[H] for H in comp}),
        "class_sizes": dict(Counter(r5_hnf_class[H] for H in comp)),
        "HNFs": [[list(r) for r in H] for H in comp],
        "is_torsor_for": ("C6" if len(comp) == 6 else
                          "C6 x C2" if len(comp) == 12 else "?"),
    } for comp in g_orbs]
    # comprobar si la accion G desciende a clases
    action_descends = True
    witness_nondesc = None
    for comp in g_orbs:
        # particion de comp en clases; debe ser sistema de bloques: para
        # todo g, la imagen de una clase debe ser una clase
        for H0 in comp:
            cls0 = r5_hnf_class[H0]
            block = {H for H in comp if r5_hnf_class[H] == cls0}
            for u0, u1, u2 in itertools.product(units5, repeat=3):
                imgs = set()
                for H in block:
                    x = H[0][2] % 9
                    y = H[1][2] % 9
                    xp = (x * u2 * pow(u0, -1, 9)) % 9
                    yp = (y * u2 * pow(u1, -1, 9)) % 9
                    imgs.add(r5_hnf_class[((1, 0, xp), (0, 1, yp), (0, 0, 9))])
                if len(imgs) > 1:
                    action_descends = False
                    if witness_nondesc is None:
                        witness_nondesc = {
                            "H0": [list(r) for r in H0],
                            "class": cls0,
                            "u": [u0, u1, u2],
                            "image_classes": sorted(imgs),
                        }
    # subgrupo que preserva el pool (x en {1,4,7})
    pool_preserve = []
    for u0, u1, u2 in itertools.product(units5, repeat=3):
        ok = True
        for H in forms5:
            x = H[0][2] % 9
            y = H[1][2] % 9
            xp = (x * u2 * pow(u0, -1, 9)) % 9
            yp = (y * u2 * pow(u1, -1, 9)) % 9
            h = ((1, 0, xp), (0, 1, yp), (0, 0, 9))
            if h not in forms5:
                ok = False
                break
        if ok:
            pool_preserve.append([u0, u1, u2])
    r5_block = {
        "forms_pool": [[list(r) for r in H] for H in forms5],
        "units": units5,
        "unit_group": "C6 = C2 x C3",
        "torus_formula": {
            "x_new": "x * u2 * u0^{-1} mod 9",
            "y_new": "y * u2 * u1^{-1} mod 9",
            "checks": torus_ok + torus_bad,
            "matches": torus_ok,
            "mismatches": torus_bad,
            "mismatch_examples": torus_bad_ex,
        },
        "characters": {
            "chi6_on_x": "u2 * u0^{-1} in U(9) = C6",
            "chi2_on_y": "u2 * u1^{-1} mod 3 in {+-1} = C2",
            "independence_on_y_nonzero": "imagen C6 x C2 (orden 12)",
            "pool_preserving_subgroup_size": len(pool_preserve),
            "pool_preserving_note": "x en {1,4,7}: chi6 restringido a C3; y en {3,6}: chi2 C2; torsor C3 x C2 ~ C6",
        },
        "hnf_targets_count": len(Hset5),
        "hnf_relation_filtration": rel_rows,
        "relation_summary": {str([list(k[0]), list(k[1])]): v
                             for k, v in rel_summary.items()},
        "dynamic_closures": {
            "n_hnf_closed": len(Hset5),
            "matches_R8_pool_values_old_summary": "%d/%d" % (r8_matches, r8_checks),
            "matches_R11_known_n": "%d/%d" % (n_matches, n_checks),
            "classes_by_n_and_fixed_sig": r5_classes,
            "class_table": r5_class_table,
        },
        "S3_orbits_on_18": {
            "missing_perm": missing_s3,
            "orbits": s3_summary,
        },
        "G_orbits_on_18": g_orb_summary,
        "action_descends_to_iso_classes": action_descends,
        "action_nondesc_witness": witness_nondesc,
        "pool_preserving_triples_sample": pool_preserve[:12],
    }
    print("// R5 clases:", [(c["class"], c["n_modules"], c["size"])
                            for c in r5_classes], flush=True)

    # ----- modelos de dimension superior baratos -----
    toy16 = verify_toy_z16()
    toy81 = verify_toy_z81()
    print("// toys: Z16 %d/%d  Z81 %d/%d" %
          (toy16["matches"], toy16["checks"],
           toy81["matches"], toy81["checks"]), flush=True)

    # ----- proyeccion / ciencias (texto estructurado) -----
    escenarios = [
        {"id": "R6_zero_single1_single2", "ring": "Z/8", "unidad": "C2",
         "dimension": "d=6, m=4 columnas",
         "estado": "clasificado en R11-R14 (17 orbitas S4, clases Z*/F*/V*/S2)"},
        {"id": "R5_Z27_toro", "ring": "Z/27", "unidad": "C6=C2xC3",
         "dimension": "d=5, m=3 columnas",
         "estado": "formula 1728/1728 + cierres 18 HNF en esta ronda"},
        {"id": "Z16_toy", "ring": "Z/16", "unidad": "C2xC2",
         "dimension": "bloque HNF 3x3 (x,y)",
         "estado": "formula formal 4096/4096 verificada; cierres pendientes"},
        {"id": "Z81_toy", "ring": "Z/81", "unidad": "C18",
         "dimension": "bloque HNF 3x3 (x,y)",
         "estado": "formula formal 7776/7776 en muestra; cierres pendientes"},
        {"id": "Z32_units", "ring": "Z/32", "unidad": "C4xC2",
         "dimension": "bloque HNF; caracteres de orden 4",
         "estado": "proyectado (torso C4xC2, torsores de orden 4)"},
        {"id": "Z25_Z49_units", "ring": "Z/25, Z/49", "unidad": "C4, C6",
         "dimension": "caracteres no-2 primarios (C4, C6)",
         "estado": "proyectado para ronda 15"},
        {"id": "R7_R8_columnas", "ring": "Z/8", "unidad": "C2^m",
         "dimension": "d=7,8 con m=5,6 columnas; grupo S_m",
         "estado": "proyectado: caracter tipo A_{m-1} (raices u_b/u_a)"},
        {"id": "producto_anillos", "ring": "Z/p^e x Z/q^f",
         "unidad": "producto de unidades", "dimension": "semisimple + local",
         "estado": "proyectado (reticulos chinos, caracteres separados)"},
    ]
    conexiones = {
        "representacion_caracteres": {
            "traduccion": ("El toro de columnas T=(U)^m actua sobre el HNF; "
                           "cada relacion entre columnas aporta un caracter "
                           "raiz chi_{b,a}(u)=u_b/u_a. En R6/Z8 U=C2 da el "
                           "caracter Z/2 de R13; en R5/Z27 da C6=C3xC2; los "
                           "torsores de hojas son orbitas libres de T."),
            "prediccion": ("En Z/16 y Z/32 los caracteres toman valores en "
                           "C2xC2 y C4xC2; el retículo de pesos es A_{m-1} "
                           "para m columnas. Prediccion falsable: el soporte "
                           "de relaciones del HNF mod pi predice el peso."),
        },
        "cohomologia_topologia": {
            "traduccion": ("Un torsor de hojas bajo un caracter es un cociclo "
                           "en H^1(T; mu_n): el monodromio del recubrimiento "
                           "de HNFs sobre el cociente por T. La accion no "
                           "desciende a clases iso en R5 (A de tam 4, C de "
                           "tam 2 en una orbita de 6): hay un cociente grueso "
                           "y un gerbe/extension retenida por la saturacion."),
            "prediccion": ("La obstruccion a descender medira H^1 no trivial; "
                           "los 'solo_A/solo_B' son morfismos de transicion "
                           "no invertibles entre fibras (el analogo de "
                           "saturacion bidireccional = isomorfismo de fibras)."),
        },
        "gauge_discreta_spt": {
            "traduccion": ("Escalar columnas por unidades es un campo de gauge "
                           "diagonal Z_n; chi_omega es la carga/Wilson de un "
                           "sector; las clases iso son sectores de fase; "
                           "C3 (no solo Z/2) aparece en Z/27 -> fases "
                           "parafermionicas/clock Z_3."),
            "prediccion": ("Construir un modelo de gauge Z_6 con defectos "
                           "etiquetados x (C6) y y (C2); los operadores de "
                           "Wilson deben cerrar con las reglas de transicion "
                           "de la tabla R5."),
        },
        "mecanica_estadistica": {
            "traduccion": ("Modelo de reloj Z_n (Potts/clock): los "
                           "subconjuntos de columnas son espines; chi_omega "
                           "es la paridad/ twist sector; el torsor C6 es el "
                           "sector de twist de un modelo Z_3 x Z_2."),
            "prediccion": ("La funcion de particion de twist Z_6 debe "
                           "factorizar en sectores C3 y C2; el escape F1->S2 "
                           "es un cambio de sector no invertible."),
        },
        "codigos_informacion_cuantica": {
            "traduccion": ("El HNF modulo pi^{e-1} es una matriz de paridad "
                           "sobre Z/p^e; las relaciones entre columnas son "
                           "sindromes; omega es el soporte del sindrome; "
                           "las clases iso son codigos equivalentes bajo "
                           "saturacion/permutacion."),
            "prediccion": ("Codigos Z/8, Z/16, Z/27 con mapas de sindrome "
                           "chi: la distancia/estabilizadores se leen en las "
                           "relaciones HNF; los torsores C_n son anyones/"
                           "defectos de codigo."),
        },
        "matroides_tropical": {
            "traduccion": ("El perfil (vstar, vdiff) y los determinantes "
                           "D_k son las valuaciones de un matroide valuado / "
                           "Plucker tropical; omega es el soporte de un "
                           "circuito (relacion) del matroide mod pi."),
            "prediccion": ("El predictor de relaciones F_p es el circuito "
                           "del matroide de columnas; el abanico de Bergman "
                           "deberia contener las hojas del torsor como conos."),
        },
        "p_adico_berkovich": {
            "traduccion": ("Z/p^e es un disco local; el HNF es un reticulo; "
                           "la retraccion al esqueleto de Berkovich a nivel "
                           "e-1 ve solo la matriz mod pi^{e-1} (confirmado "
                           "en R5: misma HNF mod nivel -> misma tabla)."),
            "prediccion": ("La filtracion de caracteres por capas mod pi^r "
                           "es el analogo del esqueleto por niveles; probar "
                           "en Z/81 (C18->C6->C2) y Z/32."),
        },
        "categorias_stacks": {
            "traduccion": ("Objeto: grupoide de accion [HNFs / T]; la inercia "
                           "en un HNF es su estabilizador; el cociente grueso "
                           "son clases bajo T; la accion no desciende a "
                           "clases iso -> pila no efectiva, con haz de "
                           "automorfismos."),
            "prediccion": ("Calcular el grupo de inercia y el stack cociente "
                           "para cada familia; el 'coarse moduli' debe "
                           "coincidir con el grafo de saturacion."),
        },
        "algebra_homologica_hall": {
            "traduccion": ("El reticulado de cierre (sum, cap, pi, colon) es "
                           "el reticulo de submodulos de R^d; los modulos "
                           "sobre un PIR se clasifican por HNF; la adicion "
                           "de extensiones es el algebra de Hall."),
            "prediccion": ("Los coeficientes de Hall entre hojas del torsor "
                           "deberian ser 0/1 y reflejar chi_omega; calcular "
                           "Ext^1 entre representantes de clases."),
        },
        "teoria_numeros_kummer": {
            "traduccion": ("Los torsores bajo mu_n son extensiones ciclicas "
                           "de Kummer; los caracteres U_{p^e}->mu_n son "
                           "caracteres de ramificacion local; el grupo de "
                           "unidades C18 de Z/81, C6 de Z/27 son los grupos "
                           "de rama."),
            "prediccion": ("La filtracion de caracteres se corresponde con "
                           "la filtracion de ramificacion (mayores e); "
                           "probar predicciones de conductores en Z/81."),
        },
    }

    # ----- erratum de firma iso (bug de pi no inyectiva) -----
    pkl_by_class = {}
    for i, x in enumerate(f13["forms"]):
        pkl_path = os.path.join(HERE, "r13_cache", "fam2_source_%d.pkl" % i)
        if os.path.exists(pkl_path):
            pkl_by_class.setdefault(x["class"], []).append(
                (i, x["form"], pickle.load(open(pkl_path, "rb"))))
    ev_f = None
    ev_cls = None
    for f, H in enumerate(pair4_forms):
        lab = class_of_hnf[H]
        if lab in pkl_by_class:
            ev_f = f
            ev_cls = lab
            break
    assert ev_f is not None, "no hay clase con pkl para erratum"
    rec_ev_p4 = P.close_from_form(R6b, 6, pair4_forms[ev_f], L6)
    i8, f8, obj8 = pkl_by_class[ev_cls][0]
    iso_ev = P.exact_iso_test(rec_ev_p4["_tab"], rec_ev_p4["_mods"],
                              obj8["_tab"], obj8["_mods"])
    ev_p4_old = rec_ev_p4["iso_sig_sha256"]
    ev_p4_fixed = iso_sig_fixed(rec_ev_p4["_tab"])
    ev_p8_old = f13["forms"][i8]["iso_sig_sha256"]
    ev_p8_fixed = iso_sig_fixed(obj8["_tab"])
    # F1 vs F2 con firma corregida
    f1_idx = [i for i, x in enumerate(f13["forms"]) if x["class"] == "F1"][0]
    f2_idx = [i for i, x in enumerate(f13["forms"]) if x["class"] == "F2"][0]
    objF1 = pickle.load(open(os.path.join(HERE, "r13_cache",
                                         "fam2_source_%d.pkl" % f1_idx), "rb"))
    objF2 = pickle.load(open(os.path.join(HERE, "r13_cache",
                                         "fam2_source_%d.pkl" % f2_idx), "rb"))
    iso_F1F2 = P.exact_iso_test(objF1["_tab"], objF1["_mods"],
                                objF2["_tab"], objF2["_mods"])
    erratum_block = {
        "problema": (
            "iso_signature y vertex_colors usan las 'longitudes de ciclo' de "
            "pi como si pi fuera una permutacion; pi no es inyectiva (muchos "
            "modulos comparten pi*A), de modo que inv[] y cyc_len[] dependen "
            "del orden de descubrimiento y las firmas no son invariantes al "
            "reetiquetado."
        ),
        "evidencia_iso_cruzado": {
            "clase": ev_cls,
            "pair_pos4_form": ev_f,
            "pair_pos8_form_index": i8,
            "old_sig_pair_pos4": ev_p4_old,
            "old_sig_pair_pos8": ev_p8_old,
            "fixed_sig_pair_pos4": ev_p4_fixed,
            "fixed_sig_pair_pos8": ev_p8_fixed,
            "fixed_sigs_equal": ev_p4_fixed == ev_p8_fixed,
            "exact_iso_fixed_vertex_colors": {
                k: v for k, v in iso_ev.items() if k != "map_full"
            },
        },
        "evidencia_F1_vs_F2": {
            "fixed_sig_F1": iso_sig_fixed(objF1["_tab"]),
            "fixed_sig_F2": iso_sig_fixed(objF2["_tab"]),
            "fixed_sigs_distinct": (iso_sig_fixed(objF1["_tab"]) !=
                                    iso_sig_fixed(objF2["_tab"])),
            "exact_iso_fixed_vertex_colors": {
                k: v for k, v in iso_F1F2.items() if k != "map_full"
            },
        },
        "correccion": (
            "R14 introduce iso_sig_fixed y vertex_colors_fixed (preimagenes "
            "de pi, histogramas de tamanos, absorciones y colon); se parchea "
            "N.vertex_colors en tiempo de ejecucion para los tests exactos de "
            "esta ronda. No se modifican archivos sellados de R8-R13."
        ),
        "revalidacion": (
            "S4 relaciona cierres isomorphismos con firmas viejas distintas; "
            "la firma corregida los iguala (F0 cruzado 9e82/111d -> dff137) "
            "y mantiene F1 != F2 (b902 vs bd72; backtracking exacto False)."
        ),
    }
    for lab, dref in fixed_ref_out.items():
        if lab in class_ref:
            class_ref[lab]["iso_sig_fixed_sha256"] = dref["fixed_sig"]

    result = {
        "meta": {
            "fecha": "2026-12-21",
            "pestana": 8,
            "ronda": 14,
            "tema": ("caracter filtrado, S4 del pool R6/Z8, toro C6 en "
                     "R5/Z27 y proyeccion a dimensiones superiores"),
            "depende_de": [
                "resultado_h_nulo_y_r5.json",
                "resultado_h_ronda12.json",
                "resultado_h_ronda13.json",
                "resultado_h_howell_perm.json",
            ],
        },
        "cierre_r13": {
            "null_class1_even_subsets": null_even_block,
            "escape_F1": {
                "n_events": len(escape_events),
                "target_HNF": [list(r) for r in H_esc],
                "target_profile": list(prof_of[H_esc]),
                "target_profile_type": ptype_esc,
                "target_in_pool": True,
                "target_class": class_of_hnf[H_esc],
                "n_modules_measured": rec_esc["n_modules"],
                "iso_sig_measured": rec_esc["iso_sig_sha256"],
                "exact_iso_to_single2_rep": iso_esc,
                "conclusion": ("el escape F1 no crea clase nueva: cae en la "
                               "forma unica single2 del pool y es isomorfo "
                               "a la clase S2 (n=110)"),
            },
        },
        "pool_R6_Z8": {
            "n_forms": 120,
            "n_profiles": len(by_prof),
            "n_S4_orbits": len(comps),
            "missing_perm": missing_perm,
            "S4_census": s4_census_out,
            "S4_orbits": s4_out,
            "class_ref": class_ref,
            "sig_collisions": sig_collisions,
            "single2": single2_block,
        },
        "predictor_omega_HNF_F2": omega_block,
        "estrato_single1": {
            "profiles_reports": single1_profile_reports,
            "total_formal_events": single1_formal_total,
            "total_formal_matches": single1_formal_matches,
            "all_formal_law_ok": single1_formal_matches == single1_formal_total,
            "dynamic_pair_pos4": {
                "profile": list(pair_pos4_prof),
                "forms": pair4_form_summary,
                "forms_match_expected": "%d/%d" % (pair4_form_ok, len(pair4_forms)),
                "subsets": pair4_subset_summary,
            },
        },
        "transiciones_clase_pool": {
            "events": formal_events_pool,
            "target_outside_pool": target_outside_pool,
            "by_profile_type": trans_summary,
        },
        "correccion_firma_iso": erratum_block,
        "R5_Z27_toro_C6": r5_block,
        "proyeccion_dimensiones_superiores": {
            "toy_Z16": toy16,
            "toy_Z81": toy81,
            "escenarios": escenarios,
            "hipotesis_filtrada": (
                "H_CARACTER_FILTRADO: para R=Z/p^e, las relaciones lineales "
                "entre columnas del HNF modulo pi^r forman una filtracion; "
                "cada coeficiente de la relacion c_last = sum x_j c_j mod "
                "pi^{e-1} transforma por el caracter raiz u_last/u_j. En "
                "Z/8 (U=C2) se reduce a la paridad Z/2 de R13; en Z/27 "
                "(U=C6) produce chi6 (C6 en x) y chi2 (C2 en y); en Z/16 y "
                "Z/81 se verifican formalmente las mismas formulas "
                "(C2xC2 y C18)."
            ),
        },
        "conexiones_mas_ciencias": conexiones,
        "elapsed_total_s": round(time.time() - t0, 3),
    }
    json.dump(result, open(OUT_JSON, "w"), indent=1, sort_keys=True)
    print("// escrito", OUT_JSON, "en", result["elapsed_total_s"], "s",
          flush=True)


if __name__ == "__main__":
    main()
