#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Ronda 25: corolario diagonal exacto sobre (5,2,3) y contraste R5.

Re-analiza SOLO los JSON sellados de R24 y R23 (no re-enumera formas):
  - R24 (5,2,3): D={(1,h,h): h in U25}, |D|=20. Sobre los 120 subgrupos
    censados, verifica la equivalencia exacta:
        rect∧wc  <=>  G <= D.
  - R23 (R5/Z27): D={(1,h,h): h in U9}, |D|=6. Sobre los 30 subgrupos,
    la misma equivalencia NO se cumple.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import subprocess
import sys
from collections import Counter, deque

HERE = os.path.dirname(os.path.abspath(__file__))
R24_DIR = "/Users/marlene/archivo-frio/nota_h_ronda24_heldout_p5_523"
R23_DIR = "/Users/marlene/archivo-frio/nota_h_ronda23_normalidad_perm3"
OUT_JSON = os.path.join(HERE, "resultado_h_ronda25.json")


def sha256_file(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def verify_manifest(d):
    p = subprocess.run(["shasum", "-a", "256", "-c", "MANIFEST.sha256"],
                       cwd=d, text=True, capture_output=True)
    if p.returncode != 0:
        raise RuntimeError("MANIFEST.sha256 no verifica en %s:\n%s\n%s"
                           % (d, p.stdout, p.stderr))
    return {
        "dir": d,
        "manifest_sha256": sha256_file(os.path.join(d, "MANIFEST.sha256")),
        "resultado_sha256": sha256_file(os.path.join(d, "resultado_h_ronda24.json"
                                                      if "ronda24" in d
                                                      else "resultado_h_ronda23.json")),
    }


def mul_proj(a, b, q):
    return (1, (a[1] * b[1]) % q, (a[2] * b[2]) % q)


def closure(gens, q):
    ident = (1, 1, 1)
    seen = {ident}
    dq = deque([ident])
    gens = sorted(set(gens))
    while dq:
        x = dq.popleft()
        for g in gens:
            y = mul_proj(x, g, q)
            if y not in seen:
                seen.add(y)
                dq.append(y)
    return frozenset(seen)


def all_subgroups_group(base, q):
    ident = frozenset([(1, 1, 1)])
    subs = {ident}
    dq = deque([ident])
    while dq:
        H = dq.popleft()
        for g in base:
            if g not in H:
                H2 = closure(list(H) + [g], q)
                if H2 not in subs:
                    subs.add(H2)
                    dq.append(H2)
    return sorted(subs, key=lambda s: (len(s), sorted(s)))


def group_from_r24_elems(row, q=25):
    H2 = {tuple(x) for x in row["H2_elems"]}
    H3 = {tuple(x) for x in row["H3_elems"]}
    return frozenset(mul_proj(a, b, q) for a in H2 for b in H3)


def elements_from_r23_label(label, kind):
    if label == "1":
        return frozenset([(1, 1, 1)])
    if label == "C2^2":
        return frozenset((1, x, y) for x in (1, 8) for y in (1, 8))
    if label == "C3^2":
        return frozenset((1, x, y) for x in (1, 4, 7) for y in (1, 4, 7))
    if label.startswith("gen("):
        nums = tuple(int(x) for x in label[4:-1].split(","))
        gen = (1, nums[0], nums[1]) if len(nums) == 2 else nums
        return closure([gen], 9)
    raise ValueError(label)


def group_from_r23_row(row):
    S2 = elements_from_r23_label(row["H2"], "C2")
    S3 = elements_from_r23_label(row["H3"], "C3")
    return frozenset(mul_proj(a, b, 9) for a in S2 for b in S3)


def analyze(census, key_rect, key_wc, build_group, q, units, beta_key,
            beta_sat_key):
    D = frozenset((1, h, h) for h in units)
    D_subs = all_subgroups_group(D, q)
    rows = []
    for r in census:
        G = build_group(r)
        assert G <= D or not (G & D == frozenset())  # sanity: set
        inD = G <= D
        passed = bool(r[key_rect] and r[key_wc])
        rows.append({
            "in_D": inD,
            "passed": passed,
            "orden": r["orden"],
            "beta": r[beta_key],
            "beta_sat": r[beta_sat_key],
            "H2": r.get("H2"),
            "H3": r.get("H3"),
        })
    inD_rows = [x for x in rows if x["in_D"]]
    outD_rows = [x for x in rows if not x["in_D"]]
    pass_rows = [x for x in rows if x["passed"]]
    equivalencia = (
        all(x["passed"] for x in inD_rows)
        and all(not x["passed"] for x in outD_rows)
    )
    return {
        "n_subgrupos": len(rows),
        "D_orden": len(D),
        "D_subgrupos": len(D_subs),
        "D_subgrupos_ordenes": sorted(len(s) for s in D_subs),
        "in_D": len(inD_rows),
        "pasan": len(pass_rows),
        "in_D_y_pasan": sum(1 for x in inD_rows if x["passed"]),
        "in_D_y_fallan": sum(1 for x in inD_rows if not x["passed"]),
        "fuera_D_y_pasan": sum(1 for x in outD_rows if x["passed"]),
        "equivalencia_rect_wc_iff_G_sub_D": equivalencia,
        "D_detalle": [
            {"orden": x["orden"], "H2": x["H2"], "H3": x["H3"],
             "beta": x["beta"], "beta_sat": x["beta_sat"],
             "passed": x["passed"]}
            for x in sorted(inD_rows, key=lambda z: z["orden"])
        ],
    }


def main():
    v24 = verify_manifest(R24_DIR)
    v23 = verify_manifest(R23_DIR)
    j24 = json.load(open(os.path.join(R24_DIR, "resultado_h_ronda24.json")))
    j23 = json.load(open(os.path.join(R23_DIR, "resultado_h_ronda23.json")))
    U25 = [a for a in range(1, 25) if math.gcd(a, 25) == 1]
    U9 = [a for a in range(1, 9) if math.gcd(a, 9) == 1]
    r24 = analyze(j24["censo_subgrupos_120"]["subgrupos"],
                  "rect_2607", "wc_2607", group_from_r24_elems, 25, U25,
                  "beta_2607", "beta_775")
    r23 = analyze(j23["censo_subgrupos_30"]["subgrupos"],
                  "rect_445", "wc_445", group_from_r23_row, 9, U9,
                  "beta_445", "beta_117")
    out = {
        "meta": {
            "ronda": 25,
            "fecha": "2026-12-22",
            "tema": "corolario diagonal exacto en (5,2,3) y contraste R5",
            "entradas": ["R24 resultado_h_ronda24.json",
                         "R23 resultado_h_ronda23.json"],
            "verificacion_manifiestos": [v24, v23],
        },
        "r24_p5": r24,
        "r23_r5": r23,
        "contraste": {
            "R24_equivalencia_diagonal": r24["equivalencia_rect_wc_iff_G_sub_D"],
            "R23_equivalencia_diagonal": r23["equivalencia_rect_wc_iff_G_sub_D"],
            "R24_pasan": r24["pasan"],
            "R23_pasan": r23["pasan"],
            "R24_D_interseccion_pasan": r24["in_D_y_pasan"],
            "R23_D_interseccion_pasan": r23["in_D_y_pasan"],
        },
    }
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    print("// R25 corolario diagonal")
    print("// R24 (5,2,3):", json.dumps(
        {k: r24[k] for k in ("n_subgrupos", "D_orden", "D_subgrupos",
                             "D_subgrupos_ordenes", "in_D", "pasan",
                             "in_D_y_pasan", "in_D_y_fallan",
                             "fuera_D_y_pasan",
                             "equivalencia_rect_wc_iff_G_sub_D")},
        ensure_ascii=False))
    print("// R23 R5/Z27:", json.dumps(
        {k: r23[k] for k in ("n_subgrupos", "D_orden", "D_subgrupos",
                             "D_subgrupos_ordenes", "in_D", "pasan",
                             "in_D_y_pasan", "in_D_y_fallan",
                             "fuera_D_y_pasan",
                             "equivalencia_rect_wc_iff_G_sub_D")},
        ensure_ascii=False))
    print("// R24 D detalle:", json.dumps(r24["D_detalle"], ensure_ascii=False))
    print("// R23 D detalle:", json.dumps(r23["D_detalle"], ensure_ascii=False))
    ok = (r24["equivalencia_rect_wc_iff_G_sub_D"] is True
          and r23["equivalencia_rect_wc_iff_G_sub_D"] is False
          and r24["n_subgrupos"] == 120 and r23["n_subgrupos"] == 30)
    print("// ALL_CHECKS_PASSED" if ok else "// CHECKS_FAILED")


if __name__ == "__main__":
    main()
