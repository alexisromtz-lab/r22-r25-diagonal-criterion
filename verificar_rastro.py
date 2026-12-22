#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Portable verifier for the sealed R22-R25 package.

Checks every round MANIFEST.sha256 (including its expected SHA-256), runs all
unit tests, and recomputes the R25 diagonal criterion from the sealed R24/R23
JSON files without writing any file.

Usage (from repository root):
    python3 verificar_rastro.py
Expected last line: RASTRO_OK
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import re
import subprocess
import sys
from collections import deque

HERE = os.path.dirname(os.path.abspath(__file__))

ROUNDS = {
    "R22": {
        "dir": os.path.join(HERE, "rondas", "nota_h_ronda22_geometria_rectangular_holografica"),
        "manifest_expected": "da7457bc883ce73eb5f8f822959b63ef16ff42880143dc8665161031cc8110ce",
        "test": "test_ronda22.py",
        "test_count": 6,
    },
    "R23": {
        "dir": os.path.join(HERE, "rondas", "nota_h_ronda23_normalidad_perm3"),
        "manifest_expected": "3a78fdd35469ff1673cc1462ce98fb2594c1bf9157222293556ebcfa755c3f39",
        "test": "test_ronda23.py",
        "test_count": 11,
    },
    "R24": {
        "dir": os.path.join(HERE, "rondas", "nota_h_ronda24_heldout_p5_523"),
        "manifest_expected": "c428c411bc45a33618dd14d89ac6998169a9a687024a1ba9bc92763c043c8069",
        "result": "resultado_h_ronda24.json",
        "test": "test_ronda24.py",
        "test_count": 5,
    },
    "R25": {
        "dir": os.path.join(HERE, "rondas", "nota_h_ronda25_criterio_diagonal_p5"),
        "manifest_expected": "820d7e5139c01bf48ccd2f8888d67ad78f6d65ed0ae95191d94a38e384a75b32",
        "result": "resultado_h_ronda25.json",
        "test": "test_ronda25.py",
        "test_count": 3,
    },
}


def sha256_file(path):
    with open(path, "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()


def verify_manifest(directory, expected_manifest_sha):
    manifest_path = os.path.join(directory, "MANIFEST.sha256")
    manifest_sha = sha256_file(manifest_path)
    checked = 0
    bad = []
    with open(manifest_path, encoding="utf-8") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            expected, rel = line.split(None, 1)
            rel = rel.strip()
            if rel.startswith("./"):
                rel = rel[2:]
            path = os.path.join(directory, rel)
            if not os.path.isfile(path) or sha256_file(path) != expected:
                bad.append(rel)
            checked += 1
    return {
        "manifest_sha256": manifest_sha,
        "manifest_expected": expected_manifest_sha,
        "files_checked": checked,
        "bad_files": bad,
        "ok": manifest_sha == expected_manifest_sha and not bad,
    }


def run_tests(directory, test_file, expected_count):
    try:
        proc = subprocess.run(
            [sys.executable, "-B", "-m", "unittest", test_file],
            cwd=directory, capture_output=True, text=True, timeout=180,
        )
        text = (proc.stdout + proc.stderr).strip()
        match = re.search(r"Ran (\d+) tests?", text)
        count = int(match.group(1)) if match else None
        lines = text.splitlines()
        return {
            "test_file": test_file,
            "tests_ran": count,
            "tests_expected": expected_count,
            "rc": proc.returncode,
            "tail": lines[-3:],
            "ok": proc.returncode == 0 and count == expected_count,
        }
    except (OSError, subprocess.SubprocessError) as exc:
        return {
            "test_file": test_file,
            "tests_ran": None,
            "tests_expected": expected_count,
            "rc": None,
            "tail": [str(exc)],
            "ok": False,
        }


# --- R25 diagonal criterion recomputation (same definitions as the sealed R25 script) ---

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


def elements_from_r23_label(label):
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
    S2 = elements_from_r23_label(row["H2"])
    S3 = elements_from_r23_label(row["H3"])
    return frozenset(mul_proj(a, b, 9) for a in S2 for b in S3)


def analyze(census, key_rect, key_wc, build_group, q, units, beta_key, beta_sat_key):
    D = frozenset((1, h, h) for h in units)
    D_subs = all_subgroups_group(D, q)
    rows = []
    for r in census:
        G = build_group(r)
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


def recompute_r25():
    d24 = ROUNDS["R24"]["dir"]
    d23 = ROUNDS["R23"]["dir"]
    with open(os.path.join(d24, ROUNDS["R24"]["result"]), encoding="utf-8") as fh:
        j24 = json.load(fh)
    with open(os.path.join(d23, "resultado_h_ronda23.json"), encoding="utf-8") as fh:
        j23 = json.load(fh)
    with open(os.path.join(ROUNDS["R25"]["dir"], ROUNDS["R25"]["result"]), encoding="utf-8") as fh:
        j25 = json.load(fh)
    U25 = [a for a in range(1, 25) if math.gcd(a, 25) == 1]
    U9 = [a for a in range(1, 9) if math.gcd(a, 9) == 1]
    r24 = analyze(j24["censo_subgrupos_120"]["subgrupos"],
                  "rect_2607", "wc_2607", group_from_r24_elems, 25, U25,
                  "beta_2607", "beta_775")
    r23 = analyze(j23["censo_subgrupos_30"]["subgrupos"],
                  "rect_445", "wc_445", group_from_r23_row, 9, U9,
                  "beta_445", "beta_117")
    coincide = (j25.get("r24_p5") == r24 and j25.get("r23_r5") == r23)
    return {
        "R24_equivalencia": r24["equivalencia_rect_wc_iff_G_sub_D"],
        "R23_equivalencia": r23["equivalencia_rect_wc_iff_G_sub_D"],
        "R24_pasan": r24["pasan"],
        "R23_pasan": r23["pasan"],
        "coincide_con_json_sellado": coincide,
        "ok": (r24["equivalencia_rect_wc_iff_G_sub_D"] is True
               and r23["equivalencia_rect_wc_iff_G_sub_D"] is False
               and r24["n_subgrupos"] == 120 and r23["n_subgrupos"] == 30
               and coincide),
    }


def main():
    out = {"package": "r22-r25-diagonal-criterion", "rounds": {}, "tests": {}, "ok": True}
    for name, spec in ROUNDS.items():
        manifest = verify_manifest(spec["dir"], spec["manifest_expected"])
        tests = run_tests(spec["dir"], spec["test"], spec["test_count"])
        out["rounds"][name] = manifest
        out["tests"][name] = tests
        out["ok"] = out["ok"] and manifest["ok"] and tests["ok"]
    r25 = recompute_r25()
    out["R25_recalculo"] = r25
    out["ok"] = out["ok"] and r25["ok"]
    print(json.dumps(out, ensure_ascii=False, indent=2))
    print("RASTRO_OK" if out["ok"] else "RASTRO_FALLA")
    return 0 if out["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
