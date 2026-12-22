#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Verificador H_UNIF / pestaña 8.

Comprueba, con aritmetica exacta y sin red:
  H_3: cierre etiquetado para m=3 en p=5,7 y conteos ordenados/sin orden.
  H_ANARMONICA: orbitas S3 sobre lambda in F_q \\ {0,1} y formula cerrada.
  H_JETS (minimo): levantamientos de ratio en Z/27 y F3[eps]/(eps^3),
      separando r=2 mod 3 y r=1 mod 3; y el cierre de la familia natural.
"""
import itertools
import json
import math
from fractions import Fraction


# ---------- anillos ----------

class ZMod:
    def __init__(self, p, e=2):
        self.p, self.e = p, e
        self.n = p ** e
        self.elems = tuple(range(self.n))
        self.zero, self.one, self.pi = 0, 1, p
        self.key = "Z/%d" % self.n
        self.name = "Z/%d" % self.n

    def add(self, a, b):
        return (a + b) % self.n

    def mul(self, a, b):
        return (a * b) % self.n

    def neg(self, a):
        return (-a) % self.n

    def sort_key(self, a):
        return a

    def ser(self, a):
        return a

    def residue(self, a):
        return a % self.p

    def order(self, a):
        x = self.zero
        for k in range(1, self.n + 1):
            x = self.add(x, a)
            if x == self.zero:
                return k
        raise AssertionError("orden no encontrado")


class FqEps:
    def __init__(self, p, e):
        self.p, self.e = p, e
        self.elems = tuple(itertools.product(range(p), repeat=e))
        self.zero = (0,) * e
        self.one = (1,) + (0,) * (e - 1)
        self.pi = ((0, 1) + (0,) * (e - 2)) if e >= 2 else self.one
        self.key = "F%d[e]/(e^%d)" % (p, e)
        self.name = "F_%d[eps]/(eps^%d)" % (p, e)

    def add(self, a, b):
        p = self.p
        return tuple((a[i] + b[i]) % p for i in range(self.e))

    def mul(self, a, b):
        p = self.p
        e = self.e
        c = [0] * e
        for i in range(e):
            for j in range(e - i):
                c[i + j] = (c[i + j] + a[i] * b[j]) % p
        return tuple(c)

    def neg(self, a):
        p = self.p
        return tuple((-x) % p for x in a)

    def sort_key(self, a):
        return a

    def ser(self, a):
        return list(a)

    def residue(self, a):
        return a[0]

    def order(self, a):
        x = self.zero
        for k in range(1, len(self.elems) + 1):
            x = self.add(x, a)
            if x == self.zero:
                return k
        raise AssertionError("orden no encontrado")


# ---------- modulos ----------

def vec_smul(R, r, v):
    return tuple(R.mul(r, x) for x in v)


def vec_add(R, u, v):
    return tuple(R.add(a, b) for a, b in zip(u, v))


class Module:
    __slots__ = ("elts", "gens")
    def __init__(self, elts, gens):
        self.elts = frozenset(elts)
        self.gens = tuple(gens)
    def __hash__(self):
        return hash(self.elts)
    def __eq__(self, other):
        return isinstance(other, Module) and self.elts == other.elts


class ModuleOps:
    def __init__(self, R):
        self.R = R
        self.gen_cache = {}
        self.elts_cache = {}
        self.zero_mod = Module([tuple([R.zero] * 3)], ())

    def generated(self, gens):
        R = self.R
        uniq = tuple(sorted(set(gens), key=R.sort_key))
        key = (R.key, uniq)
        if key in self.gen_cache:
            return self.gen_cache[key]
        S = {tuple([R.zero] * 3)}
        for g in uniq:
            cyc = {vec_smul(R, x, g) for x in R.elems}
            S = {vec_add(R, a, b) for a in S for b in cyc}
        mod = Module(S, uniq)
        self.gen_cache[key] = mod
        return mod

    def from_elts(self, S):
        R = self.R
        S = frozenset(S)
        key = (R.key, S)
        if key in self.elts_cache:
            return self.elts_cache[key]
        if not S:
            mod = self.zero_mod
            self.elts_cache[key] = mod
            return mod
        gens = []
        G = {tuple([R.zero] * 3)}
        for x in sorted(S, key=R.sort_key):
            if x == tuple([R.zero] * 3):
                continue
            if x not in G:
                gens.append(x)
                G = self.generated(tuple(gens)).elts
                if G == S:
                    break
        mod = Module(S, tuple(gens))
        self.elts_cache[key] = mod
        return mod

    def sum(self, A, B):
        if A.elts <= B.elts:
            return B
        if B.elts <= A.elts:
            return A
        return self.generated(A.gens + B.gens)

    def cap(self, A, B):
        if A.elts <= B.elts:
            return A
        if B.elts <= A.elts:
            return B
        return self.from_elts(A.elts & B.elts)

    def pmul(self, A):
        R = self.R
        gens = [vec_smul(R, R.pi, g) for g in A.gens]
        if not gens:
            return self.zero_mod
        return self.generated(gens)

    def colon_ideal(self, A, B):
        R = self.R
        out = []
        for r in R.elems:
            ok = True
            for g in B.gens:
                if vec_smul(R, r, g) not in A.elts:
                    ok = False
                    break
            if ok:
                out.append(r)
        return frozenset(out)

    def closure(self, mods_init):
        R = self.R
        mods = []
        idx = {}
        for m in mods_init:
            if m not in idx:
                idx[m] = len(mods)
                mods.append(m)
        sum_cache = {}
        cap_cache = {}
        p_cache = {}
        changed = True
        while changed:
            changed = False
            snapshot = list(range(len(mods)))
            # unario
            for i in snapshot:
                A = mods[i]
                key = i
                if key not in p_cache:
                    p_cache[key] = self.pmul(A)
                P = p_cache[key]
                if P not in idx:
                    idx[P] = len(mods)
                    mods.append(P)
                    changed = True
            # binarios
            snapshot = list(range(len(mods)))
            for i in snapshot:
                for j in snapshot:
                    A, B = mods[i], mods[j]
                    k = (i, j)
                    if k not in sum_cache:
                        sum_cache[k] = self.sum(A, B)
                    if k not in cap_cache:
                        cap_cache[k] = self.cap(A, B)
                    for C in (sum_cache[k], cap_cache[k]):
                        if C not in idx:
                            idx[C] = len(mods)
                            mods.append(C)
                            changed = True
        n = len(mods)
        tab = {
            "n": n,
            "sizes": [len(M.elts) for M in mods],
            "sum": [[idx[sum_cache[(i, j)]] for j in range(n)] for i in range(n)],
            "cap": [[idx[cap_cache[(i, j)]] for j in range(n)] for i in range(n)],
            "pi": [idx[p_cache[i]] for i in range(n)],
            "colon": {}
        }
        # cache puede no tener pares nuevos tras ultima pasada; calcular directo
        for i in range(n):
            for j in range(n):
                tab["sum"][i][j] = idx[self.sum(mods[i], mods[j])]
                tab["cap"][i][j] = idx[self.cap(mods[i], mods[j])]
                I = self.colon_ideal(mods[i], mods[j])
                tab["colon"]["%d,%d" % (i, j)] = sorted(
                    R.ser(x) for x in I
                )
        tab["pi"] = [idx[self.pmul(mods[i])] for i in range(n)]
        return tab, mods


def json_key(obj):
    return json.dumps(obj, sort_keys=True, ensure_ascii=False)


# ---------- familias ----------

def e3(R):
    if isinstance(R, ZMod):
        return (0, 0, 1)
    return (R.zero, R.zero, R.one)


def S_phi_R(R, phi):
    """S_phi = <e3 + pi*phi*e1, pi*e2> sobre R."""
    z = R.zero
    if isinstance(R, ZMod):
        g1 = (R.mul(R.pi, phi) % R.n, 0, 1)
        g2 = (0, R.pi % R.n, 0)
    else:
        one = R.one
        pi_phi = R.mul(R.pi, phi)
        g1 = (pi_phi, z, one)
        g2 = (z, R.pi, z)
    return g1, g2


def F_R(R):
    return (e3(R),)


def S_mod(R, ops, phi):
    g1, g2 = S_phi_R(R, phi)
    return ops.generated([g1, g2])


# ---------- conteos ----------

def ordered_m_tuples(q, m):
    if m < 1 or m > q - 1:
        return 0
    prod = 1
    for j in range(2, m + 1):
        prod *= (q - j)
    return prod


def burnside_unordered(q, m):
    num = 0
    for d in range(1, m + 1):
        if m % d == 0 and (q - 1) % d == 0:
            phi_d = sum(1 for k in range(1, d + 1) if math.gcd(k, d) == 1)
            num += phi_d * math.comb((q - 1) // d, m // d)
    assert num % (q - 1) == 0, (q, m, num)
    return num // (q - 1)


def brute_unordered_subsets(q, m):
    units = list(range(1, q))
    seen = set()
    orbits = []
    for comb in itertools.combinations(units, m):
        if comb in seen:
            continue
        orb = set()
        for lam in units:
            orb.add(tuple(sorted((lam * x) % q for x in comb)))
        seen |= orb
        orbits.append(sorted(orb)[0])
    return len(orbits), orbits


# ---------- anarmonica ----------

def anharmonic_orbit(q, lam):
    # lam in F_q^*, lam != 1; transforms lambda -> 1/lambda, 1-lambda
    seen = set()
    stack = [lam % q]
    while stack:
        x = stack.pop()
        if x in seen:
            continue
        seen.add(x)
        inv = pow(x, -1, q)
        stack.append(inv)
        stack.append((1 - x) % q)
    return seen


def anharmonic_orbits(q):
    pts = [x for x in range(q) if x not in (0, 1)]
    seen = set()
    orbits = []
    for x in pts:
        if x in seen:
            continue
        orb = anharmonic_orbit(q, x)
        assert orb <= set(pts) and 0 not in orb and 1 not in orb
        seen |= orb
        orbits.append(sorted(orb))
    return orbits


def anharmonic_formula(q):
    assert math.gcd(q, 6) == 1
    if q % 6 == 1:
        assert (q + 5) % 6 == 0
        return (q + 5) // 6
    if q % 6 == 5:
        assert (q + 1) % 6 == 0
        return (q + 1) // 6
    raise AssertionError(q)


# ---------- H_3 ----------

def h3(p):
    R = ZMod(p, 2)
    ops = ModuleOps(R)
    F = ops.generated(list(F_R(R)))
    # representantes ordenados: a1=1, a2,a3 in F_p^* \ {1} distintos
    tail = [x for x in range(2, p)]
    tables = {}
    reps = list(itertools.permutations(tail, 2))
    for a2, a3 in reps:
        mods = [F]
        for phi in (1, a2, a3):
            mods.append(S_mod(R, ops, phi))
        tab, mods_closure = ops.closure(mods)
        key = json_key(tab)
        tables.setdefault(key, []).append((1, a2, a3))
    brute_n, orbits = brute_unordered_subsets(p, 3)
    return {
        "p": p,
        "ordered_formula": ordered_m_tuples(p, 3),
        "ordered_enumerated": len(reps),
        "unordered_formula": burnside_unordered(p, 3),
        "unordered_brute": brute_n,
        "unordered_orbits": orbits,
        "distinct_closure_tables": len(tables),
        "closure_classes_sizes": [sorted(v) for v in tables.values()],
    }


# ---------- H_JETS ----------

def unit_lifts(R, residue_target):
    return [x for x in R.elems if R.residue(x) == residue_target]


def inversion_orbits_in_set(R, elems):
    S = set(elems)
    # comprobar unidades e inversos
    inv_map = {}
    for x in S:
        # buscar inverso
        found = None
        for y in S:
            if R.mul(x, y) == R.one:
                found = y
                break
        if found is None:
            raise AssertionError(("no inverso en conjunto", x))
        inv_map[x] = found
    seen = set()
    orbits = []
    for x in sorted(S, key=R.sort_key):
        if x in seen:
            continue
        y = inv_map[x]
        orb = {x, y}
        assert inv_map[y] == x
        seen |= orb
        orbits.append(sorted(orb, key=R.sort_key))
    return orbits


def hjets_counts(R, residue_target):
    lifts = unit_lifts(R, residue_target)
    orbs = inversion_orbits_in_set(R, lifts)
    fixed = [o[0] for o in orbs if len(o) == 1]
    return {
        "ring": R.name,
        "residue": residue_target,
        "lifts": len(lifts),
        "unordered_inversion_orbits": len(orbs),
        "fixed": [R.ser(x) for x in fixed],
        "orbit_sizes": sorted(len(o) for o in orbs),
    }


def hjets_closure_probe(R, pair_list):
    """Prueba la familia natural S_phi sobre R con phi en R (el modulo solo ve
    phi mod pi^(e-1)). Devuelve cuantas tablas de cierre distintas hay."""
    ops = ModuleOps(R)
    F = ops.generated(list(F_R(R)))
    tables = {}
    for (a, b) in pair_list:
        Sa = S_mod(R, ops, a)
        Sb = S_mod(R, ops, b)
        tab, _ = ops.closure([F, Sa, Sb])
        key = json_key(tab)
        tables.setdefault(key, []).append(
            (R.ser(a), R.ser(b))
        )
    return {
        "ring": R.name,
        "pairs_tested": len(pair_list),
        "distinct_closure_tables": len(tables),
        "classes": [v[:6] for v in tables.values()],
        "class_sizes": sorted(len(v) for v in tables.values()),
    }


def hjets_full_lift_probe(R):
    """Para cada residuo (2 y 1), normaliza a=1 y prueba los 9 levantamientos
    de b en R. Devuelve cuantas tablas de cierre distintas aparecen y sus clases."""
    out = {}
    for target in (2, 1):
        lifts = [x for x in R.elems if R.residue(x) == target]
        pairs = [(R.one, b) for b in lifts]
        out[str(target)] = hjets_closure_probe(R, pairs)
    return out


def check_pgl2_lift(p):
    """Comprueba si el borde infinito S_inf = <e3 + p e1> puede permutarse con
    un S_phi finito bajo PGL2 en la tabla de cierre (tipos/cardinales)."""
    R = ZMod(p, 2)
    ops = ModuleOps(R)
    F = ops.generated(list(F_R(R)))
    S0 = S_mod(R, ops, 0)
    Sa = S_mod(R, ops, 1)
    Sinf = ops.generated([(p % R.n, 0, 1)])
    sizes = {
        "F": len(F.elts),
        "S_0": len(S0.elts),
        "S_1": len(Sa.elts),
        "S_inf": len(Sinf.elts),
    }
    cap_inf_1 = len(ops.cap(Sinf, Sa).elts)
    finite_sizes = [len(S_mod(R, ops, phi).elts) for phi in range(p)]
    return {
        "p": p,
        "sizes": sizes,
        "all_finite_S_size": sorted(set(finite_sizes)),
        "cap_Sinf_S1": cap_inf_1,
        "pgl2_module_lift": False,
        "reason": ("S_inf tiene %d elementos (R-libre rango 1); todo S_phi finito "
                   "tiene %d (R + R/p): no hay isomorfismo modulo que permute "
                   "S_inf con un S_phi finito." % (len(Sinf.elts), sorted(set(finite_sizes))[0]))
    }


def square_one_roots(R):
    return [R.ser(x) for x in R.elems if R.mul(x, x) == R.one]


def main():
    out = {}
    out["H_3"] = {}
    for p in (5, 7):
        out["H_3"][str(p)] = h3(p)
        print("H_3 p=%d:" % p, json.dumps(out["H_3"][str(p)], ensure_ascii=False, sort_keys=True))

    out["H_ANARMONICA"] = {}
    for q in (5, 7, 11, 13):
        orbits = anharmonic_orbits(q)
        formula = anharmonic_formula(q)
        out["H_ANARMONICA"][str(q)] = {
            "count": len(orbits),
            "formula": formula,
            "match": len(orbits) == formula,
            "orbits": orbits,
        }
        print("H_ANARMONICA q=%d: count=%d formula=%d match=%s orbits=%s"
              % (q, len(orbits), formula, len(orbits) == formula, orbits))
    out["H_ANARMONICA"]["pgl2_lift"] = {str(p): check_pgl2_lift(p) for p in (5, 7)}
    print("H_ANARMONICA PGL2 lift:", json.dumps(out["H_ANARMONICA"]["pgl2_lift"],
                                                 ensure_ascii=False, sort_keys=True))

    # H_JETS minimo: p=3,e=3,m=2
    Rz = ZMod(3, 3)      # Z/27
    Re = FqEps(3, 3)     # F_3[eps]/(eps^3)
    out["H_JETS"] = {
        "Z27": {
            "res2": hjets_counts(Rz, 2),
            "res1": hjets_counts(Rz, 1),
        },
        "F3eps3": {
            "res2": hjets_counts(Re, 2),
            "res1": hjets_counts(Re, 1),
        },
    }
    out["H_JETS"]["closure_lifts_Z27"] = hjets_full_lift_probe(Rz)
    out["H_JETS"]["closure_lifts_F3eps3"] = hjets_full_lift_probe(Re)
    # divergencia p=2,e=3 en raices de r^2=1
    Rz8 = ZMod(2, 3)
    Re2 = FqEps(2, 3)
    out["H_JETS"]["p2e3_roots_square1"] = {
        "Z8": square_one_roots(Rz8),
        "F2eps3": square_one_roots(Re2),
    }
    print("H_JETS counts:", json.dumps({
        "Z27_res2": out["H_JETS"]["Z27"]["res2"],
        "Z27_res1": out["H_JETS"]["Z27"]["res1"],
        "F3eps3_res2": out["H_JETS"]["F3eps3"]["res2"],
        "F3eps3_res1": out["H_JETS"]["F3eps3"]["res1"],
    }, ensure_ascii=False, sort_keys=True))
    print("H_JETS full lift closure probes:", json.dumps({
        "Z27": out["H_JETS"]["closure_lifts_Z27"],
        "F3eps3": out["H_JETS"]["closure_lifts_F3eps3"],
    }, ensure_ascii=False, sort_keys=True))
    print("H_JETS p=2,e=3 roots r^2=1:", json.dumps(
        out["H_JETS"]["p2e3_roots_square1"], ensure_ascii=False, sort_keys=True))

    with open("resultado_h_unif.json", "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, sort_keys=True, indent=2)
    print("// resultado_h_unif.json escrito")
    print("RESUMEN_JSON:", json.dumps(out, ensure_ascii=False, sort_keys=True))
    return out


if __name__ == "__main__":
    main()
