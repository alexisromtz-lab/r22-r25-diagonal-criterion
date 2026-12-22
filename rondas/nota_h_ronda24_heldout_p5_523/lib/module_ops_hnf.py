#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""ModuleOps rapido via reticulo entero (HNF de filas) para R = Z/p^e.

Representacion exacta de un R-submodulo A <= R^d:
  L_A = span_Z(generadores) + p^e Z^d  <= Z^d
La forma normal de Hermite por filas H (d x d, triangular superior) es
canonica para el reticulo L_A.  Se cumple A = L_A / p^e Z^d:
  |A| = (p^e)^d / det(H)
  x in A  <=>  x (mod p^e) in L_A  (resolucion triangular exacta)
  A + B   <=>  HNF_filas(H_A + H_B)
  A cap B <=>  reticulo interseccion via duales y HNF
  pi*A    <=>  HNF_filas(pi*H_A + p^e I_d)
  (A:B)   <=>  pi^k R con k = max_b min{v : pi^v b in A}

Solo int / Fraction; sin dependencias externas.
"""
from fractions import Fraction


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
    """HNF de filas entera canonica (pivotes en todas las columnas, rango d).

    Filas de entrada: generadores del reticulo (cualquier numero >= d).
    Salida: d filas en forma triangular superior, pivotes positivos,
    entradas arriba del pivote reducidas modulo el pivote (0 <= x < pivote).
    """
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
        p = M[r][j]
        for i in range(r):
            if M[i][j] != 0:
                q = M[i][j] // p
                if q != 0:
                    M[i] = [M[i][k] - q * M[r][k] for k in range(d)]
        r += 1
    out = [row for row in M if any(x != 0 for x in row)]
    if len(out) != d:
        raise ValueError("rango insuficiente en row_hnf: %d != %d" % (len(out), d))
    return tuple(tuple(row) for row in out)


def mat_inv_frac(A):
    """Inversa exacta de una matriz cuadrada con Fraction (Gauss-Jordan)."""
    n = len(A)
    M = [[Fraction(A[i][j]) for j in range(n)] +
         [Fraction(1 if i == j else 0) for j in range(n)]
         for i in range(n)]
    for col in range(n):
        piv = None
        for i in range(col, n):
            if M[i][col] != 0:
                piv = i
                break
        if piv is None:
            raise ValueError("matriz singular")
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
        inv = Fraction(1, 1) / M[col][col]
        M[col] = [x * inv for x in M[col]]
        for i in range(n):
            if i != col and M[i][col] != 0:
                factor = M[i][col]
                M[i] = [M[i][k] - factor * M[col][k] for k in range(2 * n)]
    return [row[n:] for row in M]


def lcm(a, b):
    from math import gcd
    return a // gcd(a, b) * b


class FastModule:
    __slots__ = ("H", "key", "size", "d", "det")

    def __init__(self, H, n):
        self.H = H
        self.key = H
        self.d = len(H)
        det = 1
        for i in range(self.d):
            det *= H[i][i]
        self.size = (n ** self.d) // det
        self.det = det

    def __hash__(self):
        return hash(self.key)

    def __eq__(self, other):
        return isinstance(other, FastModule) and self.H == other.H


class FastModuleOps:
    def __init__(self, R, d):
        self.R = R
        self.d = d
        self.n = R.n
        self.p = R.p
        self.e = R.e
        self.mod_cache = {}
        self.sum_cache = {}
        self.cap_cache = {}
        self.p_cache = {}
        self.dual_cache = {}
        self.diag_rows = [[self.n if i == j else 0 for j in range(d)]
                          for i in range(d)]

    # ---------- construccion / igualdad ----------

    def canonical(self, rows):
        H = row_hnf(list(rows) + self.diag_rows, self.d)
        m = self.mod_cache.get(H)
        if m is None:
            m = FastModule(H, self.n)
            self.mod_cache[H] = m
        return m

    def generated(self, gens):
        return self.canonical([tuple(int(x) % self.n for x in g) for g in gens])

    def zero_mod(self):
        return self.canonical([])

    # ---------- operaciones ----------

    def sum(self, A, B):
        key = (A.key, B.key) if A.key <= B.key else (B.key, A.key)
        m = self.sum_cache.get(key)
        if m is None:
            m = self.canonical(list(A.H) + list(B.H))
            self.sum_cache[key] = m
        return m

    def dual_rows_scaled(self, A):
        """Filas de n * L_A^* (enteras), con n = p^e."""
        m = self.dual_cache.get(A.key)
        if m is None:
            H = [[A.H[i][j] for j in range(self.d)] for i in range(self.d)]
            HT = [[H[j][i] for j in range(self.d)] for i in range(self.d)]
            inv = mat_inv_frac(HT)
            out = []
            for i in range(self.d):
                row = []
                for j in range(self.d):
                    val = inv[i][j] * self.n
                    if val.denominator != 1:
                        raise AssertionError("dual escalado no entero")
                    row.append(val.numerator)
                out.append(tuple(row))
            m = tuple(out)
            self.dual_cache[A.key] = m
        return m

    def cap(self, A, B):
        if A.key == B.key:
            return A
        if A.size == 1:
            return A
        if B.size == 1:
            return B
        key = (A.key, B.key) if A.key <= B.key else (B.key, A.key)
        m = self.cap_cache.get(key)
        if m is not None:
            return m
        # L_A^* + L_B^* = (1/n) * reticolo generado por duales escalados.
        rows = list(self.dual_rows_scaled(A)) + list(self.dual_rows_scaled(B))
        K = row_hnf(rows, self.d)
        # A cap B = n * L_int^* = filas de n * (K^T)^{-1}.
        # K^T es triangular inferior: resolucion directa exacta en enteros.
        d = self.d
        n = self.n
        X = [[0] * d for _ in range(d)]
        for c in range(d):
            for i in range(d):
                rhs = n if i == c else 0
                for j in range(i):
                    rhs -= K[j][i] * X[j][c]
                diag = K[i][i]
                if rhs % diag != 0:
                    raise AssertionError("interseccion no entera")
                X[i][c] = rhs // diag
        m = self.canonical(X)
        self.cap_cache[key] = m
        return m

    def pmul(self, A):
        m = self.p_cache.get(A.key)
        if m is None:
            p = self.p
            rows = []
            for row in A.H:
                rows.append([p * x for x in row])
            m = self.canonical(rows)
            self.p_cache[A.key] = m
        return m

    # ---------- pertenencia ----------

    def contains(self, A, y):
        """y: vector de ints (cualquier representante)."""
        d = self.d
        c = [0] * d
        H = A.H
        for k in range(d):
            s = int(y[k])
            for i in range(k):
                s -= c[i] * H[i][k]
            diag = H[k][k]
            if s % diag != 0:
                return False
            c[k] = s // diag
        return True

    def colon_val(self, A, B):
        """k tal que (A:B) = pi^k R, con k=0 para ideal total."""
        if B.size == 1:
            return 0
        n = self.n
        p = self.p
        e = self.e
        kmax = 0
        for b in B.H:
            bvec = tuple(int(x) % n for x in b)
            if all(x == 0 for x in bvec):
                continue
            # min v con pi^v * b in A
            vfound = e
            pv = 1
            for v in range(e + 1):
                y = tuple((pv * x) % n for x in bvec)
                if self.contains(A, y):
                    vfound = v
                    break
                pv = (pv * p) % n
            if vfound > kmax:
                kmax = vfound
                if kmax == e:
                    break
        return kmax

    def colon_elems(self, A, B):
        k = self.colon_val(A, B)
        n = self.n
        p = self.p
        e = self.e
        pk = p ** k
        return [j * pk for j in range(n // pk)]

    # ---------- cierre ----------

    def closure(self, mods_init):
        mods = []
        idx = {}
        for m in mods_init:
            if m.key not in idx:
                idx[m.key] = len(mods)
                mods.append(m)
        sum_cache = {}
        cap_cache = {}
        p_cache = {}
        changed = True
        while changed:
            changed = False
            snapshot = list(range(len(mods)))
            for i in snapshot:
                P = self.pmul(mods[i])
                p_cache[i] = P
                if P.key not in idx:
                    idx[P.key] = len(mods)
                    mods.append(P)
                    changed = True
            snapshot = list(range(len(mods)))
            for i in snapshot:
                Ai = mods[i]
                for j in snapshot:
                    key = (i, j)
                    if key not in sum_cache:
                        sum_cache[key] = self.sum(Ai, mods[j])
                    if key not in cap_cache:
                        cap_cache[key] = self.cap(Ai, mods[j])
                    for C in (sum_cache[key], cap_cache[key]):
                        if C.key not in idx:
                            idx[C.key] = len(mods)
                            mods.append(C)
                            changed = True
        n = len(mods)
        tab = {
            "n": n,
            "sizes": [M.size for M in mods],
            "sum": [[0] * n for _ in range(n)],
            "cap": [[0] * n for _ in range(n)],
            "pi": [0] * n,
            "colon": {},
        }
        for i in range(n):
            for j in range(n):
                tab["sum"][i][j] = idx[self.sum(mods[i], mods[j]).key]
                tab["cap"][i][j] = idx[self.cap(mods[i], mods[j]).key]
        for i in range(n):
            tab["pi"][i] = idx[self.pmul(mods[i]).key]
        for i in range(n):
            for j in range(n):
                tab["colon"]["%d,%d" % (i, j)] = self.colon_elems(
                    mods[i], mods[j])
        return tab, mods
