# NOTA H — Ronda 25 (Pestaña 8)

Fecha: 2026-12-22
Tema: corolario diagonal exacto en `(5,2,3)` y contraste con R5/Z27.

Dependencias: Rondas 23 y 24 (solo lectura de sus JSON sellados).
Script: `verificar_criterio_diagonal.py`.
Datos: `resultado_h_ronda25.json`.
Pruebas: `test_ronda25.py` (3 tests, RC 0).

---

## 0. Corolario medido

En `(5,2,3)` (R24), sobre los **120** subgrupos de `P(U_25^3) = C4^2 × C5^2`:

> `rect∧wc  ⇔  G ⊆ D`, con `D = {(1,h,h): h ∈ U_25}, |D| = 20`.

- `D` tiene **6** subgrupos, de órdenes `1,2,4,5,10,20`.
- Los **6** subgrupos de `D` pasan `rect∧wc`; los **114** restantes fallan.
- `G ⊆ D` y `rect∧wc` coinciden en los 120 casos (`equivalencia = True`).
- Detalle de los 6 (β universo / β saturado):
  - orden 1: 0 / 0
  - orden 2: 522 / 246
  - orden 4: 783 / 369
  - orden 5: 656 / 384
  - orden 10: 850 / 438
  - orden 20: 947 / 465

En R5/Z27 (R23), el mismo criterio **no** rige:

- `D = {(1,h,h): h ∈ U_9}` tiene `|D|=6` y **4** subgrupos (`1,2,3,6`).
- Sobre los 30 subgrupos censados, pasan `rect∧wc` **12**; de los 4 de `D`,
  pasan sólo **2** (órdenes 1 y 3) y fallan **2** (órdenes 2 y 6).
- Fuera de `D` pasan **10**.
- Por tanto la equivalencia diagonal es específica de `(5,2,3)` en lo
  medido; no se transporta a R5.

---

## 1. Demarcación

- Es una re-verificación exacta sobre los JSON sellados de R23/R24; no
  re-enumera HNF ni se apoya en metadatos de la bandera de R24: reconstruye
  cada subgrupo desde sus elementos (`H2_elems × H3_elems`), define `D` y
  compara `G ⊆ D` contra `rect∧wc` fila por fila.
- Sólo afirma el censo de 120 subgrupos de `(5,2,3)` y el contraste con
  los 30 de R5. No es teorema general para todo `(p,K,m)`.
- Los manifiestos de R23 y R24 se verifican antes de leer sus resultados.

Reproducción:

```bash
cd /Users/marlene/archivo-frio/nota_h_ronda25_criterio_diagonal_p5
python3.12 -B verificar_criterio_diagonal.py   # ALL_CHECKS_PASSED
python3.12 -B -m unittest test_ronda25.py -v  # 3 tests, RC 0
shasum -a 256 -c MANIFEST.sha256
```
