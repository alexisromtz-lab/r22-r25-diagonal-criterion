# NOTA H — Ronda 24 (Pestaña 8)

Fecha: 2026-12-21
Tema: held-out preregistrado `(5,2,3)`: clases exactas R16 para `p=5`,
bloques mínimos y falsación de `H_FRONTERA_2PRIMARIA`.

Dependencias: Rondas 16, 18, 21, 22, 23.
Script: `sonda_h_ronda24.py` (`python3.12 -B`, `PYTHONHASHSEED=0` forzado por re-exec).
Datos: `resultado_h_ronda24.json`.
Pruebas: `test_ronda24.py` (5 tests, RC 0).
Sellado durable: `LIB_SHA256SUMS.txt`, `SHA256SUMS_h_ronda24.txt`, `MANIFEST.sha256`.

---

## 0. Resultado de cierre

El preregistro de R23 para `(5,2,3)` se midió completo y **quedó FALSADO**:

> R23 preregistró que en `(5,2,3)` la rectangularidad dependería de la
> proyección 2-primaria `S_{p'}` y no de la normalidad `Perm(3)`, y que
> `S_p` puro (Bockstein) no rompería por sí solo.

Medido sobre `R = Z/125`, `level = q = 25`, `m = 3`:

- Universo: **2607 HNF válidas**; estrato saturado `D_vis=(0,0,2)`: **775**.
- Clases exactas R16 para `p=5`: **17** (no 64 como en `p=3`).
  - 2590 tests de isomorfismo exacto, **0 no-isomorfos, 0 sin resolver**
    (509 `module_key_fixed`, 2081 `backtrack_fixed`).
  - `D_vis` **no es constante** por clase (a diferencia de R5); histograma:
    `(0,0,0)`:1, `(0,0,1)`:31, `(0,0,2)`:775, `(0,1,2)`:961,
    `(0,2,2)`:775, `(1,2,2)`:63, `(2,2,2)`:1.
- Bloques mínimos R16: **1156**; tamaños
  `{1:992, 3:28, 4:104, 11:4, 31:24, 45:3, 192:1}`; **127** bloques tocados
  por el saturado; el saturado **no** es unión de bloques completos.
- `Δ(U_25)` actúa trivialmente sobre las 2607 formas; el núcleo proyectivo
  de `P(U_25^3)` es trivial (`400` reps proyectivas = `8000/20` triplas).
- Los tres grupos preregistrados fallan rectangularidad y peso constante:
  - `P(S_{p'}^3)` orden 16: `rect=False`, `wc=False`, `β=216` (sat `β=90`).
  - `P(S_p^3)` orden 25: `rect=False`, `wc=False`, `β=448` (sat `β=128`).
  - `P(U_25^3)` orden 400: `rect=False`, `wc=False`, `β=172` (sat `β=38`).
- Censo exhaustivo de `P(U_25^3) = C4^2 × C5^2` (`15 × 8 = 120` subgrupos):
  **6 pasan** `rect∧wc`, **114 no**.
  - Los 6 que pasan son exactamente los subgrupos diagonales
    `{(1,h,h) : h ∈ H}` con `H ≤ U_25` de órdenes `1,2,4,5,10,20`
    (`h` en el cociente proyectivo; identidad + `gen(24,24)` + `gen(7,7)`
    combinados con `gen(6,6)`).
  - `H_FRONTERA_2PRIMARIA` (dependencia sólo de `H2`) es **False** en `(5,2,3)`.
  - `Perm(3)`-normalidad: **6** subgrupos invariantes; **no es suficiente**
    (fallan invariantes) ni **necesaria** (5 de los 6 que pasan no son
    `Perm(3)`-invariantes).
- La igualdad `β = Σ(b−1)(o−1)` se cumple en todos los casos medidos.

Lectura: la regularidad R5/Z27 no se transporta a `(5,2,3)`; la frontera
2-primaria era una medición local de R5, no una ley general. En `p=5` la
rectangularidad sobrevive sólo en la línea diagonal `(1,h,h)` del grupo
proyectivo.

---

## 1. Universo y clases R16 p=5

El censo HNF se generó con el enumerador exacto de R18/R21/R23 generalizado
a `p=5,K=2,m=3`. El conteo `2607` coincide con el preregistro R23
(`2607 = 445 + ...` no comparable; es el universo `(5,2,3)` propio).

| familia de clase | `n_modules` | tamaño | `D_vis` en la clase |
|---|---:|---:|---|
| `R25F000` | 7 | 45 | mixto: `(0,0,2):1,(0,1,2):6,(0,2,2):30,(1,2,2):7,(2,2,2):1` |
| `R25F001` | 8 | 1 | `(1,2,2):1` |
| `R25F002` | 10 | 12 | `(0,0,2):4,(0,1,2):7,(0,2,2):1` |
| `R25F003` | 11 | 79 | `(0,0,1):1,(0,1,2):62,(1,2,2):16` |
| `R25F004` | 12 | 111 | `(0,1,2):78,(1,2,2):33` |
| `R25F005` | 13 | 6 | `(1,2,2):6` |
| `R25F006` | 17 | 36 | `(0,1,2):24,(0,2,2):12` |
| `R25F007` | 18 | 12 | `(0,2,2):12` |
| `R25F008` | 20 | 101 | `(0,0,0):1,(0,0,1):12,(0,0,2):64,(0,1,2):21,(0,2,2):3` |
| `R25F009` | 21 | 136 | `(0,0,2):104,(0,1,2):24,(0,2,2):8` |
| `R25F010` | 22 | 244 | `(0,0,2):128,(0,1,2):76,(0,2,2):40` |
| `R25F011` | 23 | 48 | `(0,2,2):48` |
| `R25F012` | 24 | 36 | `(0,2,2):36` |
| `R25F013` | 24 | 792 | `(0,0,1):18,(0,0,2):450,(0,1,2):249,(0,2,2):75` |
| `R25F014` | 25 | 324 | `(0,1,2):144,(0,2,2):180` |
| `R25F015` | 26 | 264 | `(0,1,2):84,(0,2,2):180` |
| `R25F016` | 28 | 360 | `(0,0,2):24,(0,1,2):186,(0,2,2):150` |

La clasificación usó la misma firma `(n_modules, iso_sig_fixed)` de R16,
refinada por isomorfismo exacto (`module_key_fixed` / `backtrack_fixed`).
Hubo **0 colisiones de firma**: las 17 firmas ya son clases exactas; los
2590 tests confirman que cada grupo de firma es una sola clase. Las listas
completas de miembros HNF están en `resultado_h_ronda24.json` →
`base_523.clases[].members`.

---

## 2. Bloques R16 y acción proyectiva

`P(U_25^3) = (U_25)^3 / Δ(U_25)` tiene `20^3 / 20 = 400` elementos. La
diagonal `Δ(U_25)` actúa trivialmente sobre las 2607 formas, de modo que la
firma de bloque sobre las `20^3 = 8000` triplas equivale exactamente a la
firma sobre las 400 reps proyectivas `(1,b,c)`.

Firma de bloque de cada forma: secuencia de clases R16 a lo largo de las
400 acciones proyectivas. Resultado:

| tamaño de bloque | nº de bloques |
|---:|---:|
| 1 | 992 |
| 3 | 28 |
| 4 | 104 |
| 11 | 4 |
| 31 | 24 |
| 45 | 3 |
| 192 | 1 |

- **1156 bloques** en total; `1156` bloques refinan las 17 clases (verificado).
- **127** bloques tienen intersección no vacía con el saturado `D_vis=(0,0,2)`.
- El saturado **no** es unión de bloques completos (`saturado_union_de_bloques=False`).
- Equivariancia R16: `1/1` en los tres grupos preregistrados (y por tanto
  en todo subgrupo de ellos), con `max_bloques_imagen=1`.

---

## 3. Tres grupos preregistrados

`U_25` es cíclico de orden 20 (`2` es generador); `S_{p'}=<7>` orden 4
(mansa) y `S_p=<6>` orden 5 (Bockstein). Se probaron:

| grupo | orden | conjunto | B | O | V | E | C | β | rect | wc | star |
|---|---:|---|---:|---:|---:|---:|---:|---:|---|---|---|
| `P(S_{p'}^3)` | 16 | U | 1156 | 249 | 1405 | 1515 | 106 | 216 | False | False | False |
| `P(S_{p'}^3)` | 16 | sat | 127 | 67 | 194 | 265 | 19 | 90 | False | False | False |
| `P(S_p^3)` | 25 | U | 1156 | 735 | 1891 | 2111 | 228 | 448 | False | False | False |
| `P(S_p^3)` | 25 | sat | 127 | 151 | 278 | 375 | 31 | 128 | False | False | False |
| `P(U_25^3)` | 400 | U | 1156 | 105 | 1261 | 1403 | 30 | 172 | False | False | False |
| `P(U_25^3)` | 400 | sat | 127 | 19 | 146 | 177 | 7 | 38 | False | False | False |

En todos: `β = β_poly = Σ(b−1)(o−1)`; todos tienen componentes no-estrella
(`14`, `24`, `6` en universo; `5`, `4`, `1` en saturado, respectivamente).
Ninguno de los tres grupos preregistrados es rectangular con peso constante.

---

## 4. Censo de los 120 subgrupos de `P(U_25^3)`

Como `U_25 ≅ C4 × C5` (coprimos), `P(U_25^3) ≅ C4^2 × C5^2`; todo subgrupo
es producto `H_2 × H_3` con `H_2 ≤ C4^2` (15 subgrupos) y `H_3 ≤ C5^2`
(8 subgrupos): **120** pares.

- `rect∧wc` en universo y saturado: **6/120** pasan, **114/120** fallan.
- **Dependencia de `H2`: False.** Un mismo `H2` puede pasar con un `H3` y
  fallar con otro (por ejemplo `H2=1` pasa con `H3=1` y `H3=<diag(6,6)>`,
  pero falla con las demás líneas de `C5^2`).
- Consistencia universo/saturado: **True** en los 120 (`rect` y `wc` iguales
  en 2607 y 775).
- **Los 6 que pasan son exactamente los diagonales `{(1,h,h)}`**:

| orden | `H2` | `H3` | B | O | E | C | β(U) | β(sat) | perm3 |
|---:|---|---|---:|---:|---:|---:|---:|---:|---|
| 1 | `1` | `1` | 1156 | 2607 | 2607 | 1156 | 0 | 0 | True |
| 2 | `ord2:gen(24,24)` | `1` | 1156 | 1371 | 2455 | 594 | 522 | 246 | False |
| 4 | `ord4:gen(7,7)` | `1` | 1156 | 753 | 2379 | 313 | 783 | 369 | False |
| 5 | `1` | `ord5:gen(6,6)` | 1156 | 1167 | 2607 | 372 | 656 | 384 | False |
| 10 | `ord2:gen(24,24)` | `ord5:gen(6,6)` | 1156 | 651 | 2455 | 202 | 850 | 438 | False |
| 20 | `ord4:gen(7,7)` | `ord5:gen(6,6)` | 1156 | 393 | 2379 | 117 | 947 | 465 | False |

- `Perm(3)`-normalidad: 6 subgrupos invariantes; **suficiente=False**
  (al menos uno invariante falla) y **necesaria=False** (5 pasan sin ser
  invariantes).
- Lectura: en `(5,2,3)` la rectangularidad con peso constante no está
  gobernada por la proyección 2-primaria; sobrevive sólo en la línea
  diagonal `(1,h,h)` de `P(U_25^3)`.

---

## 5. Demarcación, falsadores y siguiente corte

**Medido en esta ronda (exacto, sobre `(5,2,3)` / `Z125`):**

- 2607 HNF, 775 saturadas, 17 clases exactas R16 (2590 tests, 0 fallos),
  1156 bloques R16, 127 bloques saturados.
- `Δ(U_25)` trivial sobre las 2607 formas; núcleo proyectivo trivial;
  `β=β_poly` en los 120 subgrupos.
- Censo exhaustivo de 120 subgrupos; 6 pasan y son exactamente los 6
  diagonales `(1,h,h)`; `H_FRONTERA_2PRIMARIA` falsada en este universo.
- Pruebas `test_ronda24.py` (5 tests) RC 0; `ALL_CHECKS_PASSED` estructural
  (la falsación de la hipótesis preregistrada no es un fallo de la sonda).

**No afirmado / pendiente:**

- No es teorema general para todo `(p,K,m)`: es una medición exhaustiva en
  `(5,2,3)` con `K=2`. La supervivencia de la línea diagonal `(1,h,h)` es
  una regularidad observada, no una ley probada.
- Falsadores siguientes: medir `(7,2,3)` o `(5,3,3)`; probar si la línea
  diagonal sobrevive con `K>2`; derivar la fórmula de `β` para `(5,2,3)` y
  contrastarla con los valores `0,522,783,656,850,947`.
- El hueco preregistrado de R23 (`PENDIENTE_DE_CLASES_R16_PARA_P5`) queda
  cerrado por esta ronda.

---

## 6. Reproducción y sellos

```bash
cd /Users/marlene/archivo-frio/nota_h_ronda24_heldout_p5_523
PYTHONHASHSEED=0 python3.12 -B sonda_h_ronda24.py   # ~141 s, RC 0, ALL_CHECKS_PASSED
python3.12 -B -m unittest test_ronda24.py -v          # 5 tests, RC 0
shasum -a 256 -c LIB_SHA256SUMS.txt
shasum -a 256 -c MANIFEST.sha256
```

El script fuerza `PYTHONHASHSEED=0` por re-exec para que el orden de
backtracking sea determinista; sin esa fijación el tiempo de refinamiento
exacto puede variar (la medición es la misma, pero el orden de candidatos
no). `LIB_SHA256SUMS.txt` fija las 7 dependencias R16/R14/R18/R8 copiadas
byte a byte; `MANIFEST.sha256` incluye `lib/` y todos los archivos de la
ronda.
