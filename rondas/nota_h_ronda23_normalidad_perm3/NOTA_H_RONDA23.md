# NOTA H — Ronda 23 (Pestaña 8)

Fecha: 2026-12-21
Tema: `H_NORMALIDAD_PERM3`, censo exhaustivo de los 30 subgrupos de
`P(U_9^3) = C_2^2 × C_3^2`, anatomía de las 36 celdas críticas y frontera
real `H_FRONTERA_2PRIMARIA`.

Dependencias: Rondas 16, 18, 19, 20, 21, 22.
Script: `sonda_h_ronda23.py` (`python3.12 -B`, int/Fraction, cero floats en
invariantes algebraicos).
Entrada compacta: `clases_r16_445.json` (64 clases exactas R16; sha256
`837198fc49f569b3f99a0adbbf640f4c359848bd2b303be477571188d60c7a2e`,
copia idéntica a R21/R22).
Datos: `resultado_h_ronda23.json`.
Pruebas: `test_ronda23.py` (11 tests, RC 0, 0.001 s).
Sellado durable: `MANIFEST.sha256` + `ORIGEN_RONDA23.txt`.

---

## 0. Demarcación epistémica

**Medido/sellado en esta ronda (ejecución fresca en esta sesión):**

* Reproducción exacta del universo R5/Z27: 445 formas HNF, 64 clases
  exactas, 324 bloques R16 (`{1:265,2:36,3:18,6:1,12:4}`), 117 saturadas
  `D_vis=(0,0,2)`, 69 bloques saturados.
* `Δ(U_9)` actúa trivialmente sobre las 445 formas y el núcleo global de
  `U_9^3` es exactamente la diagonal (tamaño 6); el grupo proyectivo
  `P(U_9^3)` tiene 36 elementos.
* Tabla de incidencia bloque × órbita para los 9 grupos pedidos más
  `P(C_2^3)×L_0`, en 445 y en 117 saturadas.
* Censo **exhaustivo** de los 30 subgrupos de `P(U_9^3)=C_2^2×C_3^2`.
* Anatomía de las 36 celdas críticas en `P(C_2^3)` sobre 117 sat y en
  `P(C_3^3)` sobre 445, firmas R16 exactas y hashes SHA-256.
* Isomorfismo explícito de los dos grafos asimétricos de R22 vía `(0↔2)`.
* `(3,2,2)` (23 formas) y `(5,2,2)` (45 formas): la diagonal actúa
  trivialmente y `P(U^2)` tiene rango 1 → degenerados para la frontera.
* `(5,2,3)`: 60 543 candidatas triangulares superiores → 2 607 formas;
  `Δ(U_25)` actúa trivialmente sobre las 2 607; `U_25 ≅ C_4 × C_5`.

**Regularidad medida (no teorema general):**

* En R5/Z27, la rectangularidad con peso constante es exacta para los 30
  subgrupos y coincide con `H2 ∈ {1, C_2^2}` (12/30 pasan, 18/30 fallan),
  independiente de `H3`. Se etiqueta `H_FRONTERA_2PRIMARIA` como
  regularidad exhaustiva en este universo, no como ley general.
* La equivariancia R16 (`1/1` en todos los grupos) **es un teorema de
  bloques**: la firma R16 de `H` es una función sobre las 216 triplas de
  `U_9^3`, y `sig(gH)` es el reetiquetado/desplazamiento de `sig(H)` por
  `g`; por tanto todo subgrupo `G ≤ U_9^3` preserva la partición. No es un
  falsador.

**Pendiente:**

* El grafo bloque × órbita completo de `(5,2,3)` requiere las clases
  exactas R16 para `p=5` (firma sobre `20^3=8000` triplas); se preregistra
  y no se ejecuta aquí.
* El puente de producto es solo diseño de esquema JSON; no hay commits ni
  cambios en repos de producto.

---

## 1. Resultados R23 — grupos y retículo

`B` bloques, `O` órbitas, `V=B+O`, `E` pares no vacíos, `C` componentes,
`beta=E−V+C`, `rect` = componentes `K_(b,o)` completas con peso constante,
`star` = todas con `min(b,o)=1`.

| grupo | orden | subconjunto | B | O | V | E | C | beta | rect | wc | star |
|---|---:|---|---:|---:|---:|---:|---:|---:|---|---|---|
| `P(U_9^3)` | 36 | 445 | 324 | 103 | 427 | 358 | 69 | 0 | True | True | True |
| `P(U_9^3)` | 36 | 117 sat | 69 | 19 | 88 | 78 | 10 | 0 | True | True | True |
| `P(C_3^3)` | 9 | 445 | 324 | 241 | 565 | 421 | 156 | 12 | True | True | False |
| `P(C_3^3)` | 9 | 117 sat | 69 | 49 | 118 | 93 | 25 | 0 | True | True | True |
| `P(C_2^3)` | 4 | 445 | 324 | 163 | 487 | 382 | 123 | 18 | True | True | False |
| `P(C_2^3)` | 4 | 117 sat | 69 | 39 | 108 | 102 | 24 | 18 | True | True | False |
| `L_0=<(1,4,7)>` | 3 | 445 | 324 | 265 | 589 | 421 | 180 | 12 | True | True | False |
| `L_0=<(1,4,7)>` | 3 | 117 sat | 69 | 57 | 126 | 93 | 33 | 0 | True | True | True |
| `P(C_2^3)×L_0` | 12 | 445 | 324 | 109 | 433 | 358 | 75 | 0 | True | True | True |
| `P(C_2^3)×L_0` | 12 | 117 sat | 69 | 21 | 90 | 78 | 12 | 0 | True | True | True |
| `eje_2=<(8,1,1)>` | 2 | 445 | 324 | 257 | 581 | 415 | 190 | 24 | False | False | False |
| `eje_2=<(8,1,1)>` | 2 | 117 sat | 69 | 65 | 134 | 107 | 39 | 12 | False | False | False |
| `eje_3=<(4,1,1)>` | 3 | 445 | 324 | 301 | 625 | 445 | 204 | 24 | True | True | False |
| `eje_3=<(4,1,1)>` | 3 | 117 sat | 69 | 69 | 138 | 117 | 37 | 16 | True | True | False |
| `asym_col0_ord6` | 6 | 445 | 324 | 185 | 509 | 415 | 130 | 36 | False | False | False |
| `asym_col0_ord6` | 6 | 117 sat | 69 | 41 | 110 | 107 | 23 | 20 | False | False | False |
| `asym_pair01_simul_ord6` | 6 | 445 | 324 | 185 | 509 | 415 | 130 | 36 | False | False | False |
| `asym_pair01_simul_ord6` | 6 | 117 sat | 69 | 41 | 110 | 107 | 23 | 20 | False | False | False |

R22 se reproduce literalmente en `P(U_9^3)`, `P(C_3^3)`, `P(C_2^3)` y los
dos asimétricos. Equivariancia R16: `fraccion_bloques_preservados=1/1`,
`tasa_ruptura=0`, `max_bloques_imagen=1` en los 9 grupos.

### 1.1 Advierte la regla preinscrita: `eje_3` NO rompe

La regla ejecutable decía:

> adoptar `H_NORMALIDAD_PERM3` si `L_0` y `P(C_2^3)×L_0` son `rect=True` con
> peso constante **y ambos ejes puros rompen rect o pesos**.

Resultado literal:

* `L_0_es_rect_peso_constante = True` (445 y 117 sat; beta 12 y 0).
* `P_C2_3_x_L0_es_rect_peso_constante = True` (445 y 117 sat; beta 0,
  bosque de estrellas).
* `eje_2_puro_rompe = True` (`rect=False`, `wc=False`, beta 24/12;
  aparecen `K_(1,8)_w_mixed`).
* `eje_3_puro_rompe = False` (`rect=True`, `wc=True`, beta 24/16; todos
  los pesos son 1; 445: 4×`K_(3,2)` + 4×`K_(3,3)` no-estrella, beta
  `4·2+4·4=24`; 117 sat: 4×`K_(3,3)` beta 16).
* Por tanto `premisa_ambos_ejes_puros_rompen = False` y
  `regla_estricta_preinscrita_adopta_H_NORMALIDAD_PERM3 = False`.

No se reinterpreta la regla: el veredicto estricto es NO ADOPCIÓN. La
predicción condicional sobre `L_0` y `P(C_2^3)×L_0` sí se confirma, pero la
condición de frontera “ambos ejes rompen” queda refutada por `eje_3`.

### 1.2 Censo exhaustivo de los 30 subgrupos de `P(U_9^3)`

Como `P(U_9^3) = C_2^2 × C_3^2` con `gcd(4,9)=1`, todo subgrupo es
`G = H_2 × H_3` (5 subgrupos de `C_2^2` × 6 de `C_3^2` = 30). Medidos
todos, en 445 y en 117 sat:

| proyección `H_2` | orden | nº `H_3` | ¿rect + wc (445 y 117)? | beta 445 (rango) |
|---|---:|---:|---|---|
| `1` | 1 | 6 | **True en todos** | `{0, 12, 24}` |
| línea `C_2` (3 líneas) | 2 | 6 | **False en todos** | `{16, 34, 36}` (sat `{0, 20}`) |
| `C_2^2` (completo) | 4 | 6 | **True en todos** | `{0, 18, 22}` |

* `n_subgrupos = 30`, `n_rect_peso_constante = 12`, `n_no_rect = 18`.
* Criterio exacto verificado: `rect ∧ wc ⇔ H_2 ∈ {1, C_2^2}`, con `H_3`
  arbitrario, tanto en 445 como en 117 sat.
* Todos los 18 fallos tienen `H_2` una línea de orden 2 y rompen a la vez
  `rect` y `wc` (con `K_(1,8)_w_mixed`).
* Subgrupos `Perm(3)`-invariantes: exactamente 6 (`{1}`, `L_0`,
  `P(C_2^3)`, `P(C_3^3)`, `P(C_2^3)×L_0`, `P(U_9^3)`), los 6 pasan.
* Pero **6 subgrupos `Perm(3)`-no-invariantes también pasan**: las 3 líneas
  de `C_3` no-invariantes solas (`beta=24`, orden 3) y acopladas a
  `P(C_2^3)` (`beta=22`, orden 12). Todos los `H_2=1` o `C_2^2` con `H_3`
  arbitrario son rectangulares.

Conclusión medida (exploratoria exacta en R5):

> `H_NORMALIDAD_PERM3` es **suficiente pero no necesaria**. La frontera
> real en R5 es `H_FRONTERA_2PRIMARIA`: la rectangularidad con peso
> constante depende solo de que la proyección 2-primaria `H_2` sea trivial
> o completa `C_2^2`; el eje 3-primario (`Bockstein`) no rompe por sí solo.

Esto encaja con R18 (`H_BUNDLE_BOCKSTEIN`): la parte unipotente/Bockstein
(orden 3) mueve la fibra sin destruir la geometría bipartita; es la parte
mansa de signos (`C_2`) en una línea asimétrica la que produce pesos
mezclados.

---

## 2. Anatomía de las 36 celdas críticas

### 2.1 `P(C_2^3)` sobre 117 sat — 3 × `K_(4,3)`

* 3 componentes: cada una `b=4` bloques, `o=3` órbitas, 12 HNF; total 12
  bloques, 9 órbitas, 36 HNF.
* Estabilizadores en `P(C_2^3)` (orden 4): **triviales** para las 36
  formas (`{"1":36}`); todas las órbitas `P(C_2^3)` tienen tamaño 4.
* Acción de `P(C_3^3)` sobre los 12 bloques: **4 órbitas de tamaño 3**
  (`[3,3,3,3]`), no transitiva.
* Acción de `P(U_9^3)` sobre las 36 formas: **1 sola órbita de tamaño 36**
  (`36 = |P(U_9^3)|`), no 3 de tamaño 12. Sobre los 12 bloques: 1 órbita
  de tamaño 12.
* Componentes (bloques, órbitas): `[305,310,313,314]×[91,100,108]`,
  `[306,309,311,316]×[92,97,110]`,
  `[307,308,312,315]×[94,98,107]`.

### 2.2 `P(C_3^3)` sobre 445 — 6 × `K_(3,2)`

* 6 componentes: cada una `b=3` bloques, `o=2` órbitas, 6 HNF; total 18
  bloques (todos de tamaño 2), 12 órbitas `P(C_3^3)` (tamaño 3 cada una),
  36 HNF.
* **Saturación:** las 36 formas están en `445\117` (`0` en saturado); los
  18 bloques y las 12 órbitas están íntegramente fuera de 117; la
  saturación **no corta** bloques ni órbitas.
* Acción de `P(C_2^3)` sobre las 36 formas: 9 órbitas de tamaño 4; sobre
  los 18 bloques: 9 órbitas de tamaño 2.
* Acción de `P(U_9^3)` sobre las 36 formas: **3 órbitas de tamaño 12**
  (`[12,12,12]`), no una de tamaño 36.
* Componentes: `[268,281,283]×[198,199]`, `[270,282,284]×[215,216]`,
  `[272,276,279]×[217,219]`, `[274,277,280]×[218,220]`,
  `[290,294,297]×[227,230]`, `[292,295,298]×[228,229]`.

### 2.3 Firma R16 exacta que distingue los bloques críticos

Cada bloque es una firma de 216 etiquetas de clase sobre las 216 triplas
de unidades. Los dos conjuntos críticos tienen histogramas de clase
**únicos** y constantes en todos sus bloques:

| conjunto crítico | nº bloques | tamaño bloque | histograma exacto de etiquetas (suma 216) | exclusivo fuera del conjunto |
|---|---:|---:|---|---|
| `crit3` (sat, no-estrella `K_(4,3)`) | 12 | 3 | `R5F050:18, R5F058:36, R5F063:162` | True |
| `crit2` (no-sat, no-estrella `K_(3,2)`) | 18 | 2 | `R5F012:36, R5F015:72, R5F021:108` | True |

“3 etiquetas distintas” **no** separa del resto (102 bloques del resto
también tienen 3 etiquetas); lo que separa exactamente es el histograma
de clases anterior. Las firmas completas de 216 etiquetas están en
`resultado_h_ronda23.json` (`firma_exacta_primer_crit3`,
`firma_exacta_primer_crit2`, `sha256_firmas_crit3` con 12 hashes y
`sha256_firmas_crit2` con 18 hashes). Ejemplos:

* `crit3[0]` (block 305), SHA-256:
  `6875631d12a5a99eec9420cbf86fd398d20ad61a50d4c631f7eaf8bee9b809ae`
* `crit2[0]` (block 268), SHA-256:
  `0a5d589c54b2e8e1511d39e6bfb63fbe00102a03ce776112cc9b8010be5ca9f2`

---

## 3. Isomorfismo `(0↔2)` de los asimétricos R22

`sigma` = intercambio de columnas `0↔2` + HNF canónica:

* biyección en las 445 formas: True;
* preserva la partición R16 (`sigma_preserva_bloques_R16`): True;
* mapa de bloques (324) biyectivo: True; mapa de órbitas (185) biyectivo:
  True;
* mapa de aristas `(block_of[i], orb_col0[i]) ↦
  (block_of[sigma(i)], orb_pair[sigma(i)])`: True en las 445;
* grafos isomorfos vía `swap`: **True**.

Los índices ordenados de órbita no coinciden uno a uno (por el criterio
de orden), pero los conjuntos de órbitas sí coinciden bajo `sigma`; las
estadísticas son idénticas: `324/185/509/415/130/36` en 445 y
`69/41/110/107/23/20` en 117.

---

## 4. Held-out preregistrado y rechazo de `m=2`

### 4.1 `m=2` es degenerado (verificado)

| caso | formas | unidades | Δ(U) trivial en formas | orden `P(U^2)` | rango |
|---|---:|---:|---|---:|---:|
| `(3,2,2)` | 23 | 6 | True | 6 | 1 |
| `(5,2,2)` | 45 | 20 | True | 20 | 1 |

Por tanto no se usan `(3,2,2)` ni `(5,2,2)` para la frontera
simétrico/asimétrico: `P(U^2) ≅ U` tiene rango 1.

### 4.2 Candidato `(5,2,3)` (preparado, no ejecutado en bloques)

* 60 543 candidatas triangulares superiores → **2 607 formas** HNF.
* `Δ(U_25)` actúa trivialmente sobre las 2 607 formas (verificado).
* `U_25 ≅ C_4 × C_5` (coprimos):
  - `S_{p'}` mansa `= <7> = {1,7,18,24}` (orden 4);
  - `S_p` Bockstein `= <6> = {1,6,11,16,21}` (orden 5).
* Grupos previstos: `S_{p'}^3` proyectivo (mansa pura), `S_p^3`
  proyectivo (Bockstein puro), `U_25^3/Δ(U_25)` completo.
* Estado: **PENDIENTE_DE_CLASES_R16_PARA_P5**; la firma de bloque exige
  `20^3 = 8000` triplas y clases exactas R16 de `(5,2,3)`, no presentes en
  cache.
* Predicción preregistrada de `H_FRONTERA_2PRIMARIA`: en `(5,2,3)` la
  rectangularidad dependerá de la proyección 2-primaria `S_{p'}`, no de
  `Perm(3)`-normalidad; `S_p` puro no debería romper por sí solo.

---

## 5. Puente de producto (solo diseño, sin commits)

Destino: gate determinista de fuga de simetría para
`merge-lattice-governor`, con validación cruzada en
`exact-lattice-quantiles` y `cohomologia-consistencia-ia`. Esquema JSON
mínimo propuesto `h_gate_v1`:

```json
{
  "esquema": "h_gate_v1",
  "clasificacion": "star | rect_controlado | ruptura_asimetrica",
  "beta": 0,
  "rect": true,
  "peso_constante": true,
  "fraccion_bloques_equivariantes": {"num": 1, "den": 1, "exacto": "1/1"},
  "subgrupos_invariantes_roto": [],
  "estrato": "445 | 117_sat",
  "normalizacion_Perm3": true,
  "frontera_medida": "H2_trivial_o_full | H2_linea | no_aplicable",
  "capacidad": {
    "puede_decir": [
      "si la incidencia es bosque de estrellas, rectangulo controlado o ruptura asimetrica",
      "beta exacto y constancia de pesos en el universo medido",
      "si la particion de bloques R16 es equivariante bajo el grupo probado"
    ],
    "no_puede_decir": [
      "leyes generales fuera de (p,K,m) medido",
      "causa semantica del fallo en el sistema de origen",
      "equivalencia con otros frentes sin su propio recibo"
    ]
  }
}
```

Diccionario operativo:

* `star` (`beta=0`, peso constante): clausura/merge limpio.
* `rect_controlado` (`beta>0`, `rect=True`, peso constante): entrelazado
  simétrico controlado, deuda `beta=Σ(b−1)(o−1)` homogénea y auditable.
* `ruptura_asimetrica` (`rect=False` o pesos mezclados): fuga asimétrica
  de simetría (equivale a los `K_(1,8)_w_mixed` medidos).

No se escribió código en repos de producto ni se hizo commit/push.

---

## 6. Conexiones y ramas abiertas

* **R24 (held-out `(5,2,3)`)**: construir la firma de clases R16 para
  `p=5`; 2 607 formas y 8 000 triplas (`20^3`) son el costo dominante.
  Alternativa barata: precomputar la acción de las 8 000 triplas con
  representación canónica y reutilizarla, o probar primero `(3,2,4)` /
  `(3,3,2)` con cache propio.
* **Demostrar `H_FRONTERA_2PRIMARIA`**: explicar por qué las líneas `C_2`
  rompen y `C_2^2` no; candidato algebraico: la acción de signos en la
  parte mansa induce pesos no constantes, promediados por el cubo completo
  `C_2^2`. Formalizar como lema de signos/bloques (teorema de bloques, no
  falsador) y contrastar con la parte Bockstein.
* **Cohomología/Čech**: `beta` como rango de ciclo del grafo bipartito;
  relacionar el fallo `H_2`-línea con una obstrucción `H^1` del diagrama
  `clases → bloques`, y el éxito `C_2^2` con su anulación.
* **Matroides/códigos**: bloques R16 como sistema de imprimitivity; el
  censo 30 sugiere que el cociente relevante es la proyección al cociente
  2-primario, no el cubo simétrico `S^3`.
* **Topología proyectiva / holografía**: `P(U_9^3)` como toro proyectivo
  `C_2^2×C_3^2`; la parte 2-primaria se comporta como signo/reflexión y la
  3-primaria como fibra de Bockstein. El límite continuo/compresión queda
  como analogía programática, no como resultado.
* **Producto**: promover el esquema `h_gate_v1` a `merge-lattice-governor`
  solo tras el held-out y con revisión de `git status` + tests antes de
  cualquier commit (no push).

---

## 7. Reproducción y sellos

```bash
cd ~/archivo-frio/nota_h_ronda23_normalidad_perm3/
python3.12 -B sonda_h_ronda23.py        # 3.03 s, ALL_CHECKS_PASSED
python3.12 -B -m unittest test_ronda23.py -v   # 11 tests, RC 0
shasum -a 256 -c MANIFEST.sha256
```

Sellos: `SHA256SUMS_h_ronda23.txt` (5 archivos nucleares) y
`MANIFEST.sha256` (todos los ficheros del directorio). Ronda 22 queda
byte-idéntica (`shasum -a 256 -c` OK).
