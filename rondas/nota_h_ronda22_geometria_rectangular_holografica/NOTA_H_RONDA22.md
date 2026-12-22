# NOTA H — Ronda 22 (Pestaña 8)

Fecha: 2026-12-21
Tema: geometría proyectiva/holográfica de la incidencia bloque × órbita.
Hipótesis `H_RECTANGULAR_SIMETRICO`; frontera asimétrica y plan de expansión.

Dependencias: Rondas 16, 18, 19, 20, 21.
Script: `sonda_h_ronda22.py` (`python3.12 -B`, int/Fraction, cero floats).
Entrada compacta: `clases_r16_445.json` (64 clases exactas R16; sha256
`837198fc49f569b3f99a0adbbf640f4c359848bd2b303be477571188d60c7a2e`).
Datos: `resultado_h_ronda22.json`.
Pruebas: `test_ronda22.py` (6 tests, RC 0, 0.001 s).
Sellado durable: `MANIFEST.sha256` + `ORIGEN_RONDA22.txt`.

---

## 0. Hipótesis rectora de esta pestaña

**`H_RECTANGULAR_SIMETRICO`:** sobre `R5/Z27` (445 HNF, 64 clases exactas,
324 bloques mínimos R16), para cada subgrupo simétrico `S^3` de `U_9^3`
(`S=<g>≤U_9` de orden 6, 3 o 2, actuando igual en las 3 coordenadas), cada
componente conexa del grafo bipartito **bloque × órbita** es un `K_(b,o)`
completo con **peso de intersección constante `w`**:

```
Inc(R5) = [⊔ componentes K_(b,o)(w)]      beta = E - V + C = Σ (b-1)(o-1)
```

Consecuencias falsables:

1. El grupo completo `G=U_9^3` (`S=U_9`, orden 6) es **bosque de estrellas**:
   todo componente tiene `min(b,o)=1`, `beta=0` en 445 y en 117 saturadas.
2. Los subgrupos simétricos propios (`S` orden 3 o 2) siguen siendo
   **rectangulares** (`K_(b,o)` completo, peso constante) pero pueden tener
   componentes no-estrella con `beta>0` (`K_(3,2)` o `K_(4,3)`).
3. Un subgrupo **asimétrico** (una columna, o dos columnas simultáneas)
   rompe la rectangularidad y la constancia de pesos; es la frontera de
   validez de la geometría proyectiva simétrica.

R22: **`ALL_CHECKS_PASSED`** en 3.83 s; 6/6 grupos × 2 subconjuntos
(universo 445 y saturado 117) según lo enunciado.

---

## 1. Tabla de verificación R22

`B` bloques, `O` órbitas, `V=B+O`, `E` pares no vacíos, `C` componentes,
`beta=E-V+C`, `rect` = todas las componentes `K_(b,o)` completas y de peso
constante, `star` = todas con `min(b,o)=1`.

| grupo | acción | subconjunto | B | O | V | E | C | beta | rect | star |
|---|---|---|---:|---:|---:|---:|---:|---:|---|---|
| `sim_full_S_ord6` | `U_9^3` completo | 445 | 324 | 103 | 427 | 358 | 69 | 0 | True | True |
| `sim_full_S_ord6` | `U_9^3` completo | 117 sat | 69 | 19 | 88 | 78 | 10 | 0 | True | True |
| `sim_S_ord3` | `<4>^3`, orden 3 | 445 | 324 | 241 | 565 | 421 | 156 | 12 | True | False |
| `sim_S_ord3` | `<4>^3`, orden 3 | 117 sat | 69 | 49 | 118 | 93 | 25 | 0 | True | True |
| `sim_S_ord2` | `<8>^3`, orden 2 | 445 | 324 | 163 | 487 | 382 | 123 | 18 | True | False |
| `sim_S_ord2` | `<8>^3`, orden 2 | 117 sat | 69 | 39 | 108 | 102 | 24 | 18 | True | False |
| `ctrl_diagonal_ord6` | diagonal `g·I` | 445 | 324 | 445 | 769 | 445 | 324 | 0 | True | True |
| `ctrl_diagonal_ord6` | diagonal `g·I` | 117 sat | 69 | 117 | 186 | 117 | 69 | 0 | True | True |
| `asym_col0_ord6` | solo columna 0 | 445 | 324 | 185 | 509 | 415 | 130 | 36 | False | False |
| `asym_col0_ord6` | solo columna 0 | 117 sat | 69 | 41 | 110 | 107 | 23 | 20 | False | False |
| `asym_pair01_simul_ord6` | columnas 0,1 simultáneas | 445 | 324 | 185 | 509 | 415 | 130 | 36 | False | False |
| `asym_pair01_simul_ord6` | columnas 0,1 simultáneas | 117 sat | 69 | 41 | 110 | 107 | 23 | 20 | False | False |

Comprobaciones adicionales: `beta_eq_poly=True` para los 3 simétricos;
`all_complete_bipartite=True` para los 6 simétricos; suma de pesos = 445
(universo) y 117 (saturado); todas las órbitas son homogéneas en `D_vis`;
el control diagonal `g·I` actúa trivialmente y da bosque de estrellas.

### 1.1 Familias de componentes y β

| grupo | conjunto | familias `K_(b,o)(w)` | beta |
|---|---|---|---:|
| `sim_full_S_ord6` | 445 | `(1,1)w1:3, (1,3)w1:6, (1,3)w4:1, (1,6)w1:1, (1,6)w2:3, (2,1)w1:18, (2,1)w2:9, (4,1)w1:4, (6,1)w1:9, (6,1)w2:3, (12,1)w1:10, (12,1)w3:1, (36,1)w1:1` | 0 |
| `sim_full_S_ord6` | 117 sat | `(1,3)w1:1, (1,3)w4:1, (1,6)w2:1, (6,1)w1:3, (12,1)w1:3, (12,1)w3:1` | 0 |
| `sim_S_ord3` | 445 | `(1,1)w1:55, (1,2)w1:18, (1,3)w1:6, (1,6)w1:1, (1,12)w1:4, (3,1)w1:58, (3,1)w3:4, (3,2)w1:6, (9,1)w1:4` | 12 |
| `sim_S_ord3` | 117 sat | `(1,3)w1:1, (1,12)w1:2, (3,1)w1:18, (3,1)w3:4` | 0 |
| `sim_S_ord2` | 445 | `(1,1)w1:3, (1,3)w1:6, (1,3)w4:1, (1,6)w1:1, (1,6)w2:3, (2,1)w1:45, (2,1)w2:18, (4,1)w1:43, (4,3)w1:3` | 18 |
| `sim_S_ord2` | 117 sat | `(1,3)w1:1, (1,3)w4:1, (1,6)w2:1, (2,1)w1:9, (4,1)w1:9, (4,3)w1:3` | 18 |

Los únicos componentes no-estrella simétricos son:
- `S` orden 3: **6 × `K_(3,2)`** con peso 1, que aportan
  `6·(3−1)(2−1) = 12 = beta` (sólo en 445; en 117 sat no hay no-estrella).
- `S` orden 2: **3 × `K_(4,3)`** con peso 1, que aportan
  `3·(4−1)(3−1) = 18 = beta` (en 445 y en 117 sat).

Los asimétricos: `beta=36` en 445 y `beta=20` en 117; aparecen componentes
`K_(1,8)` con pesos mezclados (p. ej. `K_1_8_w_mixed:1` en sat), y fallan a
la vez `rect` y `weight_const`.

---

## 2. Geometría proyectiva/holográfica del programa H

La lectura de las rondas 18–22 como una arquitectura de proyección:

```
BASE PROYECTIVA          P^{m-1}(F_p)  (líneas [c], peso k)
        │  cap K / D_vis; lifting mod p → mod p^K (Bockstein)
FIBRA DE ELEVACIÓN       (Z/p^(K-1))^(m-1)
                          k-1 coord. de soporte: acción A afín transitiva
                          m-k coord. de cero:    acción M multiplicativa
        │  invariantes: SNF e, Z_M(t), lambda, Delta_p
FAMILIAS SNF             # perfiles = C(K-M+t,t); puros: r=m o D_r=0
        │
SIMETRÍAS / COCIENTES    U_1^m/diag (local filtrada) → órbitas B(p,K)^{⊗(m-k)}·p^...
                          U_q^m (global) → clases R16 → bloques R16 → órbitas G
        │
GRAFO DE INCIDENCIA      bloques × órbitas = ⊔ K_(b,o)(w)
                          beta = E−V+C = Σ (b−1)(o−1)
```

### 2.1 Caminos

1. **Camino de elevación:** `V=L mod p → Q=L mod p^K`; la obstrucción
   Bockstein decide si un vector/base se eleva; la fibra tiene dimensión
   `Delta_p·Z(0) = (K−1)(m−1)`.
2. **Camino de gauge:** `r=1+p s` actúa como `x↦ s c + (1+p s)x` en
   coordenadas de soporte (transitivo libre) y como `x↦ r x` en ceros
   (estratificado por `v_p(x)` y primer dígito módulo p).
3. **Camino de cap:** `D_vis` capada en `K`; al perder el cap aparecen
   familias binomiales `C(K-M+t,t)` de perfiles SNF.
4. **Camino de transición de clases:** cadena de 216 unidades `u` que define
   la firma del bloque mínimo; el bloque codifica la órbita de clases.
5. **Camino de órbita:** `G=U_q^m` conecta formas; la órbita puede atravesar
   clases.
6. **Camino de incidencia:** bloque ↔ órbita; el ciclo de menor longitud es
   un rectángulo `K_(b,o)` con `b,o≥2`, y su rango de ciclo
   `(b−1)(o−1)` es el **defecto holográfico** `beta`.

### 2.2 Grados de libertad

- **Fibra local:** `(K−1)(m−1)` parámetros en `Z/p^(K−1)`; `Delta_p=K−1`,
  `Z(0)=m−1`.
- **Coordenadas de soporte:** `k−1` grados libres, cada uno una órbita
  completa de tamaño `p^(K−1)`.
- **Coordenadas de cero:** `m−k` distribuciones `B(p,K)` con
  `{1:p} ∪ {p^j:p−1, j=1..K−2}`.
- **Ambigüedad por cap:** `C(K−M+t,t)` perfiles SNF indistinguibles con la
  misma observación `D_vis`.
- **Incidencia:** grados `b` y `o` de cada componente; `beta` cuenta ciclos
  ocultos; `star` (`min(b,o)=1, beta=0`) es proyección limpia.

### 2.3 Puntos de conexión (internos y externos)

| frente | objeto de conexión | invariante compartido |
|---|---|---|
| R16 `bloques` | sistema de bloques mínimo por firma de clases | 324 bloques, `K_(b,o)` |
| R18 `estrato` | saturación `D_vis=(0,…,K)` | `Δ_p`, `ω`, fibra `p^((K−1)(m−1))` |
| R19 `perfil` | SNF exacta, `Z_M(t)`, `λ`, `Δ_p` | `C(K−M+t,t)`, pureza |
| R20 `fórmulas` | perfiles cap y órbitas `U_1` | `B(p,K)^{⊗(m−k)}` |
| R21 `cruce` | bloques × órbitas × clases | 78 pares, 3 bloques multi-órbita |
| R22 `geometría` | `S^3` simétrico y frontera asimétrica | `β=E−V+C`, `K_(b,o)(w)` |
| `cruce_puentes` | `Z_M(t)`, `λ_j`, `Δ_p` | identidades SNF |
| `cohomologia-consistencia-ia` | `bockstein.py::rango_bockstein` | obstrucción de elevación invertida |
| `merge-lattice-governor` | grados de libertad / clausura de Moore | núcleo oculto por proyección |
| `exact-lattice-quantiles` | `coverage_kernel` exacto | fibras de una cobertura |
| `platino-labs` | geometría de retículo proyectivo | base proyectiva vs lifting no proyectivo |

No se afirma isomorfismo literal entre frentes externos: se comparte la
forma de invariante (fibra/kernel/grados de libertad) y el criterio de
falsabilidad exacta.

### 2.4 Familias

- **Familia de censos** `(p,K,m)` exhaustivos; R20 cubre 15 censos y 14 447
  formas.
- **Familia SNF** por `D_vis`: `C(K−M+t,t)` perfiles; puros vs mixtos.
- **Familia de órbitas** por peso `k`: `B(p,K)^{⊗(m−k)}` escalado por
  `p^((K−1)(k−1))`.
- **Familia de estrellas/rectángulos** por grupo simétrico `S^3` y por
  componente: `K_(b,o)(w)`, con `β=Σ(b−1)(o−1)`.
- **Familias futuras** (hipótesis): polinomios de Hall de subgrupos de
  `(Z/p^K)^m`; celdas de Schubert/Grassmann p-ádico para órbitas
  unipotentes; retículo de bloques y su grupo cociente; códigos duales y
  polinomio de Tutte del soporte.

---

## 3. Posibilidades de expansión que servirían al mercado

Cada línea es una hipótesis de producto/validación, no una promesa:

1. **Dictamen holográfico de proyecciones exactas.** Para un sistema definido
   por anillo `Z/p^K`, observables capadas y simetrías `U_q`, emitir un
   recibo reproducible: tamaño de fibra `p^((K−1)(m−1))`, número de perfiles
   `C(K−M+t,t)`, grafo de incidencia y `β`. Sirve para auditorías de
   cuantización/precisión finita, pipelines CI/CD (puntos ciegos por
   truncamiento), aritmética modular y verificaciones de conformidad donde
   importa "cuántas configuraciones indistinguibles" hay.
2. **Certificado de grados de libertad para gobierno/merge de redes o
   modelos.** El diccionario `grados_libertad` + `β` permite auditar si una
   operación de merge/clausura produce un bosque de estrellas (`β=0`, sin
   ciclos ocultos), un rectángulo simétrico (`β>0` controlado) o una ruptura
   asimétrica (pesos mezclados). Producto natural para `merge-lattice-governor`
   y para dictámenes de modelos/estado compartido.
3. **Benchmark y suite de certificados exactos.** Empaquetar R18–R22 como
   `H-suite`: script autocontenido, casos held-out, tests, `MANIFEST.sha256`
   y nota de dictamen. Venta como verificación reproducible para laboratorios,
   consultoría técnica y due diligence de sistemas cuyos fallos son de
   proyección/información oculta.
4. **SDK/DSL de arquitectura holográfica proyectiva.** Interfaz de entrada:
   `(anillo, módulo/acción, base proyectiva, observables, simetrías)`; salida:
   estratos, fibras, invariantes, familias, grafo de incidencia, `β`,
   alertas de ruptura. Aplicable a sistemas complejos de arquitectura
   (hardware cuantizado, ledgers, pipelines, modelos de estado).
5. **Verticales acopladas:** `exact-lattice-quantiles` para cuantiles y
   coberturas exactas; `cohomologia-consistencia-ia` para obstrucciones
   Bockstein/Čech en consistencia de IA; `platino-labs` para geometría
   proyectiva de retículos y circuitos; `cruce_puentes` para identidades
   `Z_M/Δ_p`.
6. **Formación/consultoría:** talleres y whitepapers sobre "proyectar una
   geometría para ver qué hay dentro": el método R18–R22 como protocolo de
   hipótesis → predicción falsable → caso held-out → sello.

---

## 4. Falsadores R23 (para avanzar con claridad)

1. **`H_RECTANGULAR_SIMETRICO` en censo held-out:** construir clases exactas
   y bloques para `(3,2,2)` (23 formas) y/o `(5,2,2)` (45 formas); verificar
   `K_(b,o)(w)` para `S^3` con `S` de orden 2,3,6. Un solo componente
   incompleto o con peso variable falsa la hipótesis.
2. **`H_DEFECTO_BETA`:** derivar fórmula de `β` para `S^3` desde
   `(p,K,m,|S|)` y datos de clases; valores actuales en R5: `β=0` (orden6),
   `β=12` (orden3, 445), `β=0` (orden3, sat), `β=18` (orden2, 445 y sat).
   Probar la fórmula en `(3,2,2)`/`(5,2,2)`; si no acierta, se ajusta con
   contraejemplo.
3. **`H_FRONTERA_ASIMETRIA`:** probar al menos otro subgrupo asimétrico de
   `U_9^3` (orden distinto por columna, o columnas no adyacentes) y ver si
   alguno conserva rectangularidad; si conserva sin ser simétrico, refinar
   la frontera.
4. **`H_BOCKSTEIN_FIBRA`:** formalizar en nota corta el isomorfismo entre la
   fibra de elevación y las clases de obstrucción de Bockstein, y conectar
   `β` con una dimensión de cohomología/Čech del diagrama de clases.
5. **`H_PUREZA_CAP`:** extender el criterio `r=m o D_r=0` a un censo con
   `K≥3,m≥4` (p. ej. `(2,3,4)` si el tiempo lo permite) para falsar la
   fórmula binomial fuera de la ventana R20.

---

## 5. Reproducción y sellos

```
python3.12 -B sonda_h_ronda22.py
python3.12 -B -m unittest test_ronda22.py -v
shasum -a 256 -c MANIFEST.sha256
```

Corrida R22: `ALL_CHECKS_PASSED` en 3.83 s; 6 grupos × 2 subconjuntos;
`sim_full_S_ord6` bosque de estrellas `beta=0` (445: 324+103−69, 358 pares;
sat: 69+19−10, 78 pares); simétricos rectangulares; asimétricos rompen.

Carpeta durable:
`~/archivo-frio/nota_h_ronda22_geometria_rectangular_holografica/` con
`MANIFEST.sha256` y `ORIGEN_RONDA22.txt`.
