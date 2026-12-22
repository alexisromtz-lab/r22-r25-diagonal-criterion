# RETRACTADO — r22-r25-diagonal-criterion (errata de dimensión)

> **ERRATA OBLIGATORIA (2026-12-22):** este paquete contiene la R24 y R25
> antiguas, **invalidadas** porque el cierre se calculó con `d=3` en lugar de
> `d=5`. No deben citarse las 17 clases, 1156 bloques, el censo 6/120 ni la
> equivalencia `G ⊆ D`.
>
> **Versión corregida:** <https://github.com/alexisromtz-lab/geometria-modulos-r22-r25>
> · **DOI corregido:** <https://doi.org/10.5281/zenodo.25541118>
> (concepto <https://doi.org/10.5281/zenodo.25541117>).
>
> El DOI antiguo <https://doi.org/10.5281/zenodo.25538431> quedó retractado.
> Los archivos de este repositorio/tag `v1.0.0` se conservan sólo como
> evidencia histórica de la medición inválida.

# Paquete histórico (inválido)

Sealed, reproducible exact enumerations for the `(5,2,3)` held-out census:
R16 classes for `p=5`, minimal blocks, the 120-subgroup census of
`C4^2 × C5^2`, and the diagonal criterion `rect ∧ wc ⇔ G ⊆ D`.

**Version:** v1.0.0 · 2026-12-22. Exact integer/rational arithmetic, pure Python stdlib.

**DOI (v1.0.0):** [10.5281/zenodo.25538431](https://doi.org/10.5281/zenodo.25538431) · **Concept DOI:** [10.5281/zenodo.25538430](https://doi.org/10.5281/zenodo.25538430)

Repository: <https://github.com/alexisromtz-lab/r22-r25-diagonal-criterion>

## Results at a glance

| Round | Measured result |
| --- | --- |
| **R22** | Rectangular holographic geometry (R5/Z27): `N=427`, `E=358`, `rect=True`, `peso_constante=True`, `β=0`; families 8/8, 9/9, 5/5; `dictamen/1` receipt VERDE. |
| **R23** | `H_NORMALIDAD_PERM3` and R16 block anatomy: `L0` and `P(C2^3)×L0` rectangular; axis 2 breaks, axis 3 does not; strict rule not adopted; 30-case census with 2-primary boundary as measured regularity. |
| **R24** | Held-out `(5,2,3)` on `Z/125`: 2607 HNF forms and 775 saturated; **17 exact R16 classes** (2590 exact isomorphism tests, 0 non-isomorphic, 0 unresolved); **1156 minimal blocks**; census of **120 subgroups** of `C4^2 × C5^2`: **6 pass** `rect∧wc`, exactly the diagonals `{(1,h,h)}` of orders `1,2,4,5,10,20`; preregistered hypothesis **FALSIFIED**. |
| **R25** | In `(5,2,3)`: `rect∧wc ⇔ G ⊆ D` over all 120 subgroups (`6/120` pass; 0 exceptions). Contrast in R5/Z27: **not** the same law — `12/30` pass, only `2/4` inside `D`, `10` outside `D`. |

## Scope and limits

These are exact measurements in the declared finite universes, not general
theorems for all `(p,K,m)`. R24 records a falsification of the R23 preregistered
prediction and does not reinterpret it. The R25 equivalence is specific to the
measured `(5,2,3)` census; R5/Z27 is included as an explicit counterexample.
No network access, floating point, or external dependencies are used.

## Repository layout

```text
r22-r25-diagonal-criterion/
├── README.md
├── LICENSE                         # GPL-3.0-or-later (code and tests)
├── LICENSE-DATA                    # CC BY 4.0 (notes, JSON data, manifests)
├── CITATION.cff
├── .zenodo.json
├── MANIFEST.sha256                 # root package manifest
├── verificar_rastro.py             # portable verifier (GPL-3.0-or-later)
└── rondas/
    ├── nota_h_ronda22_geometria_rectangular_holografica/
    ├── nota_h_ronda23_normalidad_perm3/
    ├── nota_h_ronda24_heldout_p5_523/
    └── nota_h_ronda25_criterio_diagonal_p5/
```

Each `rondas/*` directory is a byte-for-byte copy of the durable sealed round;
its original `MANIFEST.sha256` is preserved unchanged. The technical notes
(`NOTA_H_RONDA*.md`, `ORIGEN_RONDA*.txt`) are in Spanish and retain the original
provenance paths from the authoring machine.

## Verify

```bash
python3 verificar_rastro.py
shasum -a 256 -c MANIFEST.sha256
```

`verificar_rastro.py` checks every round `MANIFEST.sha256` (including its
expected SHA-256), runs the 25 unit tests (R22: 6, R23: 11, R24: 5, R25: 3),
and recomputes the R25 diagonal criterion directly from the sealed R24/R23 JSON
files. Expected last line: `RASTRO_OK`.

Recompute a round from scratch (Python 3.12+; tested with Python 3.14):

```bash
cd rondas/nota_h_ronda24_heldout_p5_523
PYTHONHASHSEED=0 python3 -B sonda_h_ronda24.py   # ~141 s; ALL_CHECKS_PASSED
python3 -B -m unittest test_ronda24.py -v        # 5 tests, RC 0

cd ../nota_h_ronda25_criterio_diagonal_p5
python3 -B -m unittest test_ronda25.py -v        # 3 tests, RC 0
```

The sealed R25 script `verificar_criterio_diagonal.py` is kept unchanged for
hash fidelity (it embeds the original authoring-machine absolute paths); use
the portable root `verificar_rastro.py` to recompute the same criterion in this
repository.

## Citation and licenses

Cite via `CITATION.cff`. Code and tests are licensed under
**GPL-3.0-or-later** (`LICENSE`). Notes, JSON results, manifests and data are
licensed under **CC BY 4.0** (`LICENSE-DATA`). Attribution: José Alexis Román
Martínez (Alexis Román), ORCID <https://orcid.org/0009-0001-9116-075X>.
