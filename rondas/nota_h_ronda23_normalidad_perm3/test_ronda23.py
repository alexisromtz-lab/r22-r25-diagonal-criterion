#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Pruebas exactas del recibo R23 (H_NORMALIDAD_PERM3 + censo 30 subgrupos)."""

import json
import os
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
RECIBO = os.path.join(HERE, "resultado_h_ronda23.json")


class TestReciboRonda23(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with open(RECIBO) as f:
            cls.j = json.load(f)
        cls.casos = cls.j["casos"]
        cls.v = cls.j["veredictos"]
        cls.c30 = cls.j["censo_subgrupos_30"]

    def test_meta_y_base(self):
        self.assertEqual(self.j["meta"]["ronda"], 23)
        b = self.j["verificaciones_base"]
        self.assertEqual(b["n_forms"], 445)
        self.assertEqual(b["n_classes"], 64)
        self.assertEqual(b["n_blocks"], 324)
        self.assertEqual(b["block_sizes"],
                         {"1": 265, "2": 36, "3": 18, "6": 1, "12": 4})
        self.assertEqual(b["n_sat"], 117)
        self.assertEqual(b["n_sat_blocks"], 69)
        self.assertTrue(b["diagonal_actua_trivial"])
        self.assertTrue(b["kernel_es_diagonal"])
        self.assertEqual(b["kernel_size"], 6)
        self.assertEqual(b["n_projective_group_elements"], 36)

    def test_reproduccion_r22_grupos_clave(self):
        expect = {
            ("P_U9_3", "universo_445"): (324, 103, 427, 358, 69, 0, True, True, True),
            ("P_U9_3", "saturado_117"): (69, 19, 88, 78, 10, 0, True, True, True),
            ("P_C3_3", "universo_445"): (324, 241, 565, 421, 156, 12, True, True, False),
            ("P_C3_3", "saturado_117"): (69, 49, 118, 93, 25, 0, True, True, True),
            ("P_C2_3", "universo_445"): (324, 163, 487, 382, 123, 18, True, True, False),
            ("P_C2_3", "saturado_117"): (69, 39, 108, 102, 24, 18, True, True, False),
            ("asym_col0_ord6", "universo_445"): (324, 185, 509, 415, 130, 36, False, False, False),
            ("asym_col0_ord6", "saturado_117"): (69, 41, 110, 107, 23, 20, False, False, False),
            ("asym_pair01_simul_ord6", "universo_445"): (324, 185, 509, 415, 130, 36, False, False, False),
            ("asym_pair01_simul_ord6", "saturado_117"): (69, 41, 110, 107, 23, 20, False, False, False),
        }
        for (lab, sub), exp in expect.items():
            s = self.casos[lab]["subsets"][sub]
            got = (s["n_blocks"], s["n_orbits"], s["V"], s["E"], s["C"],
                   s["beta"], s["all_rectangular"], s["all_weight_const"],
                   s["star_forest"])
            self.assertEqual(got, exp, (lab, sub))

    def test_grupos_nuevos_y_equivariancia(self):
        L0 = self.casos["L0_147"]["subsets"]
        for sub in ("universo_445", "saturado_117"):
            self.assertTrue(L0[sub]["all_rectangular"])
            self.assertTrue(L0[sub]["all_weight_const"])
        self.assertEqual(L0["universo_445"]["beta"], 12)
        self.assertEqual(L0["saturado_117"]["beta"], 0)
        pc = self.casos["P_C2_3_x_L0"]["subsets"]
        for sub in ("universo_445", "saturado_117"):
            self.assertTrue(pc[sub]["all_rectangular"])
            self.assertTrue(pc[sub]["all_weight_const"])
            self.assertTrue(pc[sub]["star_forest"])
            self.assertEqual(pc[sub]["beta"], 0)
        self.assertTrue(self.casos["eje_2_811"]["subsets"]["universo_445"]["all_rectangular"] is False)
        self.assertTrue(self.casos["eje_2_811"]["subsets"]["universo_445"]["all_weight_const"] is False)
        e3 = self.casos["eje_3_411"]["subsets"]
        for sub in ("universo_445", "saturado_117"):
            self.assertTrue(e3[sub]["all_rectangular"])
            self.assertTrue(e3[sub]["all_weight_const"])
        self.assertEqual(e3["universo_445"]["beta"], 24)
        self.assertEqual(e3["saturado_117"]["beta"], 16)
        for lab in ("P_U9_3", "P_C3_3", "P_C2_3", "L0_147", "P_C2_3_x_L0",
                    "eje_2_811", "eje_3_411", "asym_col0_ord6",
                    "asym_pair01_simul_ord6"):
            eq = self.casos[lab]["equivariancia_R16"]
            self.assertEqual(eq["fraccion_bloques_preservados"], "1/1")
            self.assertEqual(eq["tasa_ruptura"],
                             "0/%d" % eq["pares_bloque_g_total"])
            self.assertEqual(eq["max_bloques_imagen"], 1)
            self.assertEqual(eq["pares_dentro_bloque_preservados"],
                             eq["pares_dentro_bloque_total"])

    def test_reticulo_perm3_y_flags(self):
        flags = {
            "P_U9_3": (True, True),
            "P_C3_3": (True, True),
            "P_C2_3": (True, True),
            "L0_147": (True, True),
            "P_C2_3_x_L0": (True, True),
            "eje_2_811": (False, False),
            "eje_3_411": (False, False),
            "asym_col0_ord6": (False, False),
            "asym_pair01_simul_ord6": (False, False),
        }
        for lab, (pi, exp_inv) in flags.items():
            self.assertEqual(self.casos[lab]["perm3_invariante"], exp_inv, lab)
        for row in self.j["reticulo_perm3_invariante"]:
            self.assertTrue(row["perm3_invariante"])
            self.assertTrue(row["universo_rect"])
            self.assertTrue(row["universo_wc"])
            self.assertTrue(row["sat_rect"])
            self.assertTrue(row["sat_wc"])
            self.assertEqual(row["es_cubo_S3"],
                             row["grupo"] in ("P_U9_3", "P_C3_3", "P_C2_3"))

    def test_censo_30_subgrupos(self):
        self.assertEqual(self.c30["n_subgrupos"], 30)
        self.assertEqual(self.c30["n_rect_peso_constante"], 12)
        self.assertEqual(self.c30["n_no_rect"], 18)
        self.assertTrue(self.c30["criterio_H2_trivial_o_full_C2^2"])
        self.assertTrue(self.c30["criterio_mismo_en_117_sat"])
        self.assertTrue(self.c30["rect_y_wc_consistentes_445_117"])
        self.assertTrue(self.c30["perm3_invariancia_suficiente_en_censo"])
        self.assertFalse(self.c30["perm3_invariancia_necesaria_en_censo"])
        self.assertEqual(self.c30["n_perm3_invariantes"], 6)
        self.assertEqual(self.c30["n_rect_no_perm3_invariantes"], 6)
        for r in self.c30["subgrupos"]:
            rect = r["rect_445"] and r["wc_445"]
            self.assertEqual(rect, r["orden_H2"] in (1, 4), r)
            if r["orden_H2"] == 2:
                self.assertFalse(r["rect_445"])
                self.assertFalse(r["wc_445"])
                self.assertFalse(r["rect_117"])
                self.assertFalse(r["wc_117"])
            self.assertEqual(r["rect_445"], r["rect_117"])
            self.assertEqual(r["wc_445"], r["wc_117"])

    def test_veredicto_regla_estricta_y_h_frontera(self):
        self.assertTrue(self.v["equivariancia_R16_100_en_todos_los_grupos"])
        self.assertTrue(self.v["L0_es_rect_peso_constante"])
        self.assertTrue(self.v["P_C2_3_x_L0_es_rect_peso_constante"])
        self.assertTrue(self.v["eje_2_puro_rompe"])
        self.assertFalse(self.v["eje_3_puro_rompe"])
        self.assertFalse(self.v["premisa_ambos_ejes_puros_rompen"])
        self.assertFalse(self.v["regla_estricta_preinscrita_adopta_H_NORMALIDAD_PERM3"])
        self.assertTrue(self.v["prediccion_L0_y_PC2L0_rectangulares_confirmada"])
        self.assertTrue(self.v["H_NORMALIDAD_PERM3_suficiente_en_censo_30"])
        self.assertFalse(self.v["H_NORMALIDAD_PERM3_necesaria_en_censo_30"])
        self.assertTrue(self.v["criterio_H2_trivial_o_full_C2_2_exacto_en_30"])
        self.assertEqual(self.v["n_subgrupos_rect_peso_constante"], 12)
        self.assertEqual(self.v["n_subgrupos_no_rect"], 18)
        self.assertEqual(self.v["n_rect_no_perm3_invariantes"], 6)

    def test_isomorfismo_swap(self):
        iso = self.j["isomorfismo_asim_via_swap"]
        self.assertEqual(iso["swap"], [2, 1, 0])
        self.assertTrue(iso["sigma_biyeccion_en_445"])
        self.assertTrue(iso["sigma_preserva_bloques_R16"])
        self.assertTrue(iso["sigma_mapea_orbitas_como_conjuntos"])
        self.assertTrue(iso["block_map_biyeccion"])
        self.assertTrue(iso["orbit_map_biyeccion"])
        self.assertTrue(iso["edge_map_ok"])
        self.assertTrue(iso["grafos_isomorfos_via_swap"])
        self.assertTrue(all(iso["stats_identicos"]["universo_445"].values()))

    def test_anatomia_36_c2_sat(self):
        a = self.j["anatomia_36"]["sim_S_ord2_sat_K4_3"]
        self.assertEqual(len(a["componentes_K"]), 3)
        self.assertEqual({(c["b"], c["o"]) for c in a["componentes_K"]}, {(4, 3)})
        self.assertEqual(a["n_forms_36"], 36)
        self.assertEqual(a["n_bloques_12"], 12)
        self.assertEqual(a["n_orbitas_P_C2_9"], 9)
        self.assertEqual(a["estabilizadores_en_P_C2"], {"1": 36})
        self.assertEqual(a["tamano_orbitas_P_C2_en_36"], {"4": 36})
        self.assertEqual(a["accion_P_C3_sobre_12_bloques"]["n_orbitas"], 4)
        self.assertEqual(a["accion_P_C3_sobre_12_bloques"]["tamanos"], [3, 3, 3, 3])
        self.assertFalse(a["accion_P_C3_sobre_12_bloques"]["forman_una_orbita"])
        self.assertTrue(a["accion_P_U9_sobre_36_formas"]["es_1_orbita_36"])
        self.assertEqual(a["accion_P_U9_sobre_36_formas"]["tamanos"], [36])
        self.assertEqual(a["accion_P_U9_sobre_12_bloques"]["n_orbitas"], 1)

    def test_anatomia_36_c3_445(self):
        a = self.j["anatomia_36"]["sim_S_ord3_445_K3_2"]
        self.assertEqual(len(a["componentes_K"]), 6)
        self.assertEqual({(c["b"], c["o"]) for c in a["componentes_K"]}, {(3, 2)})
        self.assertEqual(a["n_forms_36"], 36)
        self.assertEqual(a["n_bloques_18"], 18)
        self.assertEqual(a["n_orbitas_P_C3_12"], 12)
        self.assertEqual(a["orbit_sizes_P_C3_en_36"], [3] * 12)
        self.assertEqual(a["forms_en_saturado_117"], 0)
        self.assertEqual(a["forms_en_445_menos_117"], 36)
        self.assertEqual(a["bloques_totalmente_sat"], 0)
        self.assertEqual(a["bloques_totalmente_no_sat"], 18)
        self.assertEqual(a["orbitas_totalmente_sat"], 0)
        self.assertFalse(a["saturacion_corta_bloques"])
        self.assertEqual(a["tamano_bloques_18"], {"2": 18})
        self.assertEqual(a["accion_P_C2_sobre_36_formas"]["n_orbitas"], 9)
        self.assertEqual(a["accion_P_C2_sobre_36_formas"]["tamanos"], [4] * 9)
        self.assertEqual(a["accion_P_C2_sobre_18_bloques"]["n_orbitas"], 9)
        self.assertEqual(a["accion_P_C2_sobre_18_bloques"]["tamanos"], [2] * 9)
        self.assertEqual(a["accion_P_U9_sobre_36_formas"]["n_orbitas"], 3)
        self.assertEqual(a["accion_P_U9_sobre_36_formas"]["tamanos"], [12, 12, 12])

    def test_firmas_r16(self):
        f = self.j["anatomia_36"]["firmas_R16"]
        self.assertEqual(f["hist_comun_crit3"],
                         {"R5F050": 18, "R5F058": 36, "R5F063": 162})
        self.assertEqual(f["hist_comun_crit2"],
                         {"R5F012": 36, "R5F015": 72, "R5F021": 108})
        self.assertTrue(f["hist_crit3_exclusiva_fuera_de_crit3"])
        self.assertTrue(f["hist_crit2_exclusiva_fuera_de_crit2"])
        c3 = f["crit3_sat_12_bloques"]
        c2 = f["crit2_no_sat_18_bloques"]
        self.assertEqual(c3["n_bloques"], 12)
        self.assertEqual(c3["tamanos_bloque"], {"3": 12})
        self.assertTrue(c3["todas_mismo_hist_de_clases"])
        self.assertEqual(c2["n_bloques"], 18)
        self.assertEqual(c2["tamanos_bloque"], {"2": 18})
        self.assertTrue(c2["todas_mismo_hist_de_clases"])
        self.assertEqual(len(f["sha256_firmas_crit3"]), 12)
        self.assertEqual(len(f["sha256_firmas_crit2"]), 18)
        self.assertTrue(f["firma_exacta_primer_crit3"].startswith("R5F063,R5F058,R5F063"))
        self.assertTrue(f["firma_exacta_primer_crit2"].startswith("R5F012,R5F012,R5F012"))
        self.assertEqual(len(f["firma_exacta_primer_crit3"].split(",")), 216)
        self.assertEqual(len(f["firma_exacta_primer_crit2"].split(",")), 216)

    def test_heldout_preregistro(self):
        h = self.j["preregistro_heldout"]
        m2 = h["m2_rechazados"]
        self.assertEqual(m2["(3,2,2)"]["n_forms"], 23)
        self.assertEqual(m2["(5,2,2)"]["n_forms"], 45)
        for x in m2.values():
            self.assertTrue(x["delta_actua_trivial_en_forms"])
            self.assertEqual(x["rango_proyectivo"], 1)
        c = h["candidato_523"]
        self.assertEqual(c["n_candidates_upper_tri"], 60543)
        self.assertEqual(c["n_forms"], 2607)
        self.assertTrue(c["delta_actua_trivial_en_2607_forms"])
        self.assertEqual(c["S_{p'}_mansa"]["orden"], 4)
        self.assertEqual(c["S_p_Bockstein"]["orden"], 5)
        self.assertEqual(c["U25_order"], 20)
        self.assertEqual(c["factorizacion_U25"], "C4 x C5 (gcd(4,5)=1)")
        self.assertEqual(c["estado"], "PENDIENTE_DE_CLASES_R16_PARA_P5")


if __name__ == "__main__":
    unittest.main()
