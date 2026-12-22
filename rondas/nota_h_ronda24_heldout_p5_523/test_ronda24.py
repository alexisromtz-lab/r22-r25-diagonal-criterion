#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Pruebas exactas del recibo R24: held-out (5,2,3), clases R16 p=5 y censo 120."""

import json
import os
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
RECIBO = os.path.join(HERE, "resultado_h_ronda24.json")


class TestReciboRonda24(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with open(RECIBO) as f:
            cls.j = json.load(f)
        cls.b = cls.j["base_523"]
        cls.v = cls.j["veredictos"]
        cls.c = cls.j["censo_subgrupos_120"]
        cls.g = cls.j["grupos_prereg"]

    def test_meta_y_base_523(self):
        self.assertEqual(self.j["meta"]["ronda"], 24)
        self.assertEqual((self.b["p"], self.b["K"], self.b["m"], self.b["q"]),
                         (5, 2, 3, 25))
        self.assertEqual(self.b["n_forms"], 2607)
        self.assertEqual(self.b["n_sat"], 775)
        self.assertEqual(self.b["n_classes"], 17)
        self.assertEqual(self.b["class_sizes"], {
            "1": 1, "6": 1, "12": 2, "36": 2, "45": 1, "48": 1, "79": 1,
            "101": 1, "111": 1, "136": 1, "244": 1, "264": 1, "324": 1,
            "360": 1, "792": 1,
        })
        self.assertEqual(sum(c["size"] for c in self.b["clases"]), 2607)
        self.assertTrue(all(c["size"] == len(c["members"])
                            for c in self.b["clases"]))
        self.assertEqual(self.b["dvis_hist"], {
            "(0, 0, 0)": 1, "(0, 0, 1)": 31, "(0, 0, 2)": 775,
            "(0, 1, 2)": 961, "(0, 2, 2)": 775, "(1, 2, 2)": 63,
            "(2, 2, 2)": 1,
        })
        self.assertFalse(self.b["dvis_constante_clase"])

    def test_clases_exactas_r16_p5(self):
        ex = self.b["exact_iso"]
        self.assertEqual(ex["exact_tests"], 2590)
        self.assertEqual(ex["noniso_tests"], 0)
        self.assertEqual(ex["unresolved_tests"], 0)
        self.assertEqual(ex["methods"], {
            "module_key_fixed": 509,
            "backtrack_fixed:backtracking": 2081,
        })
        self.assertEqual(self.b["n_projective_reps"], 400)
        self.assertEqual(self.b["n_triples_full"], 8000)
        self.assertTrue(self.b["diagonal_actua_trivial"])
        self.assertTrue(self.b["kernel_proyectivo_es_identidad"])
        self.assertEqual(self.b["kernel_proy_size"], 1)
        self.assertEqual(self.b["n_blocks"], 1156)
        self.assertEqual(self.b["block_sizes"], {
            "1": 992, "3": 28, "4": 104, "11": 4, "31": 24, "45": 3,
            "192": 1,
        })
        self.assertEqual(self.b["n_sat_blocks"], 127)
        self.assertTrue(self.b["bloques_refinan_clases"])
        self.assertFalse(self.b["saturado_union_de_bloques"])

    def test_grupos_preregistrados(self):
        esperado = {
            "P_Spp_3": (16, 1156, 249, 1405, 1515, 106, 216, 14,
                        127, 67, 194, 265, 19, 90, 5),
            "P_Sp_3": (25, 1156, 735, 1891, 2111, 228, 448, 24,
                       127, 151, 278, 375, 31, 128, 4),
            "P_U25_3": (400, 1156, 105, 1261, 1403, 30, 172, 6,
                        127, 19, 146, 177, 7, 38, 1),
        }
        for lab, exp in esperado.items():
            g = self.g[lab]
            u = g["subsets"]["universo_2607"]
            s = g["subsets"]["saturado_775"]
            got = (
                g["orden_efectivo"],
                u["n_blocks"], u["n_orbits"], u["V"], u["E"], u["C"],
                u["beta"], u["n_nonstar_components"],
                s["n_blocks"], s["n_orbits"], s["V"], s["E"], s["C"],
                s["beta"], s["n_nonstar_components"],
            )
            self.assertEqual(got, exp, lab)
            self.assertTrue(g["perm3_invariante"])
            self.assertTrue(u["beta_eq_poly"])
            self.assertTrue(s["beta_eq_poly"])
            self.assertFalse(u["all_rectangular"])
            self.assertFalse(u["all_weight_const"])
            self.assertFalse(s["all_rectangular"])
            self.assertFalse(s["all_weight_const"])
            eq = g["equivariancia_R16"]
            self.assertEqual(eq["fraccion_bloques_preservados"], "1/1")
            self.assertEqual(eq["max_bloques_imagen"], 1)
        self.assertFalse(self.v["tres_grupos_prereg_rect_peso_constante"])

    def test_censo_120_y_diagonales(self):
        c = self.c
        self.assertEqual(c["n_sub_H2"], 15)
        self.assertEqual(c["n_sub_H3"], 8)
        self.assertEqual(c["n_subgrupos"], 120)
        self.assertEqual(c["n_rect_peso_constante"], 6)
        self.assertEqual(c["n_no_rect"], 114)
        self.assertFalse(c["depende_solo_H2"])
        self.assertTrue(c["rect_y_wc_consistentes_2607_775"])
        self.assertTrue(c["pasan_son_diagonales_1hh"])
        self.assertEqual(len(c["subgrupos"]), 120)
        self.assertEqual(sum(1 for r in c["subgrupos"]
                             if r["rect_2607"] and r["wc_2607"]), 6)
        self.assertEqual(sum(1 for r in c["subgrupos"]
                             if r["rect_2607"] != r["rect_775"]
                             or r["wc_2607"] != r["wc_775"]), 0)
        pasan = [r for r in c["subgrupos"] if r["rect_2607"] and r["wc_2607"]]
        pares = {(r["H2"], r["H3"]) for r in pasan}
        self.assertEqual(pares, {
            ("1", "1"),
            ("1", "ord5:gen(6,6)"),
            ("ord2:gen(24,24)", "1"),
            ("ord2:gen(24,24)", "ord5:gen(6,6)"),
            ("ord4:gen(7,7)", "1"),
            ("ord4:gen(7,7)", "ord5:gen(6,6)"),
        })
        self.assertEqual(sorted(r["orden"] for r in pasan),
                         [1, 2, 4, 5, 10, 20])
        self.assertEqual(sum(1 for r in pasan if r["perm3_invariante"]), 1)

    def test_perm3_y_veredictos(self):
        c = self.c
        self.assertEqual(c["n_perm3_invariantes"], 6)
        self.assertEqual(c["n_rect_no_perm3_invariantes"], 5)
        self.assertFalse(c["perm3_invariancia_suficiente"])
        self.assertFalse(c["perm3_invariancia_necesaria"])
        self.assertFalse(self.v["H_FRONTERA_2PRIMARIA_depende_solo_H2"])
        self.assertFalse(self.v["P_Spp_3_rect_peso_constante"])
        self.assertFalse(self.v["P_Sp_3_rect_peso_constante"])
        self.assertFalse(self.v["P_U25_3_rect_peso_constante"])
        self.assertTrue(self.v["censo_pasan_son_diagonales_1hh"])
        self.assertTrue(self.v["equivariancia_R16_100_en_grupos_prereg"])
        self.assertEqual(self.v["unresolved_exact_iso_tests"], 0)
        self.assertTrue(self.v["diagonal_actua_trivial"])
        self.assertTrue(self.v["kernel_proyectivo_es_identidad"])
        self.assertTrue(self.v["bloques_refinan_clases"])
        self.assertFalse(self.v["saturado_union_de_bloques"])
        self.assertFalse(self.v["dvis_constante_en_clase"])
        h = self.j["hipotesis_preregistrada"]
        self.assertEqual(h["estado"], "FALSADA")
        self.assertFalse(h["depende_solo_H2"])
        self.assertTrue(h["censo_pasan_son_diagonales_1hh"])


if __name__ == "__main__":
    unittest.main()
