#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Pruebas exactas del recibo R22 (H_RECTANGULAR_SIMETRICO)."""

import json
import os
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
RECIBO = os.path.join(HERE, "resultado_h_ronda22.json")


class TestReciboRonda22(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with open(RECIBO) as f:
            cls.j = json.load(f)
        cls.casos = cls.j["casos"]
        cls.v = cls.j["veredictos"]

    def test_veredictos(self):
        self.assertEqual(self.j["meta"]["ronda"], 22)
        self.assertEqual(self.v["n_grupos"], 6)
        for k, val in self.v.items():
            if isinstance(val, bool):
                self.assertTrue(val, k)

    def test_grupo_completo_estrellas_beta_0(self):
        for sub in ("universo_445", "saturado_117"):
            s = self.casos["sim_full_S_ord6"]["subsets"][sub]
            self.assertTrue(s["all_rectangular"])
            self.assertTrue(s["all_weight_const"])
            self.assertTrue(s["star_forest"])
            self.assertEqual(s["beta"], 0)
        full = self.casos["sim_full_S_ord6"]["subsets"]["universo_445"]
        sat = self.casos["sim_full_S_ord6"]["subsets"]["saturado_117"]
        self.assertEqual((full["n_blocks"], full["n_orbits"], full["V"],
                          full["E"], full["C"]), (324, 103, 427, 358, 69))
        self.assertEqual((sat["n_blocks"], sat["n_orbits"], sat["V"],
                          sat["E"], sat["C"]), (69, 19, 88, 78, 10))

    def test_subgrupo_simetrico_orden3(self):
        full = self.casos["sim_S_ord3"]["subsets"]["universo_445"]
        sat = self.casos["sim_S_ord3"]["subsets"]["saturado_117"]
        self.assertTrue(full["all_rectangular"])
        self.assertEqual(full["n_orbits"], 241)
        self.assertEqual((full["V"], full["E"], full["C"], full["beta"]),
                         (565, 421, 156, 12))
        self.assertEqual(full["n_nonstar_components"], 6)
        self.assertEqual(full["component_types"]["K_3_2_w_1"], 6)
        self.assertTrue(sat["star_forest"])
        self.assertEqual((sat["V"], sat["E"], sat["C"], sat["beta"]),
                         (118, 93, 25, 0))

    def test_subgrupo_simetrico_orden2(self):
        full = self.casos["sim_S_ord2"]["subsets"]["universo_445"]
        sat = self.casos["sim_S_ord2"]["subsets"]["saturado_117"]
        for s in (full, sat):
            self.assertTrue(s["all_rectangular"])
            self.assertTrue(s["all_weight_const"])
            self.assertFalse(s["star_forest"])
            self.assertEqual(s["beta"], 18)
            self.assertEqual(s["n_nonstar_components"], 3)
            self.assertEqual(s["component_types"]["K_4_3_w_1"], 3)
        self.assertEqual((full["V"], full["E"], full["C"]), (487, 382, 123))
        self.assertEqual((sat["V"], sat["E"], sat["C"]), (108, 102, 24))

    def test_control_diagonal(self):
        full = self.casos["ctrl_diagonal_ord6"]["subsets"]["universo_445"]
        self.assertTrue(full["star_forest"])
        self.assertEqual(full["n_orbits"], 445)
        self.assertEqual(full["beta"], 0)

    def test_asimetricos_rompen(self):
        for lab in ("asym_col0_ord6", "asym_pair01_simul_ord6"):
            full = self.casos[lab]["subsets"]["universo_445"]
            sat = self.casos[lab]["subsets"]["saturado_117"]
            self.assertFalse(full["all_rectangular"])
            self.assertFalse(full["all_weight_const"])
            self.assertFalse(sat["all_rectangular"])
            self.assertFalse(sat["all_weight_const"])
            self.assertEqual(full["beta"], 36)
            self.assertEqual(sat["beta"], 20)
            self.assertEqual(sat["component_types"]["K_1_8_w_mixed"], 1)


if __name__ == "__main__":
    unittest.main()
