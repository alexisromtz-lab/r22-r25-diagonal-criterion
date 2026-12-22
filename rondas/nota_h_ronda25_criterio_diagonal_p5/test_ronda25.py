#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Tests Ronda 25: corolario diagonal (5,2,3) y contraste R5."""

import json
import os
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))


class TestRonda25(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with open(os.path.join(HERE, "resultado_h_ronda25.json")) as f:
            cls.j = json.load(f)
        cls.r24 = cls.j["r24_p5"]
        cls.r23 = cls.j["r23_r5"]

    def test_r24_equivalencia_diagonal(self):
        r = self.r24
        self.assertEqual(r["n_subgrupos"], 120)
        self.assertEqual(r["D_orden"], 20)
        self.assertEqual(r["D_subgrupos"], 6)
        self.assertEqual(r["D_subgrupos_ordenes"], [1, 2, 4, 5, 10, 20])
        self.assertEqual(r["in_D"], 6)
        self.assertEqual(r["pasan"], 6)
        self.assertEqual(r["in_D_y_pasan"], 6)
        self.assertEqual(r["in_D_y_fallan"], 0)
        self.assertEqual(r["fuera_D_y_pasan"], 0)
        self.assertIs(r["equivalencia_rect_wc_iff_G_sub_D"], True)
        self.assertEqual([x["orden"] for x in r["D_detalle"]],
                         [1, 2, 4, 5, 10, 20])
        self.assertTrue(all(x["passed"] for x in r["D_detalle"]))

    def test_r23_contraste_falla_diagonal(self):
        r = self.r23
        self.assertEqual(r["n_subgrupos"], 30)
        self.assertEqual(r["D_orden"], 6)
        self.assertEqual(r["D_subgrupos"], 4)
        self.assertEqual(r["D_subgrupos_ordenes"], [1, 2, 3, 6])
        self.assertEqual(r["in_D"], 4)
        self.assertEqual(r["pasan"], 12)
        self.assertEqual(r["in_D_y_pasan"], 2)
        self.assertEqual(r["in_D_y_fallan"], 2)
        self.assertEqual(r["fuera_D_y_pasan"], 10)
        self.assertIs(r["equivalencia_rect_wc_iff_G_sub_D"], False)

    def test_contraste_y_manifiestos(self):
        c = self.j["contraste"]
        self.assertTrue(c["R24_equivalencia_diagonal"])
        self.assertFalse(c["R23_equivalencia_diagonal"])
        self.assertEqual(c["R24_pasan"], 6)
        self.assertEqual(c["R23_pasan"], 12)
        self.assertEqual(c["R24_D_interseccion_pasan"], 6)
        self.assertEqual(c["R23_D_interseccion_pasan"], 2)
        for v in self.j["meta"]["verificacion_manifiestos"]:
            self.assertEqual(len(v["manifest_sha256"]), 64)
            self.assertEqual(len(v["resultado_sha256"]), 64)


if __name__ == "__main__":
    unittest.main()
