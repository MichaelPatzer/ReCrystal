"""Numerical tests for general-position atoms in a non-centrosymmetric cell."""

import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import gemmi
import numpy as np
from scipy.optimize import least_squares
from threadpoolctl import threadpool_limits

from crystal import read_model
from density import static_factors
from refinement import amplitudes, components, fit, refine, scattering


class Mixed(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        source = Path(tmp.name) / "water.cif"
        source.write_text("""data_water
_cell_length_a 5
_cell_length_b 6
_cell_length_c 5.5
_cell_angle_alpha 90
_cell_angle_beta 98
_cell_angle_gamma 90
_space_group_name_H-M_alt 'P 1'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
_atom_site_U_iso_or_equiv
O1 O 0.41 0.5 0.5 1 .010
H1 H 0.60 0.5 0.5 1 .018
H2 H 0.36 0.65 0.5 1 .020
""")
        self.m = read_model(source)

    def test_three_stages(self):
        m = self.m
        h = gemmi.make_miller_array(m.cell, m.group, 0.72)
        q, t = components(m, h)
        p = [np.zeros(25), np.zeros(9), np.zeros(9)]
        factors = scattering(m, h, p)
        target = m.x.copy()
        calc = amplitudes(q, t, factors, m.x @ m.a.T, m.u)
        # Compare with an independent fractional-coordinate isotropic expression.
        norm2 = np.sum((h @ m.b) ** 2, axis=1)
        direct = sum(
            f[0] * np.exp(2j * np.pi * (h @ x) - 2 * np.pi**2 * norm2 * u[0, 0])
            for f, x, u in zip(factors, m.x, m.u)
        )
        np.testing.assert_allclose(calc, direct, atol=1.0e-10)
        m.x[1, 2] += 0.002
        log = []

        def checked(fun, x0, **kwargs):
            v = np.asarray(x0, dtype=float)
            jac = kwargs["jac"](v)
            for i, step in enumerate(np.eye(len(v)) * 1e-6):
                numeric = (fun(v + step) - fun(v - step)) / (2e-6)
                np.testing.assert_allclose(jac[:, i], numeric, rtol=2e-5, atol=2e-5)
            return least_squares(fun, x0, **kwargs)

        with threadpool_limits(1), patch("refinement.least_squares", checked):
            _, scale, r1 = refine(
                m, h, 5 * abs(calc) ** 2, np.ones(len(h)), p, log.append
            )
        self.assertEqual(len(log), 3)
        self.assertAlmostEqual(scale, 5.0, places=6)
        self.assertLess(r1, 1e-6)
        np.testing.assert_allclose(m.x, target, atol=1.0e-6)

    def test_periodic_water(self):
        h = gemmi.make_miller_array(self.m.cell, self.m.group, 0.85)
        with threadpool_limits(2):
            f, _e, n = static_factors(
                self.m, np.vstack([h, -h]), "sto-3g", "pbe", 1, 0, 2, print
            )
            np.testing.assert_allclose(f[: len(h)], f[len(h) :].conj(), atol=1.0e-6)
            self.assertAlmostEqual(n, 10.0, places=4)
            self.assertGreater(np.max(abs(f.imag)), 0.1)
            p, _, err = fit(self.m, h, f[: len(h)])
            self.assertAlmostEqual(sum(v[0] for v in p), 0.0, places=7)
            self.assertLess(err, 0.2)
