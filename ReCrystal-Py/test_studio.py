import tempfile
import unittest
from pathlib import Path

import gemmi
import numpy as np
from threadpoolctl import threadpool_limits

import test_mixed
from density import static_factors
from ensemble_fit import reweight
from maps import difference
from refinement import amplitudes, components, refine, scattering
from stockholder import partition
from viewer import measurement
from workflow import ROOT, read_model


class Studio(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.m = read_model(ROOT / "demo.cif")

    def test_map(self):
        path = self.root / "map.ccp4"
        v = self.m.cell.volume
        low, high = difference(
            self.m, np.array([[1, 0, 0]]), np.array([2.0]), np.array([1.0 + 0j]), path
        )
        self.assertAlmostEqual(high, 2 / v)
        self.assertAlmostEqual(low, -2 / v)
        self.assertAlmostEqual(
            gemmi.read_ccp4_map(str(path)).grid.get_value(0, 0, 0), high
        )

    def test_screw_symmetry(self):
        src = ROOT.parent / "Example/Serin/Serin.cif"
        if not src.is_file():
            self.skipTest("Serine fixture unavailable")
        m = read_model(src)
        path = self.root / "serine.ccp4"
        difference(
            m, np.array([[1, 1, 26]]), np.array([2.0]), np.array([1.0 + 0j]), path
        )
        grid = np.array(gemmi.read_ccp4_map(str(path)).grid)
        a, b, c = grid.shape
        self.assertEqual((b % 2, c % 2), (0, 0))
        mate = np.roll(
            grid.take(-np.arange(a) % a, axis=0).take(-np.arange(c) % c, axis=2),
            (b // 2, c // 2),
            axis=(1, 2),
        )
        np.testing.assert_allclose(grid, mate, atol=1.0e-7)

    def test_measure(self):
        self.assertEqual(measurement([[0, 0, 0], [1, 0, 0], [1, 1, 0]]), "90.00°")
        self.assertEqual(measurement([[0, 0, 0], [1, 0, 0]]), "1.0000 Å")

    def test_extinction(self):
        m = self.m
        h = gemmi.make_miller_array(m.cell, m.group, 0.6)
        q, t = components(m, h)
        p = [np.zeros(9)]
        raw = abs(amplitudes(q, t, scattering(m, h, p), m.x @ m.a.T, m.u)) ** 2
        angle = 2 * np.arcsin(0.5 * np.linalg.norm(h @ m.b, axis=1))
        obs = 17 * raw / np.sqrt(1 + 0.001 * 2 * raw / np.sin(angle))
        for mode in ("sigma", "unit", "poisson"):
            info = {}
            _, k, r = refine(
                m,
                h,
                obs,
                np.ones(len(h)),
                p,
                print,
                wavelength=1.0,
                weighting=mode,
                details=info,
            )
            self.assertAlmostEqual(k, 17.0, places=4)
            self.assertAlmostEqual(info["exti"], 2.0, places=4)
            self.assertLess(r, 1e-6)

    def test_ions(self):
        f = test_mixed.Mixed()
        f.setUp()
        self.addCleanup(f.doCleanups)
        m = f.m
        h = gemmi.make_miller_array(m.cell, m.group, 0.9)
        state = {}
        with threadpool_limits(2):
            target, *_ = static_factors(
                m, h, "sto-3g", "pbe", 1, 0, 2, print, state=state
            )
            _, model, pop = partition(
                **state, m=m, h=h, basis="sto-3g", grid=2, log=print, iterative=True
            )
        self.assertAlmostEqual(sum(pop), 10, places=3)
        self.assertGreater(pop[0], 8.3)
        self.assertLess(np.linalg.norm(target - model) / np.linalg.norm(target), 1e-4)

    def test_frames(self):
        data = self.root / "Flist.txt"
        exp = self.root / "exp.hkl"
        out = self.root / "fit"
        data.write_text("STEP 1\n1 0 0 1 0\n0 1 0 0 3\nSTEP 2\n1 0 0 3 0\n0 1 0 0 1\n")
        exp.write_text("1 0 0 6.25\n0 1 0 2.25\n")
        reweight(data, exp, out, steps=400, eta=0.02, reg=0)
        w = np.loadtxt(out / "weights.dat")
        self.assertAlmostEqual(sum(w), 1)
        self.assertAlmostEqual(w[1], 0.75, delta=0.01)
        exp.write_text("2 0 0 6.25\n0 1 0 2.25\n")
        with self.assertRaises(ValueError):
            reweight(data, exp, self.root / "bad")
