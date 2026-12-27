import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import gemmi
import numpy as np
from threadpoolctl import threadpool_limits

import test_mixed
from density import static_factors
from stockholder import partition
from workflow import ROOT, run


class DirectDensity(unittest.TestCase):
    def test_water(self):
        fixture = test_mixed.Mixed()
        fixture.setUp()
        self.addCleanup(fixture.doCleanups)
        m = fixture.m
        h = gemmi.make_miller_array(m.cell, m.group, 0.8)
        state = {}
        with threadpool_limits(2):
            f, *_ = static_factors(m, h, "sto-3g", "pbe", 1, 0, 2, print, state=state)
            factors, model, n = partition(
                **state, m=m, h=np.vstack([h, -h]), basis="sto-3g", grid=2, log=print
            )
        self.assertAlmostEqual(n.sum(), 10, places=3)
        self.assertLess(np.linalg.norm(model[: len(h)] - f) / np.linalg.norm(f), 0.0001)
        np.testing.assert_allclose(
            factors[:, :, len(h) :], factors[:, :, : len(h)].conj(), atol=1e-8
        )

    def test_direct_cycle(self):
        with (
            tempfile.TemporaryDirectory() as tmp,
            patch("workflow.fit", side_effect=AssertionError("Multipole fit")),
            patch("subprocess.Popen", side_effect=AssertionError("Process")),
            patch("os.system", side_effect=AssertionError("Shell")),
        ):
            out = Path(tmp) / "direct"
            hist = run(ROOT / "demo.cif", ROOT / "demo.hkl", out, method="hirshfeld")
            self.assertTrue(hist[-1]["converged"])
            self.assertLess(hist[-1]["static_relative_error"], 0.0002)
            with np.load(out / "cycle-001/hirshfeld.npz") as data:
                self.assertEqual(data["factors"].shape, (1, 2, 375))
            self.assertFalse((out / "cycle-001/multipoles.json").exists())
