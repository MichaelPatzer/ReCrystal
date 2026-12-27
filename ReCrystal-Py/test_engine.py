import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

from crystal import observations, read_model, write_cif
from density import static_factors
from workflow import ROOT, run


class Engine(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name)

    def test_self_consistency(self):
        out = self.path / "demo"
        with (
            patch("subprocess.Popen", side_effect=AssertionError("External process")),
            patch("os.system", side_effect=AssertionError("Shell call")),
        ):
            result = run(ROOT / "demo.cif", ROOT / "demo.hkl", out)
        self.assertTrue(result[-1]["converged"])
        self.assertLess(result[-1]["R1"], 0.002)
        self.assertAlmostEqual(result[-1]["F000"], 2.0, places=5)
        model = read_model(out / "refined.cif")
        np.testing.assert_allclose(model.x[0], [0.08, 0.04, 0.01], atol=0.0002)
        np.testing.assert_allclose(
            model.u[0], np.diag([0.012, 0.014, 0.016]), atol=0.0002
        )
        with self.assertRaises(FileExistsError):
            run(ROOT / "demo.cif", ROOT / "demo.hkl", out)

    def test_limits(self):
        out = self.path / "limit"
        history = run(ROOT / "demo.cif", ROOT / "demo.hkl", out, cycles=1)
        self.assertFalse(history[0]["converged"])
        self.assertFalse((out / "refined.cif").exists())
        self.assertTrue((out / "unconverged.cif").exists())

    def test_serine(self):
        source = ROOT.parent / "Example/Serin/Serin.cif"
        if not source.exists():
            self.skipTest("Repository fixture unavailable")
        model = read_model(source)
        self.assertEqual(len(model.expanded()), 56)
        self.assertEqual(len(observations(source)[0]), 5136)
        write_cif(model, self.path / "model.cif")
        result = read_model(self.path / "model.cif")
        np.testing.assert_allclose(model.u, result.u, atol=2e-10)

    def test_symmetry(self):
        model = read_model(ROOT / "demo.cif")
        model.x[:] = 0
        with self.assertRaises(ValueError):
            model.expanded()

    def test_kgrid(self):
        model = read_model(ROOT / "demo.cif")
        f, _, n = static_factors(
            model, np.array([[1, 0, 0], [-1, 0, 0]]), "sto-3g", "pbe", 2, 0, 2, print
        )
        self.assertAlmostEqual(n, 2.0, places=5)
        self.assertAlmostEqual(f[0], f[1].conjugate(), places=6)

    @unittest.skipUnless(
        sys.platform == "win32" or os.getenv("DISPLAY"), "Requires desktop"
    )
    def test_desktop(self):
        import desktop

        root = desktop.tk.Tk()
        self.addCleanup(root.destroy)
        app = desktop.App(root)
        app.demo()
        root.update()
        self.assertEqual(app.v["cif"].get(), str(ROOT / "demo.cif"))


if __name__ == "__main__":
    unittest.main()
