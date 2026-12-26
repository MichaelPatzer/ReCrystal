import json
import math
import subprocess
import sys
import tempfile
import tomllib
import unittest
from pathlib import Path

from recrystal import crystal, xd
from recrystal.__main__ import command, run

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "Example/Serin"
CIF = DATA / "Serin.cif"
CONFIG = ROOT / "serine.toml"


class Serine(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.out = self.root / "output"
        self.template = (DATA / "xd.mas").read_text()
        self.block, self.cell, self.sg, self.atoms = crystal.read_structure(CIF)

    def test_prepare(self):
        self.assertEqual(run(CIF, CONFIG, self.out, True), "prepared")
        self.assertEqual(
            (self.out / "crystal.d3").read_bytes(), (DATA / "crystal.d3").read_bytes()
        )
        self.assertEqual(
            len((self.out / "experimental.hkl").read_text().splitlines()), 5137
        )
        self.assertIn(
            "14\n8  0.248250", (self.out / "cycle-001/crystal.d12").read_text()
        )
        with self.assertRaises(FileExistsError):
            run(CIF, CONFIG, self.out, True)

    def test_xfac(self):
        _, expected = crystal.xfac(self.cell, 0.8)
        text = (DATA / "crystal.out").read_text()
        rows = crystal.factors(text, expected).splitlines()
        self.assertEqual(len(rows), 3674)
        self.assertEqual(rows[0], "   1  -2 -13  54.494   0.545")
        with self.assertRaises(ValueError):
            crystal.factors(text[: len(text) // 2], expected)

    def test_archive_keys(self):
        def keys(mas):
            return mas.split("KEY     XYZ")[1].split("END KEY")[0].split()

        for i in range(1, 4):
            mas, _ = xd.master(self.template, 14, False, i, True, False)
            self.assertEqual(keys(mas), keys((DATA / f"save_{i}.mas").read_text()))

    def test_switches(self):
        mas, _ = xd.master(self.template, 14, False, 1, True, True)
        self.assertIn("EXTCN   1000000", mas)
        for stage in range(1, 4):
            mas, _ = xd.master(self.template, 14, True, stage, False, True)
            self.assertIn("EXTCN   0000000", mas)
            self.assertIn("H(003)  000 000000", mas)
            self.assertEqual(mas.count("KAPPA   111111"), 14 if stage > 1 else 0)

    def test_coordinates(self):
        labels = xd.fractional((DATA / "xd.res").read_text())
        xyz = xd.cartesian((DATA / "xd_lsm.out").read_text(), labels)
        self.assertEqual(len(xyz), 14)
        self.assertEqual(xyz["H(003)"][:3], (-0.308652, 8.484971, 6.146009))
        with self.assertRaises(ValueError):
            xd.cartesian("", labels)

    def test_shifts(self):
        self.assertAlmostEqual(xd.shift_su(0.24825, "0.24832(4)"), 1.75)
        self.assertEqual(xd.shift_su(0.1, "0.123"), "")
        self.assertEqual(xd.shift_su(None, "0.123(4)"), "")

    def test_metrics(self):
        a = {"a": (0, 0, 0), "b": (0, 0, 0)}
        b = {"a": (3, 4, 0), "b": (0, 0, 0)}
        stats = xd.shifts(a, b)
        self.assertEqual(stats["phi"], 2.5)
        self.assertAlmostEqual(stats["rmsd"], 5 / math.sqrt(2))
        self.assertEqual(stats["maximum"], 5)

    def test_failed_command(self):
        cfg = {
            "timeout": 10,
            "commands": {"bad": [sys.executable, "-c", "raise SystemExit(1)"]},
        }
        with self.assertRaises(subprocess.CalledProcessError):
            command(self.root, cfg, "bad", "bad", "absent")

    def test_replay(self):
        script = Path(__file__).with_name("replay.py").resolve()
        source = CONFIG.read_text().split("[commands]")[0] + "[commands]\n"
        for name in tomllib.loads(CONFIG.read_text())["commands"]:
            source += (
                f"{name} = " + json.dumps([sys.executable, str(script), name]) + "\n"
            )
        cfg = self.root / "replay.toml"
        cfg.write_text(source)
        self.assertEqual(run(CIF, cfg, self.out), "converged")
        self.assertEqual(len(list(self.out.rglob("stage-*.mas"))), 12)
        self.assertIn("0.248317", (self.out / "cycle-002/crystal.d12").read_text())
        self.assertEqual(
            (self.out / "ReCryst.cif").read_bytes(), (DATA / "xd_geo.cif").read_bytes()
        )
        cfg.write_text(source.replace("cycles = 10", "cycles = 1"))
        limit = self.root / "limit"
        self.assertEqual(run(CIF, cfg, limit), "cycle-limit")
        self.assertFalse((limit / "ReCryst.cif").exists())
