import os
import sys
import tempfile
import time
import unittest
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "ReCrystal-XD2024"))
import run


class Launcher(unittest.TestCase):
    def setUp(self):
        d = tempfile.TemporaryDirectory()
        self.addCleanup(d.cleanup)
        self.work = Path(d.name)
        self.options = dict(run.DEFAULTS, queue="test")
        self.paths = run.paths_from(run.TEMPLATE)

    def test_preview(self):
        out = self.work / "my run"
        proc = run.start(run.SAMPLE, out, self.options, self.paths, "off", True)
        self.assertEqual(proc.wait(timeout=20), 0)
        self.assertEqual(
            (out / "crystal.d3").read_bytes(),
            (run.SAMPLE.parent / "reference" / "crystal.d3").read_bytes(),
        )
        self.assertEqual((out / "input.cif").read_bytes(), run.SAMPLE.read_bytes())
        self.assertIn("EXTI=off", (out / "options.txt").read_text())
        self.assertFalse((out / "xd.mas").exists())
        with self.assertRaises(ValueError):
            run.start(run.SAMPLE, out, self.options, self.paths, "off", True)

    def test_element_numbers(self):
        # Synthetic symbol substitutions exercise only the initial d12 writer.
        cif = self.work / "symbols.cif"
        cif.write_text(
            run.SAMPLE.read_text()
            .replace("O001 O ", "O001 Si ")
            .replace("O002 O ", "O002 K ")
        )
        folder = self.work / "symbols"
        process = run.start(cif, folder, self.options, self.paths, "on", True)
        self.assertEqual(process.wait(timeout=20), 0)
        lines = (folder / "crystal.d12").read_text().splitlines()
        self.assertTrue(lines[6].startswith("14  0.248250   "))
        self.assertTrue(lines[7].startswith("19  0.572750   "))

    def test_missing_tools(self):
        with self.assertRaisesRegex(ValueError, "xdlsm"):
            run.start(
                run.SAMPLE,
                self.work / "job",
                self.options,
                dict(self.paths, xdlsm="/missing/tool"),
                "on",
                False,
            )
        self.assertFalse((self.work / "job").exists())

    def test_save(self):
        path = self.work / "local.ini"
        config = dict(self.paths, xdlsm="/path with spaces/xdlsm")
        run.save_paths(config, path)
        self.assertEqual(run.paths_from(path), config)

    @unittest.skipUnless(os.environ.get("DISPLAY"), "Needs an X display")
    def test_gui(self):
        import tkinter as tk

        import interface

        root = tk.Tk()
        self.addCleanup(root.destroy)
        app = interface.App(root, self.paths)
        app.set_cif(run.SAMPLE)
        root.update()
        self.assertTrue(app.exti.get())
        self.assertIn("14 sites", app.info.get())
        app.exti.set(False)
        app.destination.set(str(self.work))
        with patch.object(
            interface.messagebox, "showerror", side_effect=AssertionError
        ):
            app.buttons[0].invoke()
            end = time.monotonic() + 15
            while "Running" in app.message.get() and time.monotonic() < end:
                root.update()
                time.sleep(0.02)
        self.assertIn("Preview ready", app.message.get())
        self.assertIn("EXTI=off", next(self.work.glob("*/options.txt")).read_text())
