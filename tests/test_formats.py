"""Replay archived Serin outputs against byte fingerprints from commit 6f1b20f."""

import hashlib
import io
import json
import os
import runpy
import shutil
import tempfile
import unittest
from contextlib import chdir, redirect_stdout
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "ReCrystal-XD2024/driver.py"
INPUT = ROOT / "Example/Serin"
DATA = INPUT / "reference"


def simulate(script, exti="on", masters=None):
    captures = []

    def capture(tool, *files):
        for file in files:
            data = Path(file).read_bytes()
            captures.append([tool, file, len(data), hashlib.sha256(data).hexdigest()])

    def supply(*names):
        for name in names:
            shutil.copyfile(DATA / name, name)

    def fake(args, **kw):
        assert isinstance(args, list) and not kw.get("shell")
        words = args
        assert Path(words[int(words[0] == "bash")]).parent == Path("/tools with spaces")
        tool = Path(words[0]).name
        if tool == "bash":
            assert Path(words[1]).name == "xd_start.sh"
            captures.append(["setup"])
        elif tool == "subcry17":
            capture(tool, "crystal.d12")
            Path("INPUT").touch()
        elif tool == "subprop17":
            capture(tool, "crystal.d3")
            supply("crystal.out")
        elif tool == "shelxl":
            capture(tool, "shelx.ins", "shelx.hkl")
            for ext in ("cif", "fcf"):
                Path("shelx." + ext).touch()
        elif tool == "xdini":
            supply("xd.mas", "xd.hkl")
            shutil.copyfile(DATA / "xd.res", "xd.inp")
        elif tool == "xdlsm":
            capture(tool, "xd.mas", "xd.hkl", "xd.inp")
            if masters is not None:
                masters.append(Path("xd.mas").read_bytes())
            supply("xd_lsm.out", "xd.res")
        elif tool == "xdgeom":
            capture(tool, "xd.mas", "xd.res")
            supply("xd_geo.cif")
        else:
            raise ValueError(args)
        return 0

    with tempfile.TemporaryDirectory() as folder, chdir(folder):
        shutil.copyfile(INPUT / "Serin.cif", "Serin.cif")
        names = ["subcry17", "subprop17", "shelxl", "xdini", "xdlsm", "xdgeom"]
        cfg = Path("paths.ini").resolve()
        cfg.write_text(
            "[programs]\n"
            + "".join(
                f"{name} = /tools with spaces/{name}\n"
                for name in names + ["xd_start.sh"]
            ).replace("xd_start.sh =", "xd_start =")
        )
        with (
            patch.dict(
                os.environ,
                RECRYSTAL_PATHS=str(cfg),
                RECRYSTAL_EXTI=exti,
                RECRYSTAL_PREVIEW="0",
            ),
            patch("subprocess.check_call", fake),
            patch(
                "builtins.input",
                side_effect=(INPUT / "input.txt").read_text().splitlines(),
            ),
            redirect_stdout(io.StringIO()),
        ):
            state = runpy.run_path(str(script))
            for value in state.values():
                if isinstance(value, io.IOBase):
                    value.close()
    return captures


class Formats(unittest.TestCase):
    def test_exact_bytes(self):
        actual = simulate(SCRIPT)
        expected = json.loads((ROOT / "tests/serin_bytes.json").read_text())
        self.assertEqual(len(actual), len(expected))
        for index, (a, b) in enumerate(zip(actual, expected)):
            self.assertEqual(a, b, f"capture {index + 1}")
        self.assertEqual(sum(row[:2] == ["xdlsm", "xd.mas"] for row in actual), 12)

    def test_extinction_only(self):
        on, off = [], []
        with_ext = simulate(SCRIPT, "on", on)
        without = simulate(SCRIPT, "off", off)
        self.assertEqual(
            [x for x in with_ext if x[1:2] != ["xd.mas"]],
            [x for x in without if x[1:2] != ["xd.mas"]],
        )
        self.assertEqual(len(on), 12)
        for index, (original, changed) in enumerate(zip(on, off, strict=True)):
            if index % 6 < 3:
                self.assertEqual(original, changed)
            else:
                self.assertIn(b"\nEXTCN    *iso", original)
                self.assertIn(b"EXTCN   1000000", original)
                self.assertEqual(
                    changed,
                    original.replace(b"\nEXTCN    *iso", b"\n!EXTCN    *iso").replace(
                        b"EXTCN   1000000", b"EXTCN   0000000"
                    ),
                )
