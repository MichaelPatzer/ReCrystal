"""Copy archived results for orchestration tests only. No scientific calculation."""

import shutil
import sys
from pathlib import Path

fixture = Path(__file__).resolve().parents[1] / "Example/Serin"
name = sys.argv[1]
if name == "crystal":
    Path("crystal.out").write_text("SCF ENDED - CONVERGENCE")
elif name == "properties":
    shutil.copy(fixture / "crystal.out", "crystal.out")
elif name == "shelxl":
    for ext in ("cif", "fcf"):
        Path("shelx." + ext).write_text("placeholder")
elif name == "xdini":
    shutil.copy(fixture / "xd.mas", "xd.mas")
    shutil.copy("shelx.hkl", "xd.hkl")
elif name == "xdlsm":
    for f in ("xd.res", "xd_lsm.out"):
        shutil.copy(fixture / f, f)
elif name == "xdgeom":
    shutil.copy(fixture / "xd_geo.cif", "xd_geo.cif")
else:
    raise SystemExit(1)
