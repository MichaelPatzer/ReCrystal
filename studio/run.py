"""ReCrystal Py CLI. Run without a CIF for the bundled H2 example."""

import argparse
from datetime import datetime
from pathlib import Path

from workflow import ROOT, run


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cif", type=Path, nargs="?")
    parser.add_argument(
        "--hkl", type=Path, help="HKLF4. Otherwise use the embedded SHELX observations."
    )
    parser.add_argument(
        "--out", type=Path, default=Path(datetime.now().strftime("run-%Y%m%d-%H%M%S"))
    )
    parser.add_argument("--basis", default="sto-3g")
    parser.add_argument("--xc", default="pbe")
    for key, default in [
        ("kmesh", 1),
        ("level", 0),
        ("cycles", 8),
        ("threads", 2),
        ("dmin", 0.8),
    ]:
        parser.add_argument("--" + key, type=type(default), default=default)
    parser.add_argument(
        "--method",
        choices=["hirshfeld", "hirshfeld-i", "multipole"],
        default="hirshfeld",
    )
    parser.add_argument("--grid", type=int, default=2)
    parser.add_argument(
        "--weighting", choices=["sigma", "unit", "poisson"], default="sigma"
    )
    parser.add_argument(
        "--wavelength",
        type=float,
        help="Enable refinement of EXTI at this wavelength in angstrom",
    )
    parser.add_argument("--no-maps", dest="maps", action="store_false")
    args = parser.parse_args()
    if not args.cif:
        if args.hkl:
            parser.error("Supply a CIF with --hkl")
        args.cif = ROOT / "demo.cif"
        args.hkl = ROOT / "demo.hkl"
    print("Output:", args.out.resolve())
    result = run(**vars(args))
    return 0 if result[-1]["converged"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
