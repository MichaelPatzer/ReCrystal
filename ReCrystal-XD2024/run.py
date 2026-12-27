"""ReCrystal • launcher for the original XD2024 file writers."""

import argparse
import configparser
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
TEMPLATE = HERE / "paths.ini"
LOCAL = Path.home() / ".config" / "recrystal" / "paths.ini"
SAMPLE = HERE.parent / "Example" / "Serin" / "Serin.cif"
FIELDS = {
    "basis": "Basis set",
    "functional": "DFT functional",
    "grid": "SHRINK",
    "processors": "Processors",
    "queue": "Queue",
    "cycles": "Maximum cycles",
}
DEFAULTS = dict(zip(FIELDS, ("def2-TZVP", "PBE", "8 8", "1", "", "10")))
TOOLS = ("subcry17", "subprop17", "xd_start", "shelxl", "xdini", "xdlsm", "xdgeom")


def paths_from(file):
    config = configparser.ConfigParser(interpolation=None)
    with file.open() as f:
        config.read_file(f)
    result = {}
    for name in TOOLS:
        value = config["programs"][name]
        if "/" in value:
            path = Path(os.path.expandvars(value)).expanduser()
            value = str((file.resolve().parent / path).resolve())
        result[name] = value
    result["XD_DATADIR"] = config.get("environment", "XD_DATADIR", fallback="")
    return result


def save_paths(values, path):
    conf = configparser.ConfigParser(interpolation=None)
    conf["programs"] = {k: values[k] for k in TOOLS}
    conf["environment"] = {"XD_DATADIR": values.get("XD_DATADIR", "")}
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(mode="w", dir=path.parent, delete=False) as f:
        conf.write(f)
    os.replace(f.name, path)


def resolve(values):
    paths = {}
    missing = []
    for k in TOOLS:
        val = os.path.expandvars(values[k].strip())
        if not val:
            missing.append(k)
            continue
        val = str(Path(val).expanduser()) if val.startswith("~") else val
        if k == "xd_start":
            found = (
                val
                if Path(val).is_file() and os.access(val, os.R_OK)
                else shutil.which(val)
            )
        else:
            found = shutil.which(val)
        if found:
            paths[k] = str(Path(found).absolute())
        else:
            missing.append(k)
    lib = values.get("XD_DATADIR", "").strip()
    if lib:
        path = Path(os.path.expandvars(lib)).expanduser().resolve()
        if not path.is_dir():
            missing.append("XD_DATADIR")
        paths["XD_DATADIR"] = str(path)
    if missing:
        raise ValueError("Check program paths: " + ", ".join(missing))
    return paths


def inspect_cif(cif):
    if not cif.is_file():
        raise ValueError("Choose a SHELXL CIF file.")
    lines = [line.strip() for line in cif.read_text().splitlines()]

    def index(tag):
        for i, line in enumerate(lines):
            if line.split()[:1] == [tag]:
                return i
        raise ValueError("Missing CIF field: " + tag)

    group = lines[index("_space_group_name_H-M_alt")].split("'")
    if len(group) < 3:
        raise ValueError("The driver expects a single-quoted space group.")
    first = index("_cell_length_a")
    for i, tag in enumerate(
        ["length_a", "length_b", "length_c", "angle_alpha", "angle_beta", "angle_gamma"]
    ):
        if index("_cell_" + tag) != first + i:
            raise ValueError("Expected consecutive SHELXL cell parameters.")
    index("_cell_volume")
    for tag in ("_shelx_res_file", "_shelx_hkl_file"):
        index(tag)
    start = index("_atom_site_disorder_group") + 1
    atoms = []
    for row in lines[start:]:
        if not row or row == "loop_":
            break
        fields = row.split()
        if (
            len(fields) < 5
            or fields[1]
            not in ["H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br"]
        ):
            raise ValueError("Unsupported atom record for this driver: " + row[:50])
        atoms.append(fields[1])
    if not atoms or lines[start + len(atoms) + 1 : start + len(atoms) + 2] != ["loop_"]:
        raise ValueError(
            "Expected the Serin atom layout followed by one blank line and loop_."
        )
    return (
        f"{group[1]}   ·   {len(atoms)} sites   ·   {atoms.count('H')} hydrogen sites"
    )


def start(cif, folder, values, paths, exti, preview):
    inspect_cif(cif)
    params = [str(values[k]).strip() for k in FIELDS]
    if any("\n" in x or "\r" in x or not x for x in params):
        raise ValueError("Complete all fields, including the cluster queue.")
    if (
        len(params[2].split()) != 2
        or min(map(int, params[2].split() + [params[3], params[5]])) < 1
    ):
        raise ValueError(
            "Use two positive SHRINK factors, positive processors and cycles."
        )
    if not preview:
        paths = resolve(paths)
    if not folder.name or folder.exists():
        raise ValueError(
            "Choose a new run directory. Existing folders are never overwritten."
        )
    folder.mkdir(parents=True)
    shutil.copyfile(cif, folder / "input.cif")
    save_paths(paths, folder / "paths.ini")
    (folder / "input.txt").write_text("\n".join(["input.cif", *params]) + "\n")
    (folder / "options.txt").write_text(f"EXTI={exti}\npreview={preview}\n")
    env = dict(
        os.environ,
        RECRYSTAL_PATHS=str((folder / "paths.ini").resolve()),
        RECRYSTAL_PREVIEW=str(int(preview)),
        RECRYSTAL_EXTI=exti,
    )
    if paths.get("XD_DATADIR"):
        env["XD_DATADIR"] = paths["XD_DATADIR"]
    with (folder / "input.txt").open() as inp, (folder / "run.log").open("w") as log:
        return subprocess.Popen(
            [sys.executable, "-u", str(HERE / "driver.py")],
            cwd=folder,
            env=env,
            stdin=inp,
            stdout=log,
            stderr=subprocess.STDOUT,
        )


def status(code, preview):
    if code == 0:
        return "Preview ready" if preview else "Refinement converged"
    if code == 2:
        return "Cycle limit reached without convergence"
    return f"Failed (exit {code}). See run.log"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cif", nargs="?", type=Path)
    parser.add_argument(
        "--paths",
        type=Path,
        default=Path(
            os.environ.get("RECRYSTAL_PATHS", LOCAL if LOCAL.exists() else TEMPLATE)
        ),
    )
    parser.add_argument("--output", type=Path)
    parser.add_argument("--exti", choices=["on", "off"], default="on")
    parser.add_argument("--preview", action="store_true")
    parser.add_argument("--check", action="store_true")
    parser.add_argument(
        "--sample", action="store_true", help="Preview the bundled serine CIF"
    )
    for name, default in DEFAULTS.items():
        parser.add_argument("--" + name, default=default)
    args = parser.parse_args()
    paths = paths_from(args.paths)
    if args.check:
        for k, v in resolve(paths).items():
            print(k, v)
        return 0
    values = {k: getattr(args, k) for k in FIELDS}
    if not args.cif and not args.sample:
        if len(sys.argv) > 1:
            parser.error(
                "Provide a CIF, --check or --sample. Launch without arguments for the GUI."
            )
        from interface import show

        show(paths)
        return 0
    if args.sample and args.cif:
        parser.error("Choose either --sample or a CIF.")
    preview = args.preview or args.sample
    if preview and not values["queue"]:
        values["queue"] = "preview"
    folder = args.output or Path(
        "serin-preview" if args.sample else args.cif.stem + "-run"
    )
    process = start(
        SAMPLE if args.sample else args.cif, folder, values, paths, args.exti, preview
    )
    print("Log:", (folder / "run.log").resolve(), flush=True)
    code = process.wait()
    print(status(code, preview))
    return code


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError, KeyError, configparser.Error, ImportError) as error:
        sys.exit(str(error))
