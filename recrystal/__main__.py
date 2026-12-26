"""Run in a new directory. All program paths are supplied by the operator."""

import argparse
import json
import math
import shutil
import subprocess
import sys
import tomllib
from pathlib import Path

import gemmi

from . import crystal, xd


def check(cfg, prepare):
    for k in ("basis", "functional", "grid"):
        if not cfg[k].strip() or len(cfg[k].splitlines()) != 1:
            raise ValueError(f"Invalid {k}")
    if len(cfg["grid"].split()) != 2 or min(map(int, cfg["grid"].split())) < 1:
        raise ValueError("Expected two positive SHRINK factors")
    if cfg["metric"] not in ("phi", "rmsd", "maximum"):
        raise ValueError("Unknown convergence metric")
    if (
        type(cfg["cycles"]) != int
        or cfg["cycles"] < 1
        or type(cfg["extinction"]) != bool
    ):
        raise ValueError("Invalid cycles or extinction")
    for k in ("threshold", "resolution", "timeout"):
        if not math.isfinite(cfg[k]) or cfg[k] <= 0:
            raise ValueError(f"Invalid {k}")
    if not prepare:
        for name in ("crystal", "properties", "shelxl", "xdini", "xdlsm", "xdgeom"):
            cmd = cfg["commands"][name]
            if not isinstance(cmd, list) or not cmd or not shutil.which(cmd[0]):
                raise ValueError(
                    f"Configure {name} with an executable on PATH or an absolute path"
                )


def command(folder, cfg, name, log, *outputs):
    for output in outputs:
        (folder / output).unlink(missing_ok=True)
    with (folder / (log + ".log")).open("wb") as stream:
        subprocess.run(
            cfg["commands"][name],
            cwd=folder,
            check=True,
            timeout=cfg["timeout"],
            stdout=stream,
            stderr=subprocess.STDOUT,
            stdin=subprocess.DEVNULL,
        )
    for output in outputs:
        file = folder / output
        if not file.is_file() or not file.stat().st_size:
            raise ValueError(f"{name} failed to produce {file}")


def initialize(folder, cfg, ins, hkl):
    (folder / "shelx.ins").write_text(ins)
    (folder / "shelx.hkl").write_text(hkl)
    command(folder, cfg, "shelxl", "shelxl", "shelx.cif", "shelx.fcf")
    for ext in ("cif", "fcf"):
        (folder / ("shelx." + ext)).rename(folder / ("xd." + ext))
    command(folder, cfg, "xdini", "xdini", "xd.mas", "xd.hkl")
    return (folder / "xd.mas").read_text()


def refine(folder, cfg, template, atoms, theory, first, seed=None):
    if seed:
        shutil.copyfile(seed, folder / "xd.inp")
    for stage in range(1, 4):
        mas, labels = xd.master(
            template, len(atoms), theory, stage, first, cfg["extinction"]
        )
        if (seed or stage > 1) and list(
            xd.fractional((folder / "xd.inp").read_text())
        ) != labels:
            raise ValueError("XD seed and template labels differ")
        (folder / "xd.mas").write_text(mas)
        prefix = f"stage-{stage}"
        (folder / (prefix + ".mas")).write_text(mas)
        command(folder, cfg, "xdlsm", prefix, "xd.res", "xd_lsm.out")
        for file in ("xd.res", "xd_lsm.out"):
            shutil.copyfile(folder / file, folder / (prefix + "-" + file))
        result = xd.fractional((folder / "xd.res").read_text())
        if list(result) != labels or crystal.composition(result) != crystal.composition(
            atoms
        ):
            raise ValueError(f"Inconsistent XD result in {folder}/{prefix}")
        if stage < 3:
            shutil.copyfile(folder / "xd.res", folder / "xd.inp")
    return result


def record(root, cycle, cart, previous):
    with (
        (root / "trajectory.xyz").open("a") as xyz,
        (root / "atoms.csv").open("a") as csv,
    ):
        if cycle == 1:
            csv.write("cycle,label,x,y,z,U11,U22,U33,U12,U13,U23,dx,dy,dz\n")
        print(len(cart), f"cycle {cycle}", sep="\n", file=xyz)
        for label, row in cart.items():
            print(label.split("(")[0], *row[:3], file=xyz)
            delta = (
                [a - b for a, b in zip(row[:3], previous[label][:3])]
                if previous
                else [""] * 3
            )
            print(cycle, label, *row, *delta, sep=",", file=csv)
    stats = xd.shifts(previous, cart) if previous else {}
    with (root / "convergence.jsonl").open("a") as out:
        print(json.dumps(dict(cycle=cycle, **stats)), file=out)
    return stats


def run(cif, config, root, prepare=False):
    cfg = tomllib.loads(config.read_text())
    check(cfg, prepare)
    block, cell, group, atoms = crystal.read_structure(cif)
    ins, experiment = xd.shelx(block, atoms)
    xfac, expected = crystal.xfac(cell, cfg["resolution"])
    root.mkdir(parents=True, exist_ok=False)
    shutil.copyfile(cif, root / "input.cif")
    shutil.copyfile(config, root / "run.toml")
    (root / "crystal.d3").write_text(xfac)
    (root / "shelx.ins").write_text(ins)
    (root / "experimental.hkl").write_text(experiment)
    previous = seed = None
    for cycle in range(1, cfg["cycles"] + 1):
        folder = root / f"cycle-{cycle:03d}"
        folder.mkdir()
        (folder / "crystal.d12").write_text(crystal.geometry(cell, group, atoms, cfg))
        (folder / "crystal.d3").write_text(xfac)
        if prepare:
            return "prepared"
        print(f"Cycle {cycle}: {folder}", flush=True)
        command(folder, cfg, "crystal", "scf", "crystal.out")
        scf = folder / "scf.out"
        (folder / "crystal.out").rename(scf)
        if "SCF ENDED - CONVERGENCE" not in " ".join(
            scf.read_text(errors="replace").split()
        ):
            raise ValueError(f"No SCF convergence marker in {scf}")
        command(folder, cfg, "properties", "properties", "crystal.out")
        synthetic = crystal.factors((folder / "crystal.out").read_text(), expected)
        theory = folder / "theory"
        theory.mkdir()
        template = initialize(theory, cfg, ins, synthetic)
        refine(theory, cfg, template, atoms, True, cycle == 1, seed)
        exp = folder / "experiment"
        exp.mkdir()
        if cycle == 1:
            exp_template = initialize(exp, cfg, ins, experiment)
            shutil.copyfile(exp / "xd.hkl", root / "experiment.hkl")
        else:
            shutil.copyfile(root / "experiment.hkl", exp / "xd.hkl")
        prior_atoms = atoms
        atoms = refine(
            exp, cfg, exp_template, atoms, False, cycle == 1, theory / "xd.res"
        )
        seed = exp / "xd.res"
        cart = xd.cartesian((exp / "xd_lsm.out").read_text(), atoms)
        command(exp, cfg, "xdgeom", "xdgeom", "xd_geo.cif")
        geo = exp / "xd_geo.cif"
        doc = gemmi.cif.read_file(str(geo))
        if set(doc.sole_block().find_values("_atom_site_label")) != set(atoms):
            raise ValueError("XD geometry CIF does not match refined atom labels")
        xd.write_shifts(root / "shifts.csv", cycle, prior_atoms, doc.sole_block())
        stats = record(root, cycle, cart, previous)
        previous = cart
        if stats and stats[cfg["metric"]] < cfg["threshold"]:
            shutil.copyfile(geo, root / "ReCryst.cif")
            return "converged"
    shutil.copyfile(geo, root / "last-unconverged.cif")
    return "cycle-limit"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cif", type=Path)
    parser.add_argument("config", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--prepare", action="store_true")
    args = parser.parse_args()
    try:
        status = run(args.cif, args.config, args.output, args.prepare)
    except (
        OSError,
        ValueError,
        RuntimeError,
        KeyError,
        TypeError,
        subprocess.SubprocessError,
    ) as error:
        parser.exit(1, f"ReCrystal: {error}\n")
    print(status)
    return 2 if status == "cycle-limit" else 0


if __name__ == "__main__":
    sys.exit(main())
