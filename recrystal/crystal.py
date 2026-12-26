"""CIF input, periodic geometry and static structure factors."""

import math
import re
from collections import Counter

import gemmi
import numpy as np


def numbers(values):
    result = tuple(gemmi.cif.as_number(v) for v in values)
    if not all(map(math.isfinite, result)):
        raise ValueError(f"Missing or invalid number: {values}")
    return result


def read_structure(path):
    block = gemmi.cif.read_file(str(path)).sole_block()
    group = block.find_value("_space_group_name_H-M_alt") or block.find_value(
        "_symmetry_space_group_name_H-M"
    )
    name = gemmi.cif.as_string(group or "?")
    sg = gemmi.find_spacegroup_by_name(name)
    if not sg:
        raise ValueError(f"Unknown space group {name}")
    tags = "length_a length_b length_c angle_alpha angle_beta angle_gamma"
    params = numbers([block.find_value("_cell_" + t) or "?" for t in tags.split()])
    cell = gemmi.UnitCell(*params)
    if (
        min(params[:3]) <= 0
        or not cell.volume > 0
        or not cell.is_compatible_with_spacegroup(sg)
    ):
        raise ValueError("Invalid cell or incompatible space group")
    atoms = {}
    tags = "label type_symbol fract_x fract_y fract_z ?occupancy ?disorder_group"
    for row in block.find("_atom_site_", tags.split()):
        label, symbol, *xyz = list(row)[:5]
        element = gemmi.Element(symbol)
        if not element.atomic_number or label in atoms:
            raise ValueError(f"Invalid atom {label} {symbol}")
        if (row.has(5) and numbers([row[5]]) != (1.0,)) or (
            row.has(6) and row[6] not in (".", "?", "0")
        ):
            raise ValueError(f"Unsupported disorder or occupancy: {label}")
        atoms[label] = (element.atomic_number, numbers(xyz))
    if not atoms:
        raise ValueError("No atom sites")
    return block, cell, sg, atoms


def geometry(cell, sg, atoms, cfg):
    # Independent parameters follow symmetry, even for accidental equal lengths.
    system = sg.crystal_system_str()
    indices = {
        "triclinic": (0, 1, 2, 3, 4, 5),
        "orthorhombic": (0, 1, 2),
        "tetragonal": (0, 2),
        "hexagonal": (0, 2),
        "cubic": (0,),
        "trigonal": (0, 3) if sg.ext == "R" else (0, 2),
    }
    if system == "monoclinic":
        indices[system] = (0, 1, 2, 3 + "abc".index(sg.monoclinic_unique_axis()))
    params = " ".join(f"{cell.parameters[i]:.12g}" for i in indices[system])
    lines = ["RECRYST", "CRYSTAL", "1 0 0", sg.hm, params, str(len(atoms))]
    for z, xyz in atoms.values():
        lines.append(f"{z}  " + "   ".join(f"{x:.6f}" for x in xyz))
    lines.extend(
        [
            "BASISSET",
            cfg["basis"],
            "DFT",
            cfg["functional"],
            "END",
            "SHRINK",
            cfg["grid"],
            "END",
        ]
    )
    return "\n".join(lines) + "\n"


def xfac(cell, resolution):
    # Retain both Friedel mates, including systematic absences.
    hkl = gemmi.make_miller_array(
        cell, gemmi.SpaceGroup("P 1"), math.nextafter(resolution, 0.0), unique=False
    )
    if not len(hkl) or np.abs(hkl).max() > 99:
        raise ValueError("Empty reflection set or indices outside CRYSTAL I3 format")
    ordered = hkl[np.lexsort(hkl.T)]
    lines = [f"{h:4} {k:3} {l:3}" for h, k, l in ordered.tolist()]
    return "\n".join(["XFAC", f"{len(lines)} 1", *lines, "END", "END"]), set(
        map(tuple, ordered.tolist())
    )


def hkl_line(indices, intensity, sigma):
    fields = []
    for value in (intensity, sigma):
        if not math.isfinite(value):
            raise ValueError("Non-finite intensity or uncertainty")
        for digits in range(3, -1, -1):
            field = f"{value:8.{digits}f}"
            if len(field) == 8:
                fields.append(field)
                break
        else:
            raise ValueError("HKLF4 field overflow")
    prefix = "".join(f"{i:4d}" for i in indices)
    if len(prefix) != 12:
        raise ValueError("HKL index overflow")
    return prefix + "".join(fields)


def factors(output, expected):
    tail = output.rpartition("X-RAY STATIC STRUCTURE FACTORS")[2]
    count = re.search(r"NUMBER OF FACTORS COMPUTED\s*:\s*(\d+)", tail)
    if not count or int(count[1]) != len(expected) or "Fhkl" not in tail:
        raise ValueError("Missing XFAC table or unexpected reflection count")
    lines, seen = [], set()
    for line in tail.split("Fhkl", 1)[1].splitlines():
        if not line.strip():
            continue
        row = line.rstrip()[-66:].rjust(66)
        hkl = tuple(int(row[i : i + 3]) for i in (0, 3, 6))
        if hkl not in expected or hkl in seen:
            raise ValueError(f"Unexpected or duplicate reflection {hkl}")
        seen.add(hkl)
        intensity = float(row[-10:].replace("D", "E")) ** 2
        lines.append(hkl_line(hkl, intensity, intensity * 0.01))
        if len(seen) == len(expected):
            return "\n".join(lines) + "\n"
    raise ValueError("Truncated XFAC table")


def composition(atoms):
    return Counter(z for z, xyz in atoms.values())
