"""SHELXL bridge and XD input/output for ordered molecular crystals."""

import math
import re
from collections import Counter

import gemmi

from .crystal import composition, hkl_line, numbers


def shelx(block, atoms):
    res = block.find_value("_shelx_res_file")
    hkl = block.find_value("_shelx_hkl_file")
    if not res or not hkl:
        raise ValueError("CIF must include SHELX RES and HKL")
    ins = ["TITL CHECK"]
    symbols = []
    found = Counter()
    started = False
    for raw in gemmi.cif.as_string(res).splitlines():
        fields = raw.split()
        if not fields:
            continue
        key = fields[0].upper()
        if key == "CELL":
            started = True
        if key == "SFAC":
            symbols.extend(gemmi.Element(s).atomic_number for s in fields[1:])
        if key == "FVAR":
            ins.append(raw.strip())
            break
        if started:
            ins.append(raw.strip())
    else:
        raise ValueError("Missing FVAR")
    if not started or not symbols:
        raise ValueError("Missing CELL or SFAC")
    data = gemmi.cif.as_string(res)
    for line in re.split(r"(?im)^\s*FVAR\b[^\n]*", data, 1)[1].splitlines():
        fields = line.split()
        if not fields:
            continue
        if fields[:2] == ["HKLF", "4"]:
            break
        if (
            len(fields) >= 7
            and fields[1].isdigit()
            and re.fullmatch(r"[A-Za-z]+\d\w*", fields[0])
        ):
            index = int(fields[1])
            if not 1 <= index <= len(symbols):
                raise ValueError(f"Bad SFAC index: {line}")
            numbers(fields[2:6])
            found[symbols[index - 1]] += 1
            ins.append("  ".join(fields[:6] + ["10.0000"]))
    else:
        raise ValueError("Expected HKLF 4")
    if found != composition(atoms):
        raise ValueError("SHELX and CIF compositions differ")
    lines = []
    for line in gemmi.cif.as_string(hkl).splitlines():
        if not line.strip():
            continue
        indices = tuple(int(line[i : i + 4]) for i in (0, 4, 8))
        lines.append(hkl_line(indices, float(line[12:20]), float(line[20:28])))
        if not any(indices):
            break
    if len(lines) < 2:
        raise ValueError("Missing experimental reflections")
    return "\n".join(ins + ["HKLF 4", ""]), "\n".join(lines) + "\n"


def key(label, theory, stage, first):
    hydrogen = label.upper().startswith("H(")
    xyz = (
        "111"
        if (first and stage < 3 if theory else not hydrogen or stage > 1)
        else "000"
    )
    u = "111111"
    if theory and (hydrogen or stage == 3):
        u = "000000"
    elif not theory and hydrogen:
        u = ("000000", "100000", "111111")[stage - 1]
    multipoles = "00 000 00000 0000000 000000000"
    if theory and stage in (1, 3) and not hydrogen:
        multipoles = "10 111 11111 1111111 111111111"
    if theory and stage == 1 and hydrogen:
        multipoles = "10 111 11111 0000000 000000000"
    return f"{label}  {xyz} {u} 0000000000 000000000000000 {multipoles}"


def master(template, n, theory, stage, first, extinction):
    lines = template.splitlines()

    def locate(pattern):
        for i, line in enumerate(lines):
            if re.match(pattern, line.strip(), re.IGNORECASE):
                return i
        raise ValueError(f"Missing XD section: {pattern}")

    scat = locate(r"SCAT\s")
    end = locate(r"END\s+SCAT")
    atom = locate(r"ATOM\s+ATOM0")
    stop = locate(r"END\s+ATOM")
    keys = locate(r"KEY\s+XYZ")
    kap = locate(r"KAPPA\s")
    ext = locate(r"EXTCN\s+[01]{7}")
    if not scat < end < atom < stop < keys < kap < ext or stop - atom != n + 1:
        raise ValueError("Unexpected XD layout or unsupported dummy atoms")
    lines[locate(r"SELECT\s+model")] = (
        "SELECT  model 0 2 1 0 based_on F^2 test verbose 1"
    )
    lines[locate(r"SELECT\s+cycle")] = (
        "SELECT  cycle 40 dampk 1. cmin 0.6 cmax 1. eigcut 1.d-09 convcrit 0.0"
    )
    if theory:
        for i in range(scat + 1, end):
            fields = lines[i].rsplit(None, 3)
            if len(fields) != 4:
                raise ValueError("Bad SCAT record")
            lines[i] = fields[0] + "  0.0000  0.0000  0.000"
    labels = []
    for i in range(1, n + 1):
        fields = lines[atom + i].split()
        if len(fields) < 12 or fields[11].upper() != "NO":
            raise ValueError("Unsupported site symmetry or short ATOM record")
        labels.append(fields[0])
        fields[9] = str(i)
        lines[atom + i] = "  ".join(fields[:12])
    if (
        len(set(labels)) != n
        or [s.split()[0] for s in lines[keys + 1 : kap] if s.strip()] != labels
    ):
        raise ValueError("ATOM and KEY lists disagree")
    enable = extinction and not theory
    lines[ext] = "EXTCN   " + ("1000000" if enable else "0000000")
    kappa = "111111" if theory and stage > 1 else "000000"
    lines[keys + 1 : ext] = [key(l, theory, stage, first) for l in labels] + [
        "KAPPA   " + kappa
    ] * n
    keep = locate(r"KEEP\s+kappa")
    for i in range(stop, keys):
        cmd = lines[i].strip().lstrip("!").split()
        if not cmd:
            continue
        if cmd[0] == "EXTCN":
            lines[i] = (
                ("" if enable else "!")
                + "EXTCN    *iso aniso *type_1 type_2 type_3 distr_g *distr_l msc_0  msc_1"
            )
        elif cmd[0] == "DMSDA":
            lines[i] = "DMSDA    1.1  1.8"
        elif cmd[0] == "FOUR":
            lines[i] = "FOUR     fmod1 4 2 0 0  fmod2 -1 2 0 0"
        elif i != keep and cmd[:2] == ["KEEP", "kappa"]:
            lines[i] = ""
    lines[keep] = "\n".join(f"KEEP     kappa {j}" for j in range(1, n + 1))
    return "\n".join(lines) + "\n", labels


def fractional(res):
    result = {}
    for line in res.splitlines():
        fields = line.split()
        if fields and re.fullmatch(r"[A-Za-z]{1,2}\([^)]+\)", fields[0]):
            label = fields[0]
            z = gemmi.Element(label.split("(")[0]).atomic_number
            if label in result or len(fields) < 15 or not z:
                raise ValueError(f"Bad XD atom {label}")
            result[label] = (z, numbers(fields[12:15]))
    return result


def cartesian(output, labels):
    section = output.rpartition("Atomic parameters in Cartesian crystal system")[2]
    lines = section.split("----------", 1)[0].splitlines()
    result = {}
    for i, line in enumerate(lines):
        fields = line.split()
        if fields and fields[0] in labels:
            if (
                len(fields) != 4
                or i + 1 >= len(lines)
                or len(lines[i + 1].split()) != 6
                or fields[0] in result
            ):
                raise ValueError("Invalid Cartesian XYZ/U table")
            result[fields[0]] = numbers(fields[1:] + lines[i + 1].split())
    if list(result) != list(labels):
        raise ValueError("Missing or reordered Cartesian coordinates")
    return result


def shifts(previous, current):
    if not previous or previous.keys() != current.keys():
        raise ValueError("Atom identities changed")
    distances = [math.dist(previous[k][:3], row[:3]) for k, row in current.items()]
    norm = math.hypot(*distances)
    n = len(current)
    return {"phi": norm / n, "rmsd": norm / math.sqrt(n), "maximum": max(distances)}


def shift_su(old, value):
    """Absolute fractional shift in units of the current coordinate s.u."""
    match = re.fullmatch(r"([+-]?\d*\.?\d+)\((\d+)\)([eE][+-]?\d+)?", value)
    if old is None or not match or not int(match[2]):
        return ""
    decimals = len(match[1].partition(".")[2])
    power = int((match[3] or "e0")[1:]) - decimals
    return abs(old - float(match[1] + (match[3] or ""))) / (int(match[2]) * 10.0**power)


def write_shifts(path, cycle, previous, block):
    with path.open("a") as out:
        if cycle == 1:
            print("cycle,label,abs_dx_su,abs_dy_su,abs_dz_su", file=out)
        for label, x, y, z in block.find(
            "_atom_site_", ["label", "fract_x", "fract_y", "fract_z"]
        ):
            key = label.replace("(", "").replace(")", "") if cycle == 1 else label
            old = previous[key][1] if key in previous else (None,) * 3
            print(
                cycle,
                label,
                *(shift_su(a, b) for a, b in zip(old, (x, y, z))),
                sep=",",
                file=out,
            )
