"""Crystallographic input and output. Coordinates are fractional, U Cartesian in Å²."""

import math
from dataclasses import dataclass
from pathlib import Path

import gemmi
import numpy as np


@dataclass
class Model:
    cell: object
    group: object
    labels: list
    symbols: list
    x: np.ndarray
    u: np.ndarray
    ops: np.ndarray
    a: np.ndarray
    b: np.ndarray

    def images(self):
        return (
            self.x @ self.ops[:, :3, :3].transpose(0, 2, 1) + self.ops[:, None, :3, 3]
        )

    def expanded(self):
        frac = self.images().reshape(-1, 3) % 1.0
        for i, site in enumerate(frac):
            d = frac[:i] - site
            if np.any(np.linalg.norm((d - np.rint(d)) @ self.a.T, axis=1) < 0.35):
                raise ValueError(
                    "Special position or overlapping atoms. General positions required."
                )
        return list(zip(self.symbols * len(self.ops), frac @ self.a.T))


def read_model(path):
    block = gemmi.cif.read_file(str(path)).sole_block()
    s = gemmi.make_small_structure_from_block(block)
    if (
        not s.spacegroup
        or not s.sites
        or not s.cell.is_crystal()
        or not s.cell.is_compatible_with_spacegroup(s.spacegroup)
    ):
        raise ValueError("Check space group, unit cell and atom loop.")
    a = np.array(s.cell.orth.mat)
    b = np.linalg.inv(a)
    transform = a @ np.diag(np.linalg.norm(b, axis=1))
    labels, symbols, positions, adps = [], [], [], []
    for site in s.sites:
        if (
            site.label in labels
            or site.disorder_group
            or abs(site.occ - 1) > 1e-6
            or not math.isfinite(site.occ)
        ):
            raise ValueError("Use unique labels and ordered, fully occupied sites.")
        if not 1 <= site.element.atomic_number <= 36:
            raise ValueError(f"Unsupported element {site.element.name}")
        u = np.array(site.aniso.as_mat33())
        u = (
            transform @ u @ transform.T
            if u.any()
            else np.eye(3) * (site.u_iso or 0.015)
        )
        labels.append(site.label)
        symbols.append(site.element.name)
        positions.append(site.fract.tolist())
        adps.append(u)
    m = Model(
        s.cell,
        s.spacegroup,
        labels,
        symbols,
        np.array(positions),
        np.array(adps),
        np.array([op.float_seitz() for op in s.spacegroup.operations()]),
        a,
        b,
    )
    if (
        not np.isfinite(m.x).all()
        or not np.isfinite(m.u).all()
        or np.linalg.eigvalsh(m.u).min() <= 0
    ):
        raise ValueError("Invalid coordinates or non-positive starting ADPs.")
    m.expanded()
    return m


def observations(cif, hkl=None):
    if hkl:
        data = Path(hkl).read_text()
    else:
        block = gemmi.cif.read_file(str(cif)).sole_block()
        raw = block.find_value("_shelx_hkl_file")
        if not raw:
            raise ValueError(
                "Choose an HKLF4 file or use a CIF with embedded reflections."
            )
        data = gemmi.cif.as_string(raw)
    rows = []
    for i, line in enumerate(data.splitlines(), 1):
        if not line.strip():
            continue
        try:
            if len(line) >= 28:
                try:
                    record = [int(line[j : j + 4]) for j in (0, 4, 8)] + [
                        float(line[12:20]),
                        float(line[20:28]),
                    ]
                except ValueError:
                    record = None
            else:
                record = None
            if record is None:
                h, k, l, y, s = line.split()[:5]
                record = [int(h), int(k), int(l), float(y), float(s)]
        except ValueError as err:
            raise ValueError(f"Invalid HKLF4 row {i}") from err
        if not any(record[:3]):
            break
        if not np.isfinite(record).all() or record[4] <= 0:
            raise ValueError(f"Invalid intensity or sigma at row {i}")
        rows.append(record)
    if not rows:
        raise ValueError("Empty reflection file")
    table = np.array(rows)
    return table[:, :3].astype(int), table[:, 3], table[:, 4]


def write_cif(m, path):
    doc = gemmi.cif.Document()
    block = doc.add_new_block("ReCrystal_Py_experimental")
    for tag, v in zip(
        [
            "length_a",
            "length_b",
            "length_c",
            "angle_alpha",
            "angle_beta",
            "angle_gamma",
        ],
        m.cell.parameters,
    ):
        block.set_pair("_cell_" + tag, str(v))
    block.set_pair("_space_group_name_H-M_alt", gemmi.cif.quote(m.group.xhm()))
    sym = block.init_loop("_space_group_symop_", ["operation_xyz"])
    for op in m.group.operations():
        sym.add_row([gemmi.cif.quote(op.triplet())])
    loop = block.init_loop(
        "_atom_site_",
        [
            "label",
            "type_symbol",
            "fract_x",
            "fract_y",
            "fract_z",
            "occupancy",
            "U_iso_or_equiv",
            "adp_type",
        ],
    )
    for name, sym, x, u in zip(m.labels, m.symbols, m.x, m.u):
        loop.add_row(
            [
                gemmi.cif.quote(name),
                sym,
                *[f"{v:.10f}" for v in x],
                "1",
                f"{np.trace(u) / 3:.10f}",
                "Uani",
            ]
        )
    ani = block.init_loop(
        "_atom_site_aniso_", ["label", "U_11", "U_22", "U_33", "U_12", "U_13", "U_23"]
    )
    t = m.b / np.linalg.norm(m.b, axis=1)[:, None]
    for name, u in zip(m.labels, m.u):
        w = t @ u @ t.T
        ani.add_row(
            [
                gemmi.cif.quote(name),
                *[f"{v:.10f}" for v in w[[0, 1, 2, 0, 0, 1], [0, 1, 2, 1, 2, 2]]],
            ]
        )
    doc.write_file(str(path))
