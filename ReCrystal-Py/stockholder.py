"""Periodic Hirshfeld partition on atom-centred grids. Lengths in bohr."""

from itertools import product

import numpy as np
from pyscf import gto
from pyscf.dft.gen_grid import gen_atomic_grids
from pyscf.lib import param
from pyscf.scf import atom_hf
from scipy.spatial import cKDTree

from refinement import amplitudes, components


def reference(sym, basis):
    atom = gto.M(
        atom=[(sym, (0, 0, 0))], basis=basis, spin=gto.charge(sym) % 2, verbose=0
    )
    solver = (atom_hf.AtomHF1e if atom.nelectron == 1 else atom_hf.AtomSphAverageRHF)(
        atom
    )
    solver.chkfile = None
    solver.kernel()
    if not solver.converged:
        raise RuntimeError(f"Atomic HF failed for {sym}")
    r = np.linspace(0, 20, 40001)
    ao = atom.eval_gto("GTOval_sph", np.column_stack([r, 0 * r, 0 * r]))
    rho = np.einsum(
        "ij,ij->i",
        ao @ solver.make_rdm1().reshape(-1, atom.nao, atom.nao).sum(axis=0),
        ao,
    )
    if abs(np.trapezoid(4 * np.pi * r * r * rho, r) - atom.nelectron) > 1e-4:
        raise ValueError(f"Check neutral reference basis for {sym}")
    return r, rho


def partition(cell, density, points, m, h, basis, grid, log):
    grids = gen_atomic_grids(cell, level=grid, prune=None)
    refs = {s: reference(s, basis) for s in set(m.symbols)}
    lattice = cell.lattice_vectors()
    inverse = np.linalg.inv(lattice)
    # Fold all sample points into [0,1)^3. Include all centres within 20 bohr.
    extent = np.ceil(20 * np.linalg.norm(inverse, axis=0)).astype(int)
    offsets = np.array(list(product(*(range(-i, i + 1) for i in extent)))) @ lattice
    trees = {}
    for s in refs:
        sites = cell.atom_coords()[
            np.array([cell.atom_symbol(i) == s for i in range(cell.natm)])
        ]
        trees[s] = cKDTree((sites[None, :, :] + offsets[:, None, :]).reshape(-1, 3))
    q, shift = components(m, h)
    indices, back = np.unique(
        (h @ m.ops[:, :3, :3]).reshape(-1, 3), axis=0, return_inverse=True
    )
    freq = 2 * np.pi * param.BOHR * (indices @ m.b)
    factors = []
    populations = []
    for i, s in enumerate(m.symbols):
        rel, weights = grids[s]
        radius = np.linalg.norm(rel, axis=1)
        keep = radius < 20
        rel = rel[keep]
        xyz = (((rel + cell.atom_coords()[i]) @ inverse) % 1) @ lattice
        norm = np.zeros(len(xyz))
        rho = np.zeros(len(xyz))
        for start in range(0, len(xyz), 512):
            sl = slice(start, start + 512)
            sub = cKDTree(xyz[sl])
            for element, tree in trees.items():
                pairs = sub.sparse_distance_matrix(tree, 20, output_type="coo_matrix")
                norm[sl] += np.bincount(
                    pairs.row,
                    weights=np.interp(pairs.data, *refs[element]),
                    minlength=sub.n,
                )
            for k, dm in zip(points, density):
                ao = cell.pbc_eval_gto("GTOval_sph", xyz[sl], kpt=k)
                rho[sl] += np.einsum("ij,ij->i", ao @ dm, ao.conj()).real / len(points)
        mass = (
            weights[keep]
            * rho
            * np.interp(radius[keep], *refs[s])
            / np.maximum(norm, 1e-100)
        )
        populations.append(mass.sum())
        log(f"{m.labels[i]}  {mass.sum():.6f} electrons")
        valid = abs(mass) > 1e-15
        values = np.concatenate(
            [
                np.exp(1j * (block @ rel[valid].T)) @ mass[valid]
                for block in np.array_split(freq, max(1, int(np.ceil(len(freq) / 48))))
            ]
        )
        factors.append(values[back].reshape(q.shape[:2]))
    total = sum(populations) * len(m.ops)
    if not np.isfinite(total) or abs(total - cell.nelectron) > 0.001 * cell.nelectron:
        raise ValueError(f"Integrated {total} electrons. Increase partition grid.")
    factors = np.array(factors)
    pred = amplitudes(q, shift, factors, m.x @ m.a.T, np.zeros_like(m.u))
    return factors, pred, np.array(populations)
