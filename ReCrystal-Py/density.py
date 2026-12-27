"""Periodic all-electron RKS and analytic Fourier transforms of AO products."""

import numpy as np
from pyscf import lib
from pyscf.pbc import dft, gto
from pyscf.pbc.df.ft_ao import ft_aopair
from pyscf.pbc.dft.gen_grid import BeckeGrids


def static_factors(m, h, basis, xc, kmesh, level, threads, log, *, state=None):
    lib.num_threads(threads)
    cell = gto.Cell()
    cell.a = m.a.T
    cell.atom = m.expanded()
    cell.unit = "Angstrom"
    cell.basis = basis
    cell.precision = 1e-7
    cell.verbose = 2
    cell.build()
    if cell.nelectron % 2:
        raise ValueError("Closed-shell model requires an even electron count.")
    points = cell.make_kpts([kmesh] * 3)
    log(f"{cell.natm} atoms, {cell.nao_nr()} AOs, {len(points)} k points")
    mf = (
        dft.RKS(cell, xc=xc) if kmesh == 1 else dft.KRKS(cell, kpts=points, xc=xc)
    ).density_fit()
    mf.grids = BeckeGrids(cell)
    mf.grids.level = level
    mf.conv_tol = 1.0e-8
    mf.max_cycle = 80
    mf.chkfile = None
    mf.callback = lambda info: log(
        f"  SCF {info['cycle'] + 1:2d}   {info['e_tot']:.10f} Eh"
    )
    energy = mf.kernel()
    if not mf.converged or not np.isfinite(energy):
        raise RuntimeError("SCF did not converge. No trial density accepted.")
    dm = np.asarray(mf.make_rdm1()).reshape(len(points), cell.nao_nr(), cell.nao_nr())
    if state is not None:
        state.update(cell=cell, density=dm, points=points)
    # PySCF uses exp(-i G.r). Crystallographic F uses the positive sign.
    gv = -np.vstack((np.zeros((1, 3)), h)) @ cell.reciprocal_vectors()
    result = np.zeros(len(gv), complex)
    size = max(1, min(256, 32000000 // (16 * cell.nao_nr() ** 2)))
    for k, d in zip(points, dm):
        for start in range(0, len(gv), size):
            sl = slice(start, start + size)
            pairs = ft_aopair(
                cell, np.ascontiguousarray(gv[sl]), kpti_kptj=np.stack((k, k))
            )
            result[sl] += np.einsum("gij,ji->g", pairs, d) / len(points)
    if not np.isfinite(result).all() or abs(result[0] - cell.nelectron) > 1.0e-4:
        raise RuntimeError(f"Fourier electron-count check failed: {result[0]}")
    log(f"F(000) = {result[0].real:.7f} electrons")
    return result[1:], float(energy), float(result[0].real)
