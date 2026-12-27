"""Difference Fourier maps in crystallographic fractional coordinates."""

import gemmi
import numpy as np
from scipy.fft import fftn, next_fast_len


def difference(m, h, fo, fc, path):
    # F(hR)=exp(-2πi h.t)F(h). Average equivalents and Friedel mates.
    coeff = (
        fo * np.divide(fc, abs(fc), out=np.zeros_like(fc), where=abs(fc) > 1e-10) - fc
    )
    indices = np.rint(h @ m.ops[:, :3, :3]).astype(int).reshape(-1, 3)
    values = (coeff * np.exp(-2j * np.pi * (m.ops[:, :3, 3] @ h.T))).ravel()
    shape = tuple(
        next_fast_len(int(max(32, 4 * i + 1))) for i in abs(indices).max(axis=0)
    )
    if np.prod(shape) > 16000000:
        raise ValueError("Difference map exceeds memory limit. Disable maps.")
    grid = np.zeros(shape, complex)
    count = np.zeros(shape, np.int32)
    for idx, val in [(indices, values), (-indices, values.conj())]:
        np.add.at(grid, tuple(idx.T), val)
        np.add.at(count, tuple(idx.T), 1)
    grid /= np.maximum(1, count)
    grid[0, 0, 0] = 0
    rho = fftn(grid, overwrite_x=True).real / m.cell.volume
    ccp = gemmi.Ccp4Map()
    ccp.grid = gemmi.FloatGrid(*shape)
    ccp.grid.set_unit_cell(m.cell)
    ccp.grid.spacegroup = gemmi.find_spacegroup_by_name("P 1")
    np.asarray(ccp.grid)[:] = rho
    ccp.update_ccp4_header()
    ccp.write_ccp4_map(str(path))
    return float(rho.min()), float(rho.max())
