"""Create synthetic data with known coordinates. Run only to regenerate demo.hkl."""

from pathlib import Path

import gemmi
import numpy as np

from crystal import read_model
from density import static_factors
from refinement import amplitudes, components, fit, scattering

if __name__ == "__main__":
    root = Path(__file__).parent
    m = read_model(root / "demo.cif")
    m.x[0, 0] = 0.08
    m.u[0] = np.diag([0.012, 0.014, 0.016])
    h = gemmi.make_miller_array(m.cell, m.group, 0.8)
    f, energy, n = static_factors(m, h, "sto-3g", "pbe", 1, 0, 2, print)
    p, _, e = fit(m, h, f)
    print(e)
    obs = gemmi.make_miller_array(m.cell, m.group, 0.70)
    y = (
        100
        * np.abs(
            amplitudes(*components(m, obs), scattering(m, obs, p), m.x @ m.a.T, m.u)
        )
        ** 2
    )
    with (root / "demo.hkl").open("w") as out:
        for (i, j, k), v in zip(obs, y):
            out.write(f"{i:4d}{j:4d}{k:4d}{v:8.3f}{0.1:8.3f}\n")
