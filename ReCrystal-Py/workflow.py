"""One process from CIF and HKLF4 to an iteratively refined model."""

import json
from pathlib import Path

import gemmi
import numpy as np
from threadpoolctl import threadpool_limits

from crystal import observations, read_model, write_cif
from density import static_factors
from refinement import fit, refine

ROOT = Path(__file__).resolve().parent


def run(
    cif,
    hkl,
    out,
    basis="sto-3g",
    xc="pbe",
    kmesh=1,
    level=0,
    cycles=8,
    dmin=0.8,
    threads=2,
    log=print,
    stop=None,
    method="multipole",
    grid=2,
    wavelength=None,
    weighting="sigma",
    maps=True,
):
    if (
        min(kmesh, cycles, threads) < 1
        or not 0 <= level <= 9
        or not np.isfinite(dmin)
        or dmin <= 0
    ):
        raise ValueError(
            "Check k grid, cycle count, threads, DFT grid level and resolution."
        )
    if method not in ("hirshfeld", "hirshfeld-i", "multipole") or grid not in range(
        1, 6
    ):
        raise ValueError("Check density model and partition grid (1–5).")
    model = read_model(cif)
    h, y, sd = observations(cif, hkl)
    if wavelength is not None and not np.all(
        (wavelength * np.linalg.norm(h @ model.b, axis=1) > 0)
        & (wavelength * np.linalg.norm(h @ model.b, axis=1) < 2)
    ):
        raise ValueError(
            "Check wavelength against measured resolution before enabling EXTI"
        )
    ref = gemmi.make_miller_array(model.cell, model.group, dmin)
    if not len(ref):
        raise ValueError("No theoretical reflections at this resolution.")
    out = Path(out)
    out.mkdir(parents=True, exist_ok=False)
    history = []
    options = {
        "wavelength": wavelength,
        "weighting": weighting,
        "maps": maps,
        "cif": str(cif),
        "hkl": str(hkl or "embedded"),
        "basis": basis,
        "method": method,
        "grid": grid,
        "xc": xc,
        "kmesh": kmesh,
        "level": level,
        "cycles": cycles,
        "dmin": dmin,
        "threads": threads,
        "pyscf": __import__("pyscf").__version__,
    }
    (out / "settings.json").write_text(json.dumps(options, indent=2))

    def report(line):
        with (out / "run.log").open("a", encoding="utf8") as f:
            print(line, file=f)
        log(line)

    report(
        f"{len(model.x)} ASU sites, {len(h)} observations, {len(ref)} theoretical reflections"
    )
    with threadpool_limits(limits=threads):
        for cycle in range(1, cycles + 1):
            if stop and stop.is_set():
                raise InterruptedError("Stopped before next cycle.")
            folder = out / f"cycle-{cycle:03d}"
            folder.mkdir()
            report(f"Cycle {cycle} | {basis} / {xc}")
            x0 = model.x.copy()
            write_cif(model, folder / "start.cif")
            state = {} if method.startswith("hirshfeld") else None
            report(method)
            f, e, n = static_factors(
                model, ref, basis, xc, kmesh, level, threads, report, state=state
            )
            direct = None
            if state is not None:
                from stockholder import partition

                factors, full, pop = partition(
                    **state,
                    m=model,
                    h=np.vstack([ref, h]),
                    basis=basis,
                    grid=grid,
                    iterative=method == "hirshfeld-i",
                    log=report,
                )
                state.clear()
                pred = full[: len(ref)]
                error = float(np.linalg.norm(pred - f) / max(np.linalg.norm(f), 1e-12))
                direct = factors[:, :, len(ref) :]
                params = None
                np.savez_compressed(
                    folder / "hirshfeld.npz",
                    labels=model.labels,
                    populations=pop,
                    hkl=h,
                    ops=model.ops,
                    factors=direct,
                )
                if not np.isfinite(error) or error > 0.005:
                    raise ValueError(
                        f"Static reconstruction error {error:.5g}. Increase partition grid."
                    )
            else:
                params, pred, error = fit(model, ref, f)
            np.savetxt(
                folder / "theory.txt",
                np.column_stack([ref, f.real, f.imag, pred.real, pred.imag]),
                header="h k l A_SCF B_SCF A_model B_model",
            )
            if params is not None:
                (folder / "multipoles.json").write_text(
                    json.dumps(
                        {label: p.tolist() for label, p in zip(model.labels, params)},
                        indent=2,
                    )
                )
            report(f"Static complex relative misfit: {error:.6f}")
            if stop and stop.is_set():
                raise InterruptedError("Stopped before fitting observations.")
            details = {}
            calc, scale, r1 = refine(
                model,
                h,
                y,
                sd,
                params,
                report,
                direct=direct,
                wavelength=wavelength,
                weighting=weighting,
                details=details,
            )
            limits = None
            if maps:
                from maps import difference

                limits = difference(
                    model, h, details["fo"], details["fc"], folder / "difference.ccp4"
                )
                report(f"Difference density {limits[0]:.4f} to {limits[1]:.4f} e/Å³")
            model.expanded()
            dist = np.linalg.norm((model.x - x0) @ model.a.T, axis=1)
            phi = float(np.linalg.norm(dist) / len(dist))
            np.savetxt(
                folder / "observations.txt",
                np.column_stack([h, y, sd, calc, y - calc]),
                header="h k l Iobs sigma Icalc residual",
            )
            write_cif(model, folder / "model.cif")
            converged = cycle >= 2 and phi < 1e-4
            row = {
                "cycle": cycle,
                "EXTI": details["exti"],
                "difference_range": limits,
                "energy_Eh": e,
                "F000": n,
                "static_relative_error": error,
                "scale": scale,
                "R1": r1,
                "phi_A": phi,
                "max_shift_A": float(max(dist)),
                "converged": converged,
            }
            history.append(row)
            (out / "history.json").write_text(
                json.dumps(history, indent=2, allow_nan=False)
            )
            report(f"R1 {r1:.7f}   phi {phi:.7f} Å   largest shift {max(dist):.7f} Å")
            if converged:
                break
    write_cif(model, out / ("refined.cif" if converged else "unconverged.cif"))
    report(
        "Coordinate criterion reached"
        if converged
        else "Cycle limit reached without convergence"
    )
    return history
