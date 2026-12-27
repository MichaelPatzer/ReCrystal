# ReCrystal

**How can the crystal environment be included when refining hydrogen positions from X-ray diffraction data?** ReCrystal uses the electron density of the periodic crystal to derive the multipole parameters used in the experimental refinement. The model is recalculated as the geometry changes.

[Read the IUCrJ paper](https://doi.org/10.1107/S2052252525002040) · [Original software](ReCrystal08/) · [Revised XD2024 launcher](ReCrystal-XD2024/) · [Example data](Example/) · [Download ZIP](https://github.com/MichaelPatzer/ReCrystal/archive/refs/heads/main.zip)

## The idea behind the IUCrJ study

Hydrogen scatters X-rays weakly, and bonding redistributes electron density around the nucleus. The study investigated whether a periodic description of this density could improve the determination of hydrogen positions, especially in intermolecular hydrogen bonds. It compared X-ray refinements of **D/L-serine and xylitol** with neutron diffraction reference structures.

### One refinement cycle

1. **Calculate the crystal density.** CRYSTAL17 uses the current geometry and periodic boundary conditions to calculate theoretical structure factors.
2. **Fit theoretical multipoles.** XD represents the calculated density with a Hansen–Coppens multipole model.
3. **Refine the experimental structure.** Keep the theoretical multipole parameters fixed while refining coordinates and displacement parameters against measured X-ray diffraction data.
4. **Update the geometry.** Repeat the periodic calculation and refinement until the coordinate shifts satisfy the convergence criterion.

### Citation

Michael Patzer and Christian W. Lehmann (2025). [Solid-state calculations for iterative refinement in quantum crystallography using the multipole model](https://doi.org/10.1107/S2052252525002040). *IUCrJ* **12**, 322–333.

[Dissertation](https://doi.org/10.25926/BUW/0-168) · [Setup and troubleshooting](ReCrystal-XD2024/README.md)

## Start here

Extract the ZIP and open a terminal in the top-level directory.
On Linux with Python 3.11+ and Tkinter, open the desktop launcher.

```bash
python3 ReCrystal-XD2024/run.py
```

Select **Load serine example** → **Preview inputs**. The **Run log** tab
shows the folder containing the CRYSTAL input files.

On a server without a graphical display, run the same preview with

```bash
python3 ReCrystal-XD2024/run.py --sample
```

The preview writes to a new `serin-preview/` folder. For a live refinement,
[configure the external programs](ReCrystal-XD2024/README.md#program-configuration)
and check the cluster settings before submitting a job.

## Repository guide

| Folder | Contents |
| --- | --- |
| [ReCrystal-XD2024](ReCrystal-XD2024/) | Revised desktop and command-line launcher, external paths and EXTI control |
| [ReCrystal08](ReCrystal08/) | Original drivers, 2023 archive, cluster scripts and historical documentation |
| [Example](Example/) | Serine and xylitol inputs, with the archived serine run kept separately |
| [tests](tests/) | File-format, launcher and desktop regression tests |

## Reproducibility

The [original snapshot](https://github.com/MichaelPatzer/ReCrystal/tree/6f1b20f0a356ceafd9d642c687599c04c1206170)
preserves the historical layout. The revised XD2024 tests compare 52 file
handoffs over two replayed serine cycles with the original byte fingerprints.
Live numerical comparisons require the same external software and settings.

