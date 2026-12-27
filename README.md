# ReCrystal Studio

Desktop software for **aspherical X-ray refinement and molecular dynamics ensemble reweighting**. Studio runs periodic electronic structure calculations with PySCF and fits diffraction intensities locally. It includes a structure viewer, difference maps and a tabular refinement history.

[User guide](docs/guide.md) · [Application](studio/) · [Windows build and tests](.github/workflows/studio.yml) · [License](LICENSE)

## Install on Windows x64

1. Sign in to GitHub and open **Actions → ReCrystal Studio on Windows and Linux**.
2. Choose a successful run. Under **Artifacts**, download **ReCrystal-Studio-Windows-x64**.
3. Extract the ZIP and run **ReCrystal-Studio-Setup-x64.exe**. This unsigned research build installs for the current user and includes Python and the calculation libraries.
4. Open **ReCrystal Studio** from the Start menu. Choose **Load synthetic H₂** and **Start refinement**. Inspect the structure, difference density and results tabs.

## Choose a workflow

| Goal | Where to start |
| --- | --- |
| Calculate aspherical atomic form factors from the periodic density | **Refine → hirshfeld** |
| Update charge-dependent reference densities iteratively | **Refine → hirshfeld-i** |
| Fit a simplified multipole representation | **Refine → multipole** |
| Set intensity weights, EXTI and difference maps | **Corrections** |
| Reweight precomputed complex frame factors against measured intensities | **Ensemble** |
| Inspect 50% ellipsoids, distances and angles | **Structure** |

Use a solved single-block CIF and embedded SHELX observations or a separate HKLF4 file. The ensemble workflow uses a frame file and a matching experimental reflection list. See the [input formats, methods and outputs](docs/guide.md).

## Run from source

Use 64-bit Python 3.12 with Tkinter in a fresh virtual environment. From the repository root run

```sh
cd studio
python -m pip install -r requirements.txt
python desktop.py
```

From the same directory, run `python run.py --help` for the command line or `python -m unittest -v` for the test suite. The [serine test fixture](tests/data/Serin.cif) is included. No separate CRYSTAL, XD or SHELXL installation is needed.

## Scientific scope

Version 0.3.0 is research software. The demonstration uses a small basis and coarse sampling. Check grid, basis and k-point convergence before interpreting experimental results. The current structure model assumes full occupancies and general positions. Hirshfeld-I supports H, B, C, N, O and F within the singly charged reference interval. The multipole model is approximate. Standard uncertainties are not implemented.

## Provenance and references

Studio originated in [Michael Patzer’s ReCrystal development branch](https://github.com/MichaelPatzer/ReCrystal/tree/2ed7c33e4cfd2041eea47971733418ec8293d0aa/ReCrystal-Py). Its implementation and validation are separate from the [CRYSTAL and XD workflow](https://github.com/MichaelPatzer/ReCrystal) described in [IUCrJ (2025)](https://doi.org/10.1107/S2052252525002040). The serine fixture comes from that repository. For the ensemble method see the [PCCP article](https://doi.org/10.1039/D6CP03492F).
