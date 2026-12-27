# ReCrystal Py

Experimental all-Python workflow for periodic multipole refinement.
This research branch is separate from the published ReCrystal driver.
It does not call CRYSTAL, SHELXL, XD or any external calculation program.
The Python wheels include native numerical libraries.

## Windows x64 installer

Download the Windows x64 artifact from a successful GitHub Actions build. Extract and run ReCrystal-Py-Setup-x64.exe. This unsigned research build installs for the current user, with desktop and Start menu shortcuts. Remove it through Windows Installed Apps. Your calculation folders remain separate.

Open ReCrystal Py, choose **Load synthetic H₂** and drag the cell to rotate it. Choose **hirshfeld** or **multipole**, then **Start refinement**. The structure tab shows the last completed model. Review the log and output folder before interpreting it. The demo observations were generated with the multipole model, so the two methods should yield different residuals.

## Density models

The GUI and CLI default to **hirshfeld**. Select **multipole** to reproduce the earlier research prototype. Python callers of workflow.run retain the previous multipole default. Pass method="hirshfeld" for direct partitioning.

**Hirshfeld** uses the periodic SCF density directly. Each independent site receives the fraction of the density defined by its neutral spherical HF free-atom reference divided by the sum of references including periodic images. The references use the selected basis and a 20 bohr radial cutoff. At each outer cycle, numerical integration on atom-centred grids gives complex form factors at the measured and symmetry-transformed scattering vectors. These stay fixed during the inner ADP and coordinate fit. No multipole projection is applied.

Each hirshfeld.npz stores site labels, integrated populations, measured indices, symmetry operators and complex form factors indexed by site, operation and reflection. The calculation stops for an electron count error above 0.1% or a relative complex reconstruction error above 0.5% on the theoretical reflection set. These are diagnostic thresholds. Check stability with higher Hirshfeld grids (1–5, default 2), particularly at high resolution. Theory d min sets the reconstruction check range and does not truncate measured data. Test k sampling, basis, DFT grid and radial cutoff independently before drawing physical conclusions.

**Multipole** projects the static structure factors onto the approximate atom model described below. The Hirshfeld grid has no effect on this mode.

## Windows x64 from source

Install 64-bit Python 3.12 with Tcl/Tk. Open PowerShell in this directory.

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install --only-binary=:all: -r requirements.txt
.\.venv\Scripts\python.exe desktop.py
```

Choose **Load synthetic H₂** and **Start refinement**. The first example
uses PBE/STO-3G in a 4 Å cubic cell with inversion symmetry, Γ sampling
and a small DFT grid. These are demonstration settings.
Each run creates a separate folder. Stop waits for a calculation boundary.

## Scientific status

The atomic deformation model is a research approximation. It differs from
XD in the radial functions, population constraints and target function.
The demo checks internal consistency. Independent experimental validation
is required before scientific interpretation.

## Measured data

Use a single-block structural CIF with full occupancies and atoms on general positions. Select the corresponding HKLF4 file or use the embedded SHELX reflection list. Intensities require positive standard uncertainties. Keep the CIF and intensities in the same setting. Supply an already solved structure and appropriately corrected measurements.

For a command-line run in PowerShell, replace the example paths with your files. The output folder must be new.

```powershell
.\.venv\Scripts\python.exe run.py sample.cif --hkl sample.hkl --out run-sample
.\.venv\Scripts\python.exe run.py --help
```

Omit --hkl for embedded observations. Running without arguments selects the synthetic example. Exit code 2 can indicate a cycle limit or an argument error. Check the log.

## Model and convergence

- Periodic closed-shell RKS or KRKS with density fitting. The k mesh value sets each of the three dimensions. Increase basis quality, integration level and sampling independently to check convergence.
- Fourier transforms of AO products give complex static factors from the density matrix. F(000) checks electron count. The resolution cutoff applies to theoretical reflections.
- A regularized fit uses a neutral IT92 reference and charge-conserving Slater-type deformations through order four (two for hydrogen). Review the relative complex residual in each cycle.
- The experimental objective is the sum of squared intensity differences weighted by inverse variance. Atomic form factors stay fixed within each experimental fit. The stages refine non-H atoms, then include H with isotropic and finally anisotropic displacement parameters. The solver uses analytical derivatives and a positive-definite tensor parameterization.
- From the second cycle onward, convergence requires the Euclidean norm of all Cartesian site shifts divided by the number of independent sites to fall below 0.0001 Å. Also inspect the largest individual shift.

## Inspecting a result

Each run saves settings.json, run.log and history.json. Each cycle includes the starting and updated structural CIFs, multipoles.json or hirshfeld.npz, theory.txt and observations.txt. A completed run writes refined.cif if the coordinate criterion is met or unconverged.cif at the cycle limit. Output CIFs contain the structural model only. Keep the original data and metadata.

The prototype does not implement the full Hansen–Coppens model, XD κ refinement, EXTI, disorder, special-position constraints, standard uncertainties or residual maps. The compiled libraries run locally. No separate crystallographic solver installation is required.

## Tests

Run `python -m unittest -v` in this directory with the dependencies installed. The tests cover periodic hydrogen and water, electron counts, Friedel symmetry, k sampling, analytical derivatives versus finite differences, model recovery and input checks. The serine import test uses the repository example when available. The desktop smoke test requires a display.
