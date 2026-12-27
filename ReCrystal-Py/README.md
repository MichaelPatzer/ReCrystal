# ReCrystal Py

Experimental all-Python workflow for periodic multipole refinement.
This research branch is separate from the published ReCrystal driver.
It does not call CRYSTAL, SHELXL, XD or any external calculation program.
The Python wheels include native numerical libraries.

## Windows x64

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
- The experimental objective is the sum of squared intensity differences weighted by inverse variance. Multipoles stay fixed within each experimental fit. The stages refine non-H atoms, then include H with isotropic and finally anisotropic displacement parameters. The solver uses analytical derivatives and a positive-definite tensor parameterization.
- From the second cycle onward, convergence requires the Euclidean norm of all Cartesian site shifts divided by the number of independent sites to fall below 0.0001 Å. Also inspect the largest individual shift.

## Inspecting a result

Each run saves settings.json, run.log and history.json. Each cycle includes the starting and updated structural CIFs, multipoles.json, theory.txt and observations.txt. A completed run writes refined.cif if the coordinate criterion is met or unconverged.cif at the cycle limit. Output CIFs contain the structural model only. Keep the original data and metadata.

The prototype does not implement the full Hansen–Coppens model, XD κ refinement, EXTI, disorder, special-position constraints, standard uncertainties or residual maps. The compiled libraries run locally. No separate crystallographic solver installation is required.

## Tests

Run `python -m unittest -v` in this directory with the dependencies installed. The tests cover periodic hydrogen and water, electron counts, Friedel symmetry, k sampling, analytical derivatives versus finite differences, model recovery and input checks. The serine import test uses the repository example when available. The desktop smoke test requires a display.
