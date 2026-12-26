# ReCrystal • modular XD2024 port

Experimental implementation of Michael Patzer's ReCrystal workflow.
See [Patzer & Lehmann, IUCrJ 12 (2025), 322–333](https://journals.iucr.org/m/issues/2025/03/00/fc5082/index.html).
Reference implementation at 6f1b20f is ReCrystal08/ReCrystal08_EXTI_on_xdlsmXD2024.
All legacy entry points remain available.

## First run without licensed software

From the repository root on Linux with Python 3.11 or newer:

    python3 -m venv .venv
    . .venv/bin/activate
    python -m pip install -r requirements.txt
    python -m unittest discover -s tests -v
    python -m recrystal Example/Serin/Serin.cif serine.toml preview --prepare

Inspect preview/cycle-001/crystal.d12, preview/crystal.d3, preview/shelx.ins
and preview/experimental.hkl. Always supply a fresh output directory.
Preparation runs no external programs.

## Live run

Copy serine.toml to local.toml. Replace commands with trusted executables on
PATH or absolute paths. Each array is an argument vector. Use synchronous
wrappers for cluster jobs and any software-specific environment setup,
including the legacy xd_start.sh setup if required. The old script is site-specific
and is not in this repository. Export XD library variables before running.
The sample queue and processor count come from the historical Serin input.
Check the basis and functional keywords for the installed CRYSTAL version.
Set extinction = true to reproduce the extinction setting of the XD2024 script.
The example uses false to match the archived experimental keys.

    python -m recrystal Example/Serin/Serin.cif local.toml run-001

Programs run in per-cycle directories. Wrappers must wait for completion,
return nonzero on errors, and leave the following files in their working directory.

| Command | Input | Required output |
| --- | --- | --- |
| crystal | crystal.d12 | crystal.out with SCF ENDED - CONVERGENCE and wavefunction files for PROPERTIES |
| properties | crystal.d3 and wavefunction | crystal.out with XFAC table |
| shelxl | shelx.ins, shelx.hkl | shelx.cif and shelx.fcf |
| xdini | xd.cif, xd.fcf | xd.mas, xd.hkl and initial XD parameters |
| xdlsm | XD master, data and parameters | xd.res and xd_lsm.out |
| xdgeom | final experimental XD files | xd_geo.cif |

Timeout is in seconds per invocation. Site wrappers are responsible for
scheduler cancellation and checking internal program failures. The port
archives SCF output as scf.out before running PROPERTIES. Each of the
three theory and three experimental stages retains its master, parameter
file and listing. Allow for the disk cost of retaining all cycles.

## Scientific conventions and scope

* Single-block CIF with ordered, fully occupied sites, embedded SHELX RES
  and standard fixed-width HKLF 4. Use conventional atom names such as O001.
  Check matching settings, atom identities and coordinates in CIF and RES.
  Only use trusted input files and configurations.
* Independent cell constants follow the space group. Verify unusual settings,
  especially rhombohedral cells, before submitting. Special positions,
  dummy atoms, constrained site symmetries, twinning, complex SHELX
  instructions and disorder are outside the validated scope.
* Full P1 reflection sphere including both Friedel mates, excluding 000.
  The example d_min of 0.8 Å applies only to synthetic data. Synthetic
  intensities are squared amplitudes with sigma = 0.01 I as in ReCrystal08.
  Check HKLF4 rounding for very weak reflections.
* The theory masks differ between initial and later cycles. Experimental
  stages refine heavy atoms first, then include H with isotropic and finally
  anisotropic displacements. Inspect generated masks for each new XD version.
* The default phi is equation (2), sqrt(sum of squared Cartesian shifts)/N.
  Alternatives rmsd and maximum refer to per-atom Cartesian displacement.
  Thresholds are in Å. Compare only like metrics. Atom order, cell setting
  and the molecular image must remain consistent across cycles.
* convergence.jsonl reports all three metrics from cycle two onwards.
  atoms.csv contains Cartesian positions, U in Å² and signed shifts in Å.
  shifts.csv uses absolute fractional changes divided by the current
  coordinate standard uncertainty. Missing uncertainties and unmatched
  starting labels are blank. The first cycle matches O(001) to O001.
  trajectory.xyz contains the final experimental coordinates of each cycle.
* Exit 0 means prepared or converged. Only convergence produces ReCryst.cif.
  Exit 2 after the cycle limit leaves last-unconverged.cif for inspection.
  Failed external calls stop the workflow. Preserve failed directories for diagnosis.

## Validation status

The tests use archived Example/Serin files. They compare the full XFAC input,
the experimental KEY sections and selected parsed values. The test-only replay
copies the same archived result at each stage to exercise handoff, convergence
and the cycle limit. Its zero shift is artificial. It cannot establish numerical
equivalence or executable compatibility.

Before production use, run both implementations with identical executables,
input, extinction and convergence settings. Compare the first theoretical
master and XFAC amplitudes, all six stage listings, R values, H coordinates,
ADPs, X–H and H···A distances and final cycle counts. Investigate discrepancies
before using results in a publication.
