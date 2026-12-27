# ReCrystal Py

A Windows and Linux desktop prototype for iterative X-ray refinement with periodic density functional theory. All calculations run in the application process through Python libraries.

[**Open the program and installation guide**](ReCrystal-Py/) · [Download this branch as ZIP](https://github.com/MichaelPatzer/ReCrystal/archive/refs/heads/research/python-periodic.zip) · [Original and revised ReCrystal](https://github.com/MichaelPatzer/ReCrystal/tree/main)

**Windows x64** · Open the latest successful [Windows build](https://github.com/MichaelPatzer/ReCrystal/actions/workflows/python-periodic.yml?query=branch%3Aresearch%2Fpython-periodic), download **ReCrystal-Py-Windows-x64** under Artifacts, extract it and run **ReCrystal-Py-Setup-x64.exe**. GitHub sign-in is required for artifacts. The installer includes Python and the calculation libraries.

**From source** · Extract the ZIP and open the **ReCrystal-Py** directory. Try the small hydrogen example first. For measured intensities, start with a structural CIF and either an embedded reflection list or a separate HKLF4 file.

## How the cycle works

1. Gemmi reads the asymmetric unit and generates the crystal.
2. PySCF solves the periodic electronic structure at the current coordinates.
3. Choose direct periodic Hirshfeld partitioning or a fit of atomic multipoles.
4. SciPy refines coordinates, displacement parameters and scale against observed intensities.
5. The updated geometry becomes the input to the next electronic structure calculation.

This branch is experimental. Both methods require independent validation against reference calculations and diffraction data. For the published CRYSTAL and XD workflow, use [main](https://github.com/MichaelPatzer/ReCrystal/tree/main).
