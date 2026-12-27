# ReCrystal Studio

Desktop software for iterative aspherical X-ray refinement and MD ensemble reweighting. The Windows x64 installer includes Python and the numerical libraries. All calculations run locally in the application process.

[**Windows builds**](https://github.com/MichaelPatzer/ReCrystal/actions/workflows/python-periodic.yml?query=branch%3Aresearch%2Fpython-periodic) · [User guide and source](ReCrystal-Py/) · [Published and revised ReCrystal](https://github.com/MichaelPatzer/ReCrystal/tree/main)

Choose a successful build, download **ReCrystal-Studio-Windows-x64** from Artifacts and extract the ZIP. Run ReCrystal-Studio-Setup-x64.exe. Sign in to GitHub for downloads.

| Workspace | Tools |
| --- | --- |
| Structure | Rotate the unit cell, inspect 50% ellipsoids and click atoms for distances and angles |
| Refine | Periodic PySCF with direct Hirshfeld, iterative Hirshfeld-I or a simplified multipole model |
| Corrections | Refine EXTI, choose intensity weights and inspect CCP4 difference maps |
| Ensemble | Reweight complex frame factors against measured intensities |

Version 0.3.0 is a research build. Review the [scope and validation limits](ReCrystal-Py/) before using results. The historical workflow remains on main.
