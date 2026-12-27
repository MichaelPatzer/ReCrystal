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
