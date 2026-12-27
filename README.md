# ReCrystal

**Periodic quantum crystallographic refinement with CRYSTAL and XD**  
Michael Patzer · [IUCrJ 12, 322–333 (2025)](https://journals.iucr.org/m/issues/2025/03/00/fc5082/index.html) · [Dissertation](https://doi.org/10.25926/BUW/0-168)

ReCrystal iterates between periodic electronic structure calculations and
multipole refinement against experimental single-crystal X-ray data.
It generates theoretical structure factors, fits multipole parameters and
updates the crystal geometry until the coordinate criterion is met.

## Choose a version

| | Where to start | Suitable for |
| --- | --- | --- |
| **Revised XD2024** | [Desktop and command-line guide](ReCrystal-XD2024/) · [Download ZIP](https://github.com/MichaelPatzer/ReCrystal/archive/refs/heads/main.zip) | New runs with configurable program paths, EXTI on/off, input preview and separate run directories |
| **Original ReCrystal** | [Original scripts](ReCrystal08/) · [Original instructions](README-original.md) · [Original ZIP](https://github.com/MichaelPatzer/ReCrystal/archive/6f1b20f0a356ceafd9d642c687599c04c1206170.zip) | Reproducing the historical workflow or keeping an existing installation |
| **2023 archive** | [Earlier drivers](Code_version2023/) | Older CRYSTAL17 and XD installations |

The original scripts retain their existing paths. The original ZIP points
to the repository snapshot immediately before the revised edition was added.

## Try the revised edition

Extract the ZIP and open a terminal in its top-level directory.
Use Linux and Python 3.11 or newer. The desktop launcher requires Tkinter.

**Open the desktop launcher**

```bash
python3 ReCrystal-XD2024/run.py
```

Choose **Load serine example** and then **Preview inputs**.
The preview creates the CRYSTAL input files without running any external
scientific software. The **Run log** tab shows the output directory.

**Try the same preview on a server**

```bash
python3 ReCrystal-XD2024/run.py --sample
```

Look in `serin-preview/` for `crystal.d12`, `crystal.d3` and `run.log`.
Use a fresh directory for each preview, e.g. add `--output preview-02`.

## Run a refinement

1. Configure the seven **Program paths** and optionally **XD_DATADIR**. Check and save the paths.
2. Select a SHELXL CIF with embedded RES and HKL data, or load a seven-line input file. Set the queue, resources, electronic structure options and experimental extinction setting.
3. Preview the inputs. Verify the cell, atom list and reflection limits. Choose **Start refinement** when ready.

A live run requires CRYSTAL and PROPERTIES wrappers, SHELXL, XDINI,
XDLSM (XD2024), XDGEOM and local XD setup. These programs are supplied
by your installation. See [configuration and troubleshooting](ReCrystal-XD2024/README.md)
and [the archived serine example](Example/Serin/).

## Compatibility

The revised driver is based on the original XD2024 EXTI-on program.
[Regression tests](tests/test_formats.py) compare 52 file handoffs
over two replayed serine cycles with the original byte fingerprints.
They include all twelve XDLSM master files. EXTI is enabled by default.
An additional test checks the exact differences when EXTI is disabled.

These tests use archived program outputs. Numerical equivalence of a live
calculation still requires a comparison with the same external binaries,
settings and data. For scientific use please cite the [original article](https://journals.iucr.org/m/issues/2025/03/00/fc5082/index.html).
