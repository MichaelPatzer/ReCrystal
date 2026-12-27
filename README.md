# ReCrystal

Periodic quantum crystallographic refinement with CRYSTAL and XD  
Michael Patzer · [IUCrJ 12, 322–333 (2025)](https://journals.iucr.org/m/issues/2025/03/00/fc5082/index.html) · [Dissertation](https://doi.org/10.25926/BUW/0-168)

ReCrystal derives multipole parameters from periodic electronic structure
calculations and uses them to refine atomic coordinates and displacement
parameters against experimental single-crystal X-ray data.

[Download ZIP](https://github.com/MichaelPatzer/ReCrystal/archive/refs/heads/main.zip) · [Setup and troubleshooting](ReCrystal-XD2024/README.md) · [Original software](ReCrystal08/) · [Example data](Example/)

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

Please cite the [ReCrystal article](https://journals.iucr.org/m/issues/2025/03/00/fc5082/index.html)
when using the method.
