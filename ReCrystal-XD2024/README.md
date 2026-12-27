# ReCrystal · revised XD2024 edition

[Back to version selection](../README.md) · [Original driver](../ReCrystal08/ReCrystal08_EXTI_on_xdlsmXD2024) · [Path template](paths.ini)

The launcher and driver use the Python standard library. Run the commands
below from the **repository root** with Python 3.11+ on Linux. For a graphical
desktop, install Tkinter (on Debian/Ubuntu the package is python3-tk).
The command line works without Tk or a graphical display.

## Desktop

```bash
python3 ReCrystal-XD2024/run.py
```

* **Refinement** — select a CIF, use **Load serine example** or import an
  existing seven-line input.txt. The example button loads the CIF. Loading
  [input.txt](../Example/Serin/input.txt) also fills the historic parameters.
  Replace the example queue and processor count with local values.
* **Program paths** — use Browse or type executable names on PATH.
  **Check paths** tests availability, not versions, licenses or job submission.
  **Save on this computer** writes the program settings to
  `~/.config/recrystal/paths.ini`. A later save replaces that file.
* **Preview inputs** — creates a new timestamped folder and the initial
  CRYSTAL geometry and XFAC inputs. The preview does not run XD or generate
  a final XD master file. EXTI only affects the experimental XD steps.
* **Start refinement** — creates a separate directory under **Save runs under**.
  The original CIF stays in place. Follow progress on **Run log**.
  Closing the window does not cancel a running job on the cluster.

## Program configuration

The launcher reads an explicit `--paths` file first, then the
`RECRYSTAL_PATHS` environment variable, the saved local settings, or the
bundled [paths.ini](paths.ini). Use absolute paths without shell quotes,
including for paths containing spaces. A name without a directory is
looked up on PATH. Use a fully qualified directory for XD_DATADIR.

| Setting | Required behavior |
| --- | --- |
| subcry17 | CRYSTAL wrapper accepting `-n N -q QUEUE crystal` and reading crystal.d12 |
| subprop17 | PROPERTIES wrapper with the same arguments, reading crystal.d3 and producing crystal.out with XFAC output |
| xd_start | Readable local Bash setup script called before theoretical SHELXL runs |
| shelxl | SHELXL executable, called with `shelx` |
| xdini | XDINI, called with `check cif vm` |
| xdlsm | XD2024 least-squares executable, called with `check` |
| xdgeom | XDGEOM producing xd_geo.cif |
| XD_DATADIR | Optional XD data directory inherited by child processes |

The [historical cluster wrappers](../ReCrystal08/sub_script/) are site-specific examples.
Adapt local copies to the cluster. Both wrappers must wait for completion
and propagate failures. The historical xd_start.sh is not distributed.
Point xd_start to your site's script. As in the original, it runs in a child
shell. Export persistent variables before launching or set XD_DATADIR here.

## Command line

Make a local copy of the INI template, edit the paths, then check them.

```bash
cp ReCrystal-XD2024/paths.ini my-paths.ini
python3 ReCrystal-XD2024/run.py --paths my-paths.ini --check
```

Preview a CIF without submitting a job.

```bash
python3 ReCrystal-XD2024/run.py Example/Serin/Serin.cif --preview --output check-serine
```

Example live invocation with experimental extinction enabled. Replace
the queue with your own and review the settings before submission.

```bash
python3 ReCrystal-XD2024/run.py Example/Serin/Serin.cif \
  --paths my-paths.ini --output serine-01 --queue ep29th --processors 32 \
  --basis def2-TZVP --functional PBE --grid "8 8" --cycles 10 --exti on
```

Use `--exti off` to leave the experimental EXTCN instruction commented
and the seven extinction flags zero. Theoretical stages remain unchanged.
The driver retains the original F² model, coordinate criterion and
0.8 Å theoretical cutoff. Each run stores input.cif, input.txt, options.txt,
paths.ini and run.log. Local paths may contain identifying information.
Review these files before sharing a run directory.

## Checks and boundaries

* This is the original positional SHELXL reader. Use the [example layout](../Example/Serin/Serin.cif),
  including single-quoted H–M symbol, consecutive cell parameters and the
  atom loop ending with the disorder-group column. A blank line separates
  the atom records from the next loop. The basic checks do not validate
  every SHELX instruction, special position, element or disorder model.
* The original reflection search is limited to indices from −50 to 50.
  Check larger cells and unusual settings manually before a live run.
* Exit 0 indicates a completed preview or coordinate convergence.
  Exit 2 after a run indicates that the cycle limit was reached.
  ReCryst.cif then contains the last unconverged result. Inspect run.log,
  ReCryst.out and ReCryst_convergence.log before using any result.
* Keep the archived example and original installation separate from
  working directories. Always launch through run.py to isolate generated files.

Run `python3 -m unittest discover -s tests -v` from the repository root.
Use `xvfb-run -a` before the command to include the desktop test on a
headless Linux host with Xvfb. The test replays archived Serin outputs,
using xd.mas as the template and xd.res as the initial parameter fixture.
The [manifest](../tests/serin_bytes.json) contains byte lengths and SHA-256
fingerprints captured from the original XD2024 driver at commit 6f1b20f.

### Element symbols

The original element table used Ki at position 14 and substring matching,
which could assign atomic number 14 to K and omit Si. This edition uses
exact symbols and writes Si as 14 and K as 19. The field separators and
coordinate precision are unchanged. The launcher accepts symbols H to Br.
This is a writer check only. Verify basis and XD scattering data separately.
