# XD2024 with external program paths

This branch modifies only the EXTI-on XD2024 driver. Keep the existing
seven stdin lines and use a **fresh working directory for every run**.
The original file names and append modes are preserved. Never run in
the archived example directory or a directory containing valuable files.

Copy paths.ini to a private location and edit the seven paths. Use absolute
paths for cluster wrappers and the site-specific xd_start.sh. Relative paths
are resolved from the run directory. Bare executables use PATH. Paths with
spaces need no quotes. Wrappers must wait until jobs finish and return
a nonzero exit status on failure. As before, bash runs xd_start.sh in a
child process. Export any required environment variables beforehand.

From the repository root on Linux after preparing the local configuration:

    export RECRYSTAL_PATHS="$HOME/recrystal-local.ini"
    root="$PWD"
    mkdir serin-run && cd serin-run
    cp "$root/Example/Serin/Serin.cif" .
    python3 "$root/ReCrystal08/ReCrystal08_EXTI_on_xdlsmXD2024" < "$root/Example/Serin/input.txt" > Out.txt 2>&1

Without the environment variable the driver reads paths.ini beside the script.
The CIF is read once. XFAC generation visits the original index box once
and keeps the 0.8 Å threshold, arithmetic order and original field widths.
The XD writers, masks and coordinate convergence criterion remain in place.

## Regression test

Run from the root with Python 3.11+ on Linux.

    python3 -m unittest discover -s tests -v

The test replays archived Serin outputs, with xd.res as initial parameter
fixture and xd.mas as template. The reference manifest captures lengths
and SHA-256 digests of raw bytes at 52 file handoffs and two setup calls
from the unmodified driver at 6f1b20f. This includes all 12 XDLSM master
files over two cycles. Whitespace, trailing blanks and line endings count.
The simulation checks file compatibility only. Test live CRYSTAL, SHELXL
and XD2024 installations before relying on numerical results.
