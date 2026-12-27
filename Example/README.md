# Example data

[Revised launcher](../ReCrystal-XD2024/) · [Original software](../ReCrystal08/)

| Crystal | Input | Additional files |
| --- | --- | --- |
| D/L-serine | [Serin.cif](Serin/Serin.cif) | [Seven-line parameter file](Serin/input.txt) · [Reference run](Serin/reference/) |
| Xylitol | [Xylitole.cif](Xylitole/Xylitole.cif) | Historical CIF only |

From the repository root, preview the serine example without running CRYSTAL or XD.

```bash
python3 ReCrystal-XD2024/run.py --sample
```

Use a new output directory for each run. Avoid writing into the example
folders, which contain archived data used by the tests.
