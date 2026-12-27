"""In-process Flist reweighting following Patzer et al., DOI 10.1039/D6CP03492F."""

import json
from pathlib import Path

import numpy as np
from scipy.special import softmax
from threadpoolctl import threadpool_limits


def load_frames(flist, exp):
    indices = []
    obs = []
    with Path(exp).open() as stream:
        for line in stream:
            if not line.strip():
                continue
            fields = line.split()
            h = tuple(map(int, fields[:3]))
            if h == (0, 0, 0):
                break
            if len(h) != 3 or len(fields) < 4:
                raise ValueError("Expected h k l I")
            indices.append(h)
            obs.append(float(fields[3]))
    y = np.maximum(obs, 0.0)
    if not y.size or not np.isfinite(obs).all() or not y.sum():
        raise ValueError("Expected finite, nonzero measured intensities")
    frames = []
    current = None
    j = 0
    with Path(flist).open() as stream:
        for line in stream:
            fields = line.split()
            if not fields or line.lstrip().startswith("#"):
                continue
            if "STEP" in line:
                if current is not None and j != len(indices):
                    raise ValueError("Incomplete frame")
                current = np.empty(len(y), complex)
                frames.append(current)
                j = 0
                continue
            if current is None or j >= len(y) or len(fields) < 5:
                raise ValueError(
                    "Expected STEP then h k l A B for every measured index"
                )
            if (
                not j
                and len(frames) == 1
                and tuple(map(int, fields[:3])) == indices[-1]
                and indices[0] != indices[-1]
            ):
                indices.reverse()
                y = y[::-1]
            if tuple(map(int, fields[:3])) != indices[j]:
                raise ValueError(f"Index mismatch in frame {len(frames)}, row {j + 1}")
            current[j] = complex(float(fields[3]), float(fields[4]))
            j += 1
    if (
        len(frames) < 2
        or j != len(y)
        or not all(np.isfinite(row).all() for row in frames)
    ):
        raise ValueError("Expected at least two complete finite frames")
    return np.array(indices), y, np.stack(frames)


def reweight(flist, exp, out, steps=1000, eta=0.01, reg=0.01, log=print, stop=None):
    if steps < 1 or not np.isfinite([eta, reg]).all() or eta <= 0 or reg < 0:
        raise ValueError("Check ensemble parameters")
    h, y, frames = load_frames(flist, exp)
    out = Path(out)
    out.mkdir(parents=True, exist_ok=False)
    (out / "settings.json").write_text(
        json.dumps(
            {
                "flist": str(flist),
                "exp": str(exp),
                "steps": steps,
                "eta": eta,
                "reg": reg,
            },
            indent=2,
        )
    )
    w = np.full(len(frames), 1 / len(frames))
    fo = np.sqrt(y)
    history = []
    stable = 0
    with threadpool_limits(2):
        for i in range(steps + 1):
            if stop and stop.is_set():
                raise InterruptedError()
            f = w @ frames
            modulus = np.maximum(abs(f), 1e-12)
            intensity = modulus**2
            k = (y @ intensity) / (intensity @ intensity)
            if not np.isfinite(k) or k <= 0:
                raise ValueError("No intensity scale")
            diff = np.sqrt(k) * modulus - fo
            r = abs(diff).sum() / fo.sum()
            neff = 1 / (w @ w)
            if (
                history
                and abs(history[-1][1] - r) < 1e-8
                and abs(history[-1][2] - neff) < 1e-3
            ):
                stable += 1
            else:
                stable = 0
            history.append((i, r, neff, k))
            if i % 100 == 0 or i == steps or stable >= 20:
                log(f"Step {i}    R1 {r:.7f}    Neff {neff:.2f}")
            if i == steps or stable >= 20:
                break
            # Preserve the SI update convention including its treatment of scale.
            grad = (
                frames @ (np.sign(diff) * f.conj() / modulus)
            ).real / fo.sum() + reg * (1 + np.log(w))
            w = np.maximum(softmax(np.log(w) - eta * grad), 1e-12)
            w /= w.sum()
    np.savetxt(out / "weights.dat", w)
    np.savetxt(out / "history.txt", history, header="step R1 Neff scale")
    np.savetxt(
        out / "ensemble.txt",
        np.column_stack([h, f.real, f.imag, intensity * k]),
        fmt=["%d"] * 3 + ["%.12g"] * 3,
        header="h k l A B scaled_I",
    )
    return stable >= 20
