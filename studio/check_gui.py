"""Exercise the installed GUI under pythonw without a console."""

import time
from pathlib import Path
from tempfile import TemporaryDirectory

import desktop


def smoke():
    root = desktop.tk.Tk()
    app = desktop.App(root)
    with TemporaryDirectory() as output:
        app.v["out"].set(output)
        app.demo()
        root.update()
        assert app.viewer.xyz is not None
        assert app.v["method"].get() == "hirshfeld"
        app.go.invoke()
        start = time.monotonic()
        while app.running and time.monotonic() - start < 180:
            root.update()
            time.sleep(0.04)
        Path("gui-test.log").write_text(app.log.get("1.0", "end"), encoding="utf-8")
        assert app.status.get() == "Converged"
        assert list(Path(output).glob("*/refined.cif"))
        assert app.viewer.caption.get().startswith("refined.cif")
        assert app.mapview.data is not None
        app.tabs.select(1)
        root.update()
        assert app.mapview.canvas.find_all()
        assert len(app.table.get_children()) >= 2
        data = Path(output) / "Flist.txt"
        exp = Path(output) / "exp.hkl"
        data.write_text("STEP 1\n1 0 0 1 0\n0 1 0 0 3\nSTEP 2\n1 0 0 3 0\n0 1 0 0 1\n")
        exp.write_text("1 0 0 6.25\n0 1 0 2.25\n")
        app.ev["flist"].set(str(data))
        app.ev["exp"].set(str(exp))
        app.options.select(2)
        app.reweight.invoke()
        start = time.monotonic()
        while app.running and time.monotonic() - start < 30:
            root.update()
            time.sleep(0.04)
        Path("gui-test.log").write_text(app.log.get("1.0", "end"), encoding="utf-8")
        assert app.status.get().startswith("Ensemble")
        assert list(Path(output).glob("*/weights.dat"))
        assert app.table.heading("Neff", "text") == "Neff"
        root.destroy()


if __name__ == "__main__":
    smoke()
