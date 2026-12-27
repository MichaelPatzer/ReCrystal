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
        root.destroy()


if __name__ == "__main__":
    smoke()
