"""ReCrystal Py desktop. The worker is an in-process Python thread."""

import os
import queue
import sys
import threading
import tkinter as tk
import traceback
from datetime import datetime
from pathlib import Path
from tkinter import filedialog, messagebox, ttk

# Windows pythonw has no console. PySCF expects writable streams.
if sys.stdout is None:
    sys.stdout = open(os.devnull, "w")  # noqa: SIM115 - process lifetime stream
if sys.stderr is None:
    sys.stderr = open(os.devnull, "w")  # noqa: SIM115 - process lifetime stream

ROOT = Path(__file__).resolve().parent


class App:
    def __init__(self, root):
        self.root = root
        self.bus = queue.Queue()
        self.stop = threading.Event()
        self.running = False
        root.title("ReCrystal Py   •   Experimental")
        root.configure(bg="#eef2f5")
        root.protocol("WM_DELETE_WINDOW", self.close)
        root.minsize(920, 625)
        header = tk.Frame(root, bg="#132f43", padx=23, pady=16)
        header.pack(fill="x")
        tk.Label(
            header,
            text="ReCrystal Py",
            font=("Segoe UI", 18, "bold"),
            bg="#132f43",
            fg="white",
        ).pack(side="left")
        tk.Label(
            header, text="PERIODIC DFT    /    EXPERIMENTAL", bg="#132f43", fg="#85e3cd"
        ).pack(side="right")
        main = tk.Frame(root, bg="#eef2f5", padx=16, pady=14)
        main.pack(fill="both", expand=True)
        form = tk.Frame(main, bg="white", padx=14, pady=12)
        form.pack(side="left", fill="y", padx=(0, 12))
        self.v = {}
        fields = [
            ("cif", "Structure • CIF", ""),
            ("hkl", "HKLF4 or embedded", ""),
            ("out", "Output folder", str(Path.home() / "ReCrystal-runs")),
            ("method", "Density model", "hirshfeld"),
            ("grid", "Hirshfeld grid", "2"),
            ("basis", "Basis", "sto-3g"),
            ("xc", "Functional", "pbe"),
            ("kmesh", "k points per axis", "1"),
            ("level", "DFT grid level", "0"),
            ("dmin", "Theory d min (Å)", "0.8"),
            ("cycles", "Outer cycles", "8"),
            ("threads", "CPU threads", "2"),
        ]
        for i, (key, title, value) in enumerate(fields):
            tk.Label(
                form, text=title, bg="white", fg="#163348", font=("Segoe UI", 10)
            ).grid(row=i, column=0, sticky="w", pady=4, padx=(0, 9))
            v = self.v[key] = tk.StringVar(value=value)
            if key in ("method", "grid"):
                ttk.Combobox(
                    form,
                    textvariable=v,
                    state="readonly",
                    values=("hirshfeld", "multipole")
                    if key == "method"
                    else ("1", "2", "3", "4", "5"),
                    width=19,
                ).grid(row=i, column=1, sticky="ew")
                continue
            ttk.Entry(form, textvariable=v, width=21).grid(row=i, column=1, sticky="ew")
            if i < 3:
                ttk.Button(
                    form, text="…", width=3, command=lambda k=key: self.pick(k)
                ).grid(row=i, column=2, padx=3)
        ttk.Button(form, text="Load synthetic H₂", command=self.demo).grid(
            row=12, column=0, sticky="ew", pady=10
        )
        ttk.Button(
            form, text="Use embedded HKL", command=lambda: self.v["hkl"].set("")
        ).grid(row=12, column=1, columnspan=2, sticky="ew")
        self.go = ttk.Button(form, text="Start refinement", command=self.start)
        self.go.grid(row=13, column=0, columnspan=2, sticky="ew", pady=3)
        self.cancel = ttk.Button(
            form,
            text="Stop after current stage",
            command=self.stop.set,
            state="disabled",
        )
        self.cancel.grid(row=14, column=0, columnspan=2, sticky="ew")
        panel = tk.Frame(main, bg="#132f43", padx=14, pady=12)
        panel.pack(fill="both", expand=True)
        self.status = tk.StringVar(value="Ready")
        tk.Label(
            panel,
            textvariable=self.status,
            bg="#132f43",
            fg="#85e3cd",
            font=("Segoe UI", 12, "bold"),
        ).pack(anchor="w")
        from viewer import Viewer

        tabs = ttk.Notebook(panel)
        tabs.pack(fill="both", expand=True, pady=8)
        display = tk.Frame(tabs, bg="#132f43")
        self.viewer = Viewer(display)
        tabs.add(display, text="  Structure  ")
        self.log = tk.Text(
            tabs,
            bg="#132f43",
            fg="#eef6fc",
            font=("Consolas", 10),
            height=22,
            width=50,
            wrap="word",
            relief="flat",
            state="disabled",
        )
        tabs.add(self.log, text="  Calculation log  ")
        self.tabs = tabs
        tabs.select(self.log)
        self.v["cif"].trace_add("write", self.preview)
        self.v["method"].trace_add("write", self.density_changed)
        self.write(
            "Load synthetic H₂ to try the workflow.\n\nFor measured data use a SHELXL CIF with embedded reflections or select a separate HKLF4 file.\n\nThe defaults are for the demo. Check basis, integration grid and k sampling before research use."
        )
        self.root.after(150, self.poll)

    def density_changed(self, *args):
        self.write("Density model  •  " + self.v["method"].get())

    def preview(self, *args):
        self.root.after_idle(self.load_preview)

    def load_preview(self):
        path = Path(self.v["cif"].get())
        if path.is_file():
            self.viewer.load(path)
            self.tabs.select(0)

    def write(self, line):
        self.log.config(state="normal")
        self.log.insert("end", line + "\n")
        self.log.see("end")
        self.log.config(state="disabled")

    def pick(self, key):
        path = (
            filedialog.askdirectory() if key == "out" else filedialog.askopenfilename()
        )
        if path:
            self.v[key].set(path)
            if key == "cif":
                self.v["hkl"].set("")

    def demo(self):
        for k, v in {
            "cif": ROOT / "demo.cif",
            "hkl": ROOT / "demo.hkl",
            "grid": "2",
            "basis": "sto-3g",
            "xc": "pbe",
            "kmesh": 1,
            "level": 0,
            "cycles": 8,
            "dmin": 0.8,
            "threads": 2,
        }.items():
            self.v[k].set(str(v))

    def start(self):
        if self.running:
            return
        args = {k: v.get().strip() for k, v in self.v.items()}
        if not args["out"] or not Path(args["cif"]).is_file():
            messagebox.showerror("Inputs", "Select a CIF and output location.")
            return
        self.tabs.select(self.log)
        self.running = True
        self.go.configure(state="disabled")
        self.cancel.configure(state="normal")
        self.stop.clear()
        self.status.set("Calculating")
        args["out"] = Path(args["out"]) / datetime.now().strftime(
            "run-%Y%m%d-%H%M%S-%f"
        )
        self.write("\n" + str(args["out"]))
        threading.Thread(target=self.worker, args=(args,)).start()

    def worker(self, args):
        try:
            from workflow import run

            for key in ("grid", "cycles", "threads", "level", "kmesh"):
                args[key] = int(args[key])
            args["dmin"] = float(args["dmin"])
            history = run(**args, stop=self.stop, log=self.bus.put)
            self.bus.put(
                args["out"]
                / ("refined.cif" if history[-1]["converged"] else "unconverged.cif")
            )
            result = "Converged" if history[-1]["converged"] else "Cycle limit"
        except InterruptedError:
            result = "Stopped"
        except Exception:  # noqa: BLE001 - send worker errors to the GUI
            self.bus.put(traceback.format_exc())
            result = "Failed"
        self.bus.put((result,))

    def poll(self):
        while not self.bus.empty():
            value = self.bus.get()
            if isinstance(value, Path):
                self.viewer.load(value)
            elif isinstance(value, tuple):
                self.status.set(value[0])
                self.running = False
                self.go.config(state="normal")
                self.cancel.config(state="disabled")
            else:
                self.write(value)
        self.root.after(150, self.poll)

    def close(self):
        if self.running:
            self.stop.set()
            self.status.set("Stopping after current stage")
        else:
            self.root.destroy()


if __name__ == "__main__":
    window = tk.Tk()
    App(window)
    window.mainloop()
