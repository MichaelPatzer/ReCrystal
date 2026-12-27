"""ReCrystal Studio desktop. The worker is an in-process Python thread."""

import json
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
        root.title("ReCrystal Studio   •   0.3.0")
        root.configure(bg="#eef2f5")
        root.protocol("WM_DELETE_WINDOW", self.close)
        root.minsize(980, 655)
        header = tk.Frame(root, bg="#132f43", padx=23, pady=16)
        header.pack(fill="x")
        tk.Label(
            header,
            text="ReCrystal Studio",
            font=("Segoe UI", 18, "bold"),
            bg="#132f43",
            fg="white",
        ).pack(side="left")
        tk.Label(
            header,
            text="ASPHERICAL REFINEMENT     /     0.3.0",
            bg="#132f43",
            fg="#85e3cd",
        ).pack(side="right")
        main = tk.Frame(root, bg="#eef2f5", padx=16, pady=14)
        main.pack(fill="both", expand=True)
        options = ttk.Notebook(main)
        options.pack(side="left", fill="y", padx=(0, 12))
        form = tk.Frame(options, bg="white", padx=10, pady=8)
        extra = tk.Frame(options, bg="white", padx=10, pady=8)
        ensemble = tk.Frame(options, bg="white", padx=10, pady=8)
        options.add(form, text=" Refine ")
        options.add(extra, text=" Corrections ")
        options.add(ensemble, text=" Ensemble ")
        self.options = options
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
                    values=("hirshfeld", "hirshfeld-i", "multipole")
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
        self.exti = tk.BooleanVar(value=False)
        self.maps = tk.BooleanVar(value=True)
        self.wavelength = tk.StringVar()
        self.weight = tk.StringVar(value="sigma")
        ttk.Label(extra, text="Intensity weighting").pack(anchor="w", pady=8)
        ttk.Combobox(
            extra,
            state="readonly",
            values=("sigma", "poisson", "unit"),
            textvariable=self.weight,
        ).pack(anchor="w")
        ttk.Checkbutton(extra, text="Refine EXTI", variable=self.exti).pack(
            anchor="w", pady=10
        )
        ttk.Label(extra, text="Measured wavelength (Å)").pack(anchor="w")
        ttk.Entry(extra, textvariable=self.wavelength).pack(anchor="w")
        ttk.Checkbutton(
            extra, text="Calculate difference maps", variable=self.maps
        ).pack(anchor="w", pady=12)
        ttk.Button(extra, text="Open CCP4 map…", command=self.open_map).pack(anchor="w")
        self.ev = {}
        for i, (key, title, default) in enumerate(
            [
                ("flist", "Flist.txt", ""),
                ("exp", "Measured HKL", ""),
                ("steps", "Steps", "1000"),
                ("eta", "Learning rate", "0.01"),
                ("reg", "Entropy λ", "0.01"),
            ]
        ):
            v = self.ev[key] = tk.StringVar(value=default)
            ttk.Label(ensemble, text=title).grid(row=i, column=0, pady=8, sticky="w")
            ttk.Entry(ensemble, textvariable=v, width=19).grid(row=i, column=1)
            if i < 2:
                ttk.Button(
                    ensemble,
                    text="…",
                    width=3,
                    command=lambda v=v: v.set(filedialog.askopenfilename() or v.get()),
                ).grid(row=i, column=2)
        ttk.Label(ensemble, text="Uses the output folder set in Refine.").grid(
            row=5, columnspan=3, pady=10
        )
        self.reweight = ttk.Button(
            ensemble, text="Reweight ensemble", command=lambda: self.start(True)
        )
        self.reweight.grid(row=6, columnspan=3, sticky="ew")
        ttk.Button(ensemble, text="Stop", command=self.stop.set).grid(
            row=7, columnspan=3, sticky="ew", pady=8
        )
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
        from map_view import MapView

        page = ttk.Frame(tabs)
        self.mapview = MapView(page)
        tabs.add(page, text="  Difference density  ")
        results = ttk.Frame(tabs)
        tabs.add(results, text="  Results  ")
        self.summary = tk.StringVar(value="No completed run")
        ttk.Label(results, textvariable=self.summary, wraplength=460).pack(
            anchor="w", padx=10, pady=8
        )
        self.table = ttk.Treeview(results, show="headings", height=10)
        scrollbar = ttk.Scrollbar(results, command=self.table.yview)
        scrollbar.pack(side="right", fill="y")
        self.table.config(yscrollcommand=scrollbar.set)
        self.table.pack(fill="both", expand=True)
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

    def results(self, path, ensemble=False):
        self.table.delete(*self.table.get_children())
        if ensemble:
            columns = ("Step", "R1 (%)", "Neff", "Scale")
            rows = []
            with (path / "history.txt").open() as stream:
                next(stream)
                for line in stream:
                    i, r, n, k = map(float, line.split())
                    last = (int(i), f"{100 * r:.5f}", f"{n:.2f}", f"{k:.5g}")
                    if i % 100 == 0:
                        rows.append(last)
                if rows[-1] != last:
                    rows.append(last)
        else:
            columns = ("Cycle", "R1 (%)", "φ (Å)", "Max Δ (Å)", "EXTI")
            rows = [
                (
                    v["cycle"],
                    f"{100 * v['R1']:.5f}",
                    f"{v['phi_A']:.6f}",
                    f"{v['max_shift_A']:.6f}",
                    "—" if v["EXTI"] is None else f"{v['EXTI']:.5g}",
                )
                for v in json.loads((path / "history.json").read_text())
            ]
        self.summary.set(str(path))
        self.table.config(columns=columns)
        for key in columns:
            self.table.heading(key, text=key)
            self.table.column(key, width=92, anchor="center")
        for row in rows:
            self.table.insert("", "end", values=row)
        self.table.yview_moveto(1)

    def open_map(self):
        path = filedialog.askopenfilename(filetypes=[("CCP4", "*.ccp4 *.map")])
        if path:
            try:
                self.mapview.load(path)
                self.tabs.select(1)
            except (OSError, RuntimeError, ValueError, tk.TclError) as exc:
                messagebox.showerror("Map", str(exc))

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

    def start(self, ensemble=False):
        if self.running:
            return
        args = {k: v.get().strip() for k, v in self.v.items()}
        if ensemble:
            args = dict(
                out=args["out"], **{k: v.get().strip() for k, v in self.ev.items()}
            )
            if not all(Path(args[k]).is_file() for k in ("flist", "exp")):
                messagebox.showerror("Inputs", "Choose Flist and measured reflections.")
                return
        else:
            args.update(
                maps=self.maps.get(),
                weighting=self.weight.get(),
                wavelength=self.wavelength.get() if self.exti.get() else None,
            )
        if not args["out"] or (not ensemble and not Path(args["cif"]).is_file()):
            messagebox.showerror("Inputs", "Select a CIF and output location.")
            return
        self.tabs.select(self.log)
        self.running = True
        self.reweight.configure(state="disabled")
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
            if "flist" in args:
                from ensemble_fit import reweight

                args["steps"] = int(args["steps"])
                for key in ("eta", "reg"):
                    args[key] = float(args[key])
                done = reweight(**args, stop=self.stop, log=self.bus.put)
                self.bus.put(args["out"])
                self.bus.put(("Ensemble converged" if done else "Ensemble step limit",))
                return
            if args["wavelength"] is not None:
                args["wavelength"] = float(args["wavelength"])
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
        try:
            self.consume()
        except (RuntimeError, ValueError, OSError, tk.TclError) as exc:
            self.write(f"Display error: {exc}")
        finally:
            self.root.after(150, self.poll)

    def consume(self):
        while not self.bus.empty():
            value = self.bus.get()
            if isinstance(value, Path) and value.is_dir():
                self.results(value, True)
                self.tabs.select(2)
            elif isinstance(value, Path):
                self.results(value.parent)
                self.viewer.load(value)
                self.tabs.select(0)
                maps = sorted(value.parent.glob("cycle-*/difference.ccp4"))
                self.mapview.canvas.delete("all")
                self.mapview.data = None
                self.mapview.info.set("No map for this run")
                if maps:
                    self.mapview.load(maps[-1])
            elif isinstance(value, tuple):
                self.status.set(value[0])
                self.running = False
                self.go.config(state="normal")
                self.reweight.configure(state="normal")
                self.cancel.config(state="disabled")
            else:
                self.write(value)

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
