"""ReCrystal Py desktop. The worker is an in-process Python thread."""

import queue
import threading
import tkinter as tk
import traceback
from datetime import datetime
from pathlib import Path
from tkinter import filedialog, messagebox, ttk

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
        root.minsize(860, 555)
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
            ).grid(row=i, column=0, sticky="w", pady=6, padx=(0, 9))
            v = self.v[key] = tk.StringVar(value=value)
            ttk.Entry(form, textvariable=v, width=21).grid(row=i, column=1, sticky="ew")
            if i < 3:
                ttk.Button(
                    form, text="…", width=3, command=lambda k=key: self.pick(k)
                ).grid(row=i, column=2, padx=3)
        ttk.Button(form, text="Load synthetic H₂", command=self.demo).grid(
            row=10, column=0, sticky="ew", pady=10
        )
        ttk.Button(
            form, text="Use embedded HKL", command=lambda: self.v["hkl"].set("")
        ).grid(row=10, column=1, columnspan=2, sticky="ew")
        self.go = ttk.Button(form, text="Start refinement", command=self.start)
        self.go.grid(row=11, column=0, columnspan=2, sticky="ew", pady=3)
        self.cancel = ttk.Button(
            form,
            text="Stop after current stage",
            command=self.stop.set,
            state="disabled",
        )
        self.cancel.grid(row=12, column=0, columnspan=2, sticky="ew")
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
        self.log = tk.Text(
            panel,
            bg="#132f43",
            fg="#eef6fc",
            font=("Consolas", 10),
            height=22,
            width=50,
            wrap="word",
            relief="flat",
            state="disabled",
        )
        self.log.pack(fill="both", expand=True, pady=8)
        self.write(
            "Load synthetic H₂ to try the workflow.\n\nFor measured data use a SHELXL CIF with embedded reflections or select a separate HKLF4 file.\n\nThe defaults are for the demo. Check basis, integration grid and k sampling before research use."
        )
        self.root.after(150, self.poll)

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

            for key in ("cycles", "threads", "level", "kmesh"):
                args[key] = int(args[key])
            args["dmin"] = float(args["dmin"])
            history = run(**args, stop=self.stop, log=self.bus.put)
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
            if isinstance(value, tuple):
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
