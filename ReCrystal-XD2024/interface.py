"""Desktop controls for ReCrystal. All file writing stays in the driver."""

import tkinter as tk
from datetime import datetime
from pathlib import Path
from tkinter import filedialog, messagebox, ttk

import run


def show(paths):
    try:
        root = tk.Tk()
    except tk.TclError as exc:
        raise ValueError("No desktop display. Use run.py --help for the CLI.") from exc
    App(root, paths)
    root.mainloop()


class App:
    def __init__(self, root, paths):
        self.root = root
        self.process = None
        root.title("ReCrystal  •  XD2024")
        root.protocol("WM_DELETE_WINDOW", self.close)
        root.minsize(720, 580)
        bar = tk.Frame(root, bg="#16364b", padx=22, pady=14)
        bar.pack(fill="x")
        tk.Label(
            bar,
            text="ReCrystal",
            font=("TkDefaultFont", 18, "bold"),
            fg="white",
            bg="#16364b",
        ).pack(side="left")
        tk.Label(
            bar, text="XD2024   /   CRYSTAL   /   SHELXL", fg="#bce9e0", bg="#16364b"
        ).pack(side="right")
        body = ttk.Frame(root, padding=16)
        body.pack(fill="both", expand=True)
        self.tabs = ttk.Notebook(body)
        self.tabs.pack(fill="both", expand=True)
        self.inputs, self.programs, self.output = [
            ttk.Frame(self.tabs, padding=14) for _ in range(3)
        ]
        for tab, label in zip(
            (self.inputs, self.programs, self.output),
            ("Refinement", "Program paths", "Run log"),
        ):
            self.tabs.add(tab, text=label)
            tab.columnconfigure(1, weight=1)
        self.cif = tk.StringVar()
        self.destination = tk.StringVar(value=str(Path.cwd()))
        self.info = tk.StringVar(
            value="Select a SHELXL CIF with embedded RES and HKL data."
        )
        self.exti = tk.BooleanVar(value=True)
        self.values = {k: tk.StringVar(value=v) for k, v in run.DEFAULTS.items()}
        self.paths = {k: tk.StringVar(value=v) for k, v in paths.items()}
        self.field(self.inputs, 0, "CIF file", self.cif, self.browse)
        ttk.Label(self.inputs, textvariable=self.info, foreground="#11695c").grid(
            row=1, column=1, sticky="w"
        )
        self.field(
            self.inputs,
            2,
            "Save runs under",
            self.destination,
            lambda: self.choose(self.destination, True),
        )
        for i, (key, label) in enumerate(run.FIELDS.items(), 3):
            options = {
                "basis": ["def2-TZVP", "def2-SVP", "POB-TZVP", "POB-DZVP"],
                "functional": ["PBE", "B3LYP-D3", "BLYP", "CAM-B3LYP"],
            }.get(key)
            self.field(self.inputs, i, label, self.values[key], options=options)
        ttk.Checkbutton(
            self.inputs,
            text="EXTI   •   Refine extinction against experimental data",
            variable=self.exti,
        ).grid(row=9, column=1, columnspan=2, sticky="w", pady=8)
        ttk.Button(
            self.inputs,
            text="Load serine example",
            command=lambda: self.set_cif(run.SAMPLE),
        ).grid(row=10, column=0, sticky="w")
        ttk.Button(self.inputs, text="Load input.txt", command=self.load_input).grid(
            row=10, column=1, sticky="w"
        )
        for i, (key, var) in enumerate(self.paths.items()):
            self.field(
                self.programs,
                i,
                key,
                var,
                lambda v=var, k=key: self.choose(v, k == "XD_DATADIR"),
            )
        ttk.Label(
            self.programs,
            text="Use absolute paths or names on PATH. XD_DATADIR is optional.",
        ).grid(row=8, column=0, columnspan=3, pady=10)
        ttk.Button(self.programs, text="Check paths", command=self.check).grid(
            row=9, column=0
        )
        ttk.Button(self.programs, text="Save on this computer", command=self.save).grid(
            row=9, column=1, sticky="w"
        )
        self.log = tk.Text(
            self.output,
            width=76,
            height=19,
            wrap="word",
            state="disabled",
            bg="#102839",
            fg="#dcf4f3",
            padx=10,
            pady=10,
        )
        scroll = ttk.Scrollbar(self.output, command=self.log.yview)
        self.log.configure(yscrollcommand=scroll.set)
        scroll.pack(side="right", fill="y")
        self.log.pack(fill="both", expand=True)
        self.message = tk.StringVar(
            value="Preview creates CRYSTAL inputs without starting any calculation."
        )
        ttk.Label(body, textvariable=self.message, wraplength=665).pack(
            anchor="w", pady=10
        )
        actions = ttk.Frame(body)
        actions.pack(fill="x")
        self.buttons = []
        for label, preview in (("Preview inputs", True), ("Start refinement", False)):
            button = ttk.Button(
                actions, text=label, command=lambda p=preview: self.launch(p)
            )
            button.pack(side="left", padx=3)
            self.buttons.append(button)

    def field(self, tab, i, label, var, action=None, options=None):
        ttk.Label(tab, text=label).grid(
            row=i, column=0, sticky="w", padx=(0, 12), pady=6
        )
        widget = (
            ttk.Combobox(tab, values=options, textvariable=var)
            if options
            else ttk.Entry(tab, textvariable=var)
        )
        widget.grid(row=i, column=1, sticky="ew", pady=5)
        if action:
            ttk.Button(tab, text="Browse…", command=action).grid(
                row=i, column=2, padx=(8, 0)
            )

    def choose(self, var, directory):
        path = filedialog.askdirectory() if directory else filedialog.askopenfilename()
        if path:
            var.set(path)

    def browse(self):
        path = filedialog.askopenfilename(
            filetypes=[("CIF", "*.cif"), ("All files", "*")]
        )
        if path:
            self.set_cif(Path(path))

    def set_cif(self, path):
        self.cif.set(str(path))
        try:
            self.info.set(run.inspect_cif(path))
        except (ValueError, OSError) as exc:
            self.info.set(str(exc)[:65])

    def load_input(self):
        path = filedialog.askopenfilename()
        if path:
            try:
                lines = Path(path).read_text().splitlines()
                if len(lines) != 7:
                    raise ValueError("Expected seven input lines.")
                self.set_cif(Path(path).parent / lines[0])
                for key, value in zip(run.FIELDS, lines[1:]):
                    self.values[key].set(value)
            except (ValueError, OSError) as exc:
                messagebox.showerror("Input file", str(exc))

    def settings(self):
        return {key: v.get() for key, v in self.paths.items()}

    def check(self):
        try:
            run.resolve(self.settings())
            self.message.set(
                "All program paths found. Versions and licenses are not checked."
            )
        except ValueError as exc:
            self.message.set(str(exc))

    def save(self):
        try:
            run.save_paths(self.settings(), run.LOCAL)
            self.message.set(f"Saved {run.LOCAL}")
        except OSError as exc:
            messagebox.showerror("Save settings", str(exc))

    def launch(self, preview):
        try:
            cif = Path(self.cif.get()).expanduser()
            values = {k: v.get() for k, v in self.values.items()}
            if preview and not values["queue"].strip():
                values["queue"] = "preview"
            folder = Path(self.destination.get()).expanduser().resolve() / (
                cif.stem + datetime.now().strftime("-%Y%m%d-%H%M%S-%f")
            )
            self.process = run.start(
                cif,
                folder,
                values,
                self.settings(),
                "on" if self.exti.get() else "off",
                preview,
            )
        except (ValueError, OSError) as exc:
            messagebox.showerror("Cannot start", str(exc))
            return
        self.tabs.select(self.output)
        for button in self.buttons:
            button.configure(state="disabled")
        self.message.set(f"Running in {folder}")
        self.poll(folder, preview)

    def poll(self, folder, preview):
        code = self.process.poll()
        with (folder / "run.log").open("rb") as f:
            f.seek(max(0, f.seek(0, 2) - 18000))
            text = f.read().decode(errors="replace")
        self.log.configure(state="normal")
        self.log.delete("1.0", "end")
        self.log.insert("end", text)
        self.log.see("end")
        self.log.configure(state="disabled")
        if code is None:
            self.root.after(500, self.poll, folder, preview)
        else:
            self.message.set(f"{run.status(code, preview)}   •   {folder}")
            for button in self.buttons:
                button.configure(state="normal")

    def close(self):
        if (
            self.process
            and self.process.poll() is None
            and not messagebox.askyesno(
                "Run active", "Closing the window leaves the job running. Close anyway?"
            )
        ):
            return
        self.root.destroy()
