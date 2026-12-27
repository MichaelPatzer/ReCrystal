"""Rotatable unit-cell preview for the input or last completed model."""

import tkinter as tk
from itertools import product
from tkinter import ttk

import gemmi
import numpy as np
from scipy.spatial import cKDTree


def measurement(x):
    delta = np.diff(x, axis=0)
    lengths = np.linalg.norm(delta, axis=1)
    if len(x) == 2:
        return f"{lengths[0]:.4f} Å"
    return f"{np.degrees(np.arccos(np.clip(-delta[0] @ delta[1] / np.prod(lengths), -1, 1))):.2f}°"


from crystal import read_model


class Viewer:
    def __init__(self, parent):
        row = ttk.Frame(parent)
        row.pack(fill="x")
        self.mode = tk.StringVar(value="Ellipsoids 50%")
        combo = ttk.Combobox(
            row,
            textvariable=self.mode,
            values=("Ellipsoids 50%", "Spheres"),
            width=16,
            state="readonly",
        )
        combo.pack(side="left", padx=5, pady=4)
        combo.bind("<<ComboboxSelected>>", self.draw)
        self.detail = tk.StringVar(value="Select 2 or 3 atoms to measure")
        ttk.Label(row, textvariable=self.detail).pack(side="left", padx=5)
        self.canvas = c = tk.Canvas(parent, bg="#132f43", highlightthickness=0)
        c.pack(fill="both", expand=True)
        self.caption = tk.StringVar()
        tk.Label(parent, bg="#132f43", fg="#85e3cd", textvariable=self.caption).pack()
        self.xyz = None
        c.bind("<Configure>", self.draw)
        c.bind("<ButtonPress-1>", self.press)
        c.bind("<B1-Motion>", self.drag)
        c.bind("<ButtonRelease-1>", self.select)
        c.bind("<MouseWheel>", self.zoom)

    def zoom(self, e):
        if self.xyz is not None:
            self.mag = np.clip(self.mag * 1.12 ** np.sign(e.delta), 0.25, 8)
            self.draw()

    def select(self, e):
        if self.xyz is None or np.linalg.norm(np.array(self.origin) - [e.x, e.y]) > 4:
            return
        d = np.linalg.norm(self.screen - [e.x, e.y], axis=1)
        idx = d.argmin()
        if d[idx] > 16 or len(self.selected) == 3:
            self.selected = []
        if d[idx] <= 16 and idx not in self.selected:
            self.selected.append(idx)
        labels = " · ".join(self.names[i] for i in self.selected)
        if len(self.selected) > 1:
            labels += "   " + measurement(self.xyz[8:][self.selected])
        self.detail.set(labels or "Select 2 or 3 atoms to measure")
        self.draw()

    def press(self, e):
        self.last = (e.x, e.y)
        self.origin = self.last

    def drag(self, e):
        x, y = self.last
        self.az += (e.x - x) / 100
        self.el += (e.y - y) / 100
        self.last = (e.x, e.y)
        self.draw()

    def load(self, path):
        self.az, self.el = 0.4, -0.25
        self.canvas.delete("all")
        self.xyz = None
        try:
            m = read_model(path)
            sites = m.expanded()
        except (ValueError, RuntimeError, OSError) as exc:
            self.caption.set(str(exc)[:65])
            return
        self.caption.set(
            f"{path.name}    •    {m.group.hm}    •    {len(sites)} atoms    •    Drag to rotate"
        )
        self.mag = 1
        self.detail.set("Select 2 or 3 atoms to measure")
        self.selected = []
        self.names = [
            f"{label}({j + 1})" for j in range(len(m.ops)) for label in m.labels
        ]
        rotations = m.a @ m.ops[:, :3, :3] @ m.b
        self.u = np.vstack([r @ m.u @ r.T for r in rotations])
        self.symbols = [s for s, _ in sites]
        corners = np.array(list(product([0, 1], repeat=3))) @ m.a.T
        self.xyz = np.vstack([corners, [r for _, r in sites]]) - corners[-1] / 2
        radii = np.array([gemmi.Element(s).covalent_r for s in self.symbols])
        self.bonds = [
            (i, j)
            for i, j in cKDTree(self.xyz[8:]).query_pairs(4.0)
            if np.linalg.norm(self.xyz[8 + i] - self.xyz[8 + j])
            < 1.2 * (radii[i] + radii[j])
        ]
        self.draw()

    def draw(self, event=None):
        if self.xyz is None:
            return
        c = self.canvas
        c.delete("all")
        w, h = c.winfo_width(), c.winfo_height()
        a, b = np.cos(self.az), np.sin(self.az)
        d, e = np.cos(self.el), np.sin(self.el)
        p = np.array([[a, 0, b], [0, 1, 0], [-b, 0, a]]) @ np.array(
            [[1, 0, 0], [0, d, e], [0, -e, d]]
        )
        transform = p
        p = self.xyz @ transform
        scale = self.mag * 0.44 * min(w, h) / max(np.linalg.norm(p, axis=1))
        p *= scale
        p[:, :2] += [w / 2, h / 2]
        for i in range(8):
            for j in (1, 2, 4):
                if not i & j:
                    c.create_line(*p[i, :2], *p[i + j, :2], fill="#56819a", width=2)
        self.screen = p[8:, :2]
        for i, j in self.bonds:
            c.create_line(*self.screen[i], *self.screen[j], fill="#91a8ba", width=3)
        if len(self.selected) > 1:
            c.create_line(
                *self.screen[self.selected].ravel(),
                fill="#ffc95c",
                width=2,
                dash=(5, 2),
            )
        for i in np.argsort(p[8:, 2]):
            x, y, _ = p[8 + i]
            s = self.symbols[i]
            r = 6 if s == "H" else 10
            color = {
                "H": "#edf6ff",
                "C": "#70869c",
                "N": "#70aeff",
                "O": "#ff777a",
                "S": "#ffce55",
            }.get(s, "#7dddc1")
            border = "#ffc95c" if i in self.selected else "#102433"
            if self.mode.get().startswith("Ellip"):
                frame = transform[:, :2]
                vals, axes = np.linalg.eigh(frame.T @ self.u[i] @ frame)
                phi = np.linspace(0, 2 * np.pi, 49)
                contour = (
                    np.array([np.cos(phi), np.sin(phi)]).T
                    * np.sqrt(2.36597 * np.maximum(vals, 0))
                ) @ axes.T * scale + [x, y]
                c.create_polygon(*contour.ravel(), fill=color, outline=border, width=2)
            else:
                c.create_oval(
                    x - r, y - r, x + r, y + r, fill=color, outline=border, width=2
                )
            c.create_text(x, y, text=s, fill="#0b2333", font=("Segoe UI", 8))
