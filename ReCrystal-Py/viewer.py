"""Rotatable unit-cell preview for the input or last completed model."""

import tkinter as tk
from itertools import product

import numpy as np

from crystal import read_model


class Viewer:
    def __init__(self, parent):
        self.canvas = c = tk.Canvas(parent, bg="#132f43", highlightthickness=0)
        c.pack(fill="both", expand=True)
        self.caption = tk.StringVar()
        tk.Label(parent, bg="#132f43", fg="#85e3cd", textvariable=self.caption).pack()
        self.xyz = None
        c.bind("<Configure>", self.draw)
        c.bind("<ButtonPress-1>", self.press)
        c.bind("<B1-Motion>", self.drag)

    def press(self, e):
        self.last = (e.x, e.y)

    def drag(self, e):
        x, y = self.last
        self.az += (e.x - x) / 100
        self.el += (e.y - y) / 100
        self.press(e)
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
        self.symbols = [s for s, _ in sites]
        corners = np.array(list(product([0, 1], repeat=3))) @ m.a.T
        self.xyz = np.vstack([corners, [r for _, r in sites]]) - corners[-1] / 2
        self.draw()

    def draw(self, event=None):
        if self.xyz is None:
            return
        c = self.canvas
        c.delete("all")
        w, h = c.winfo_width(), c.winfo_height()
        a, b = np.cos(self.az), np.sin(self.az)
        d, e = np.cos(self.el), np.sin(self.el)
        p = (
            self.xyz
            @ np.array([[a, 0, b], [0, 1, 0], [-b, 0, a]])
            @ np.array([[1, 0, 0], [0, d, e], [0, -e, d]])
        )
        p *= 0.44 * min(w, h) / max(np.linalg.norm(p, axis=1))
        p[:, :2] += [w / 2, h / 2]
        for i in range(8):
            for j in (1, 2, 4):
                if not i & j:
                    c.create_line(*p[i, :2], *p[i + j, :2], fill="#56819a", width=2)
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
            c.create_oval(x - r, y - r, x + r, y + r, fill=color, outline="#102433")
            c.create_text(x, y, text=s, fill="#0b2333", font=("Segoe UI", 8))
