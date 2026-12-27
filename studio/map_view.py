import tkinter as tk
from tkinter import ttk

import gemmi
import numpy as np


class MapView:
    def __init__(self, parent):
        self.data = None
        self.axis = tk.StringVar(value="c")
        self.info = tk.StringVar(
            value="Run a refinement or open a CCP4 difference map."
        )
        ttk.Label(parent, textvariable=self.info).pack(pady=8)
        row = ttk.Frame(parent)
        row.pack(fill="x")
        box = ttk.Combobox(
            row,
            textvariable=self.axis,
            values=("a", "b", "c"),
            state="readonly",
            width=4,
        )
        box.pack(side="left", padx=6)
        box.bind("<<ComboboxSelected>>", self.change)
        self.slider = tk.Scale(
            row, orient="horizontal", from_=0, to=10, command=self.draw
        )
        self.slider.pack(side="left", fill="x", expand=True)
        self.canvas = tk.Canvas(parent, bg="#132f43", highlightthickness=0)
        self.canvas.pack(fill="both", expand=True)
        self.canvas.bind("<Configure>", self.draw)

    def load(self, path):
        self.data = np.array(gemmi.read_ccp4_map(str(path), setup=True).grid, copy=True)
        self.change()

    def change(self, *_):
        if self.data is None:
            return
        n = self.data.shape["abc".index(self.axis.get())]
        self.slider.config(to=n - 1)
        self.slider.set(n // 2)
        self.draw()

    def draw(self, *_):
        if self.data is None:
            return
        axis = "abc".index(self.axis.get())
        z = self.slider.get()
        arr = np.take(self.data, z, axis=axis).T[::-1]
        c = self.canvas
        size = max(1, min(c.winfo_width(), c.winfo_height()) - 20)
        iy, ix = [np.arange(size) * n // size for n in arr.shape]
        field = arr[np.ix_(iy, ix)]
        v = np.clip(field / max(1e-8, 3 * self.data.std()), -1, 1)
        rgb = (
            np.array([19, 47, 67])
            + np.maximum(v, 0)[:, :, None] * [54, 199, 139]
            + np.maximum(-v, 0)[:, :, None] * [234, 61, 44]
        )
        self.photo = tk.PhotoImage(
            data=f"P6 {size} {size} 255\n".encode() + rgb.astype("uint8").tobytes(),
            format="PPM",
        )
        c.delete("all")
        c.create_image(c.winfo_width() / 2, c.winfo_height() / 2, image=self.photo)
        self.info.set(
            f"Fractional {self.axis.get()} = {z / self.data.shape[axis]:.3f}    •    red − / mint +    •    {arr.min():.3f} … {arr.max():.3f} e/Å³"
        )
