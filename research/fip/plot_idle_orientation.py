"""Comparison of simultaneous intervals for the two calibrated quartets."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

root = Path(__file__).parent
groups = json.loads((root/"idle_orientation_result.json").read_text())["groups"]
for lang, texts in {
    "ru": ("Ориентация четырёх состояний", "Объёмная четвёрка", "Почти плоская", "Цепочки в порядке длины", "Определитель"),
    "en": ("Orientation of four preparations", "Largest calibration volume", "Nearly coplanar", "Sequences ordered by length", "Determinant"),
}.items():
    with plt.style.context("dark_background"):
        fig, axes = plt.subplots(1,2,figsize=(9,3.8),sharey=True,layout="constrained")
        fig.suptitle(texts[0])
        for ax, g, title in zip(axes,groups,texts[1:3]):
            rows = g["endpoints"]
            x = range(1,len(rows)+1)
            ax.vlines(x,[r["low"] for r in rows],[r["high"] for r in rows],color="#719187",lw=1)
            ax.scatter(x,[r["point"] for r in rows],s=7,color="springgreen")
            ax.axhline(0,color="salmon",lw=1)
            ax.set(title=title,xlabel=texts[3])
        axes[0].set_ylabel(texts[4])
        fig.savefig(root/f"FIP-63-{lang}.png",dpi=160)
        plt.close(fig)
