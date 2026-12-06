"""Plot the measured signed determinants from the FIP-61 receipt."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parent
result = json.loads((root / "readout_orientation.json").read_text())
rows = result["rows"]
for lang, labels in {
    "ru": ("Ориентация тройки после общей цепочки", "Число операций", "Определитель", "До цепочки"),
    "en": ("Triple orientation after a common sequence", "Number of operations", "Determinant", "Before the sequence"),
}.items():
    with plt.style.context("dark_background"):
        fig, ax = plt.subplots(figsize=(7, 3.5), layout="constrained")
        ax.axhline(0, color="salmon")
        ax.axhline(result["baseline"]["determinant"], color="silver", ls=":", label=labels[3])
        ax.scatter([len(r["suffix"]) for r in rows], [r["determinant"] for r in rows],
                   color="springgreen", alpha=.8)
        ax.set(xscale="log", ylim=(-.01,.14), title=labels[0], xlabel=labels[1], ylabel=labels[2])
        ax.set_xticks([4,8,16,32,64,128,252], labels=["4","8","16","32","64","128","252"])
        ax.grid(alpha=.15)
        ax.legend(loc="lower left")
        fig.savefig(root / f"FIP-61-{lang}.png", dpi=150)
        plt.close(fig)
