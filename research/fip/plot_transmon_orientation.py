"""Display point estimates and simultaneous interval envelopes across delays."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

root = Path(__file__).parent
rows = json.loads((root/"transmon_orientation.json").read_text())["rows"]
for lang, labels in {
    "ru": ("Ионная четвёрка на трансмоне", "Объёмная", "Почти плоская", "Задержка в архиве", "Определитель"),
    "en": ("Ion-selected quartets on the transmon", "Large volume", "Nearly coplanar", "Archive delay", "Determinant"),
}.items():
    with plt.style.context("dark_background"):
        fig, axes = plt.subplots(1,2,figsize=(8,3.8),sharey=True,layout="constrained")
        fig.suptitle(labels[0])
        for r, ax, title in zip(rows[:2],axes,labels[1:3]):
            t = sorted((x for x in r["targets"] if x["suffix"]=="i"),key=lambda x:x["delay"])
            delays = [x["delay"] for x in t]
            ax.vlines(delays,[x["low"] for x in t],[x["high"] for x in t],color="#75867f")
            ax.scatter(delays,[x["point"] for x in t],s=7,color="springgreen")
            ax.axhline(0,color="salmon",lw=1)
            ax.set(title=title+" · I",xlabel=labels[3])
        axes[0].set_ylabel(labels[4])
        fig.savefig(root/f"FIP-64-{lang}.png",dpi=150)
        plt.close(fig)
