"""Display the five computed sufficient efficiency-ratio boundaries."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

root = Path(__file__).parent
d = json.loads((root/"parity_envelope.json").read_text())
for lang, labels in {
    "ru": ("Насколько может различаться чувствительность детекторов?", "Допустимая доля ошибок распознавания", "Граница отношения чувствительностей", "Отношение по калибровке"),
    "en": ("How unequal can detector efficiencies be?", "Allowed parity misrouting fraction", "Limiting efficiency ratio", "Published efficiency ratio"),
}.items():
    with plt.style.context("dark_background"):
        fig, ax = plt.subplots(figsize=(8,4),layout="constrained")
        ratios = list(d["critical_R"].values())
        bars = ax.bar(range(len(ratios)),ratios,color="#469d7a")
        ax.bar_label(bars,fmt="%.2f",padding=2)
        ax.axhline(d["points"][0]["R"],color="#ffc988",ls="--",label=labels[3])
        ax.set_xticks(range(len(ratios)),[f"{100*float(e):g}%" for e in d["critical_R"]])
        ax.set(title=labels[0],xlabel=labels[1],ylabel=labels[2],ylim=(0,7))
        ax.legend(loc="upper right")
        fig.savefig(root/f"FIP-74-{lang}.png",dpi=145)
        plt.close(fig)
