"""Show held-out prediction errors and the two nominal endpoint pairs."""
import json
from pathlib import Path
import matplotlib.pyplot as plt

root=Path(__file__).resolve().parent
s=json.loads((root/"geometry_ablation.json").read_text())["summary"]
for ru in (True,False):
    labels=(["Идеальные повороты"," + считывание"," + ослабление"," + подгонка поворотов"] if ru else
            ["Nominal rotations"," + readout fit"," + contraction fit"," + rotation fit"])
    plt.style.use("dark_background")
    fig,ax=plt.subplots(figsize=(8,3.8),layout="constrained")
    fig.patch.set_facecolor("#091914")
    ax.set_facecolor("#10241d")
    vals=[v*100 for v in s["rmse"]]
    bars=ax.barh(labels,vals,color=["#b7bfc7","#7ce3a2","#7ce3a2","#59b9ef"])
    ax.bar_label(bars,fmt="%.2f",padding=5)
    ax.invert_yaxis()
    ax.set_xlim(0,2.9)
    ax.set_xlabel("Среднеквадратичная ошибка, п. п." if ru else "Probability RMSE (percentage points)")
    ax.set_title("Что добавляет калибровка • 42 отложенные последовательности" if ru else "What calibration adds • 42 held-out sequences")
    fig.savefig(root/("FIP-44-ru.png" if ru else "FIP-44-en.png"),dpi=150)
    plt.close(fig)
