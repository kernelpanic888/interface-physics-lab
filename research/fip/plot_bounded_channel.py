"""FIP-43 held-out errors and changes in forecast."""
import json
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np

root=Path(__file__).resolve().parent
r=json.loads((root/"bounded_channel.json").read_text())
rows=[v for v in r["rows"] if "errors" in v]
for lang in ["ru","en"]:
    ru=lang=="ru"
    plt.style.use("dark_background")
    fig,(left,right)=plt.subplots(1,2,figsize=(11,4),layout="constrained")
    fig.patch.set_facecolor("#091914")
    for ax in (left,right):
        ax.set_facecolor("#10241d")
        ax.set_xlabel("Задержка калибровки" if ru else "Calibration delay setting")
    x=[v["delay"] for v in rows]
    for j,color,label in [(1,"#ffb982","Линейная" if ru else "Linear"),(0,"#82e8a9","Ограниченная" if ru else "Bounded")]:
        left.scatter(x,[100*np.sqrt(v["errors"][j]) for v in rows],s=13,color=color,label=label)
    left.set_title("42 измеренные последовательности" if ru else "42 measured sequences")
    left.set_ylabel("Ошибка прогноза, п. п. (RMSE)" if ru else "Prediction RMSE (pp)")
    left.legend()
    for j,color,label in [(0,"#82e8a9","До X" if ru else "Before X"),(1,"#ffb982","После X" if ru else "After X")]:
        right.scatter(x,[100*v["contrasts"][j] for v in rows],s=13,color=color,label=label)
    right.axhline(5,color="#82e8a9",ls=":",lw=1)
    right.axhline(25,color="#ffb982",ls=":",lw=1)
    right.set_title("Четыре будущие последовательности" if ru else "Four planned sequences")
    right.set_ylabel("Предсказанная разница, п. п." if ru else "Predicted difference (pp)")
    right.legend(loc="center right")
    fig.savefig(root/f"FIP-43-{lang}.png",dpi=140)
    plt.close(fig)
