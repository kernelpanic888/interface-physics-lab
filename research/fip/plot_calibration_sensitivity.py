"""Show paired forecasts for each delay calibration."""
import json
from pathlib import Path
import matplotlib.pyplot as plt

root=Path(__file__).resolve().parent
r=json.loads((root/"calibration_sensitivity.json").read_text())
for lang in ["ru","en"]:
    ru=lang=="ru"
    plt.style.use("dark_background")
    fig,ax=plt.subplots(figsize=(9,4.2),layout="constrained")
    fig.patch.set_facecolor("#091914")
    ax.set_facecolor("#10241d")
    for start,color,label in [(0,"#82e8a9","До X" if ru else "Before X"),(2,"#ffb982","После X" if ru else "After X")]:
        y=[100*abs(v[start]-v[start+1]) for v in r["forecast"]]
        ax.scatter(r["delays"],y,color=color,s=20,label=label)
        ax.scatter([500],[y[r["delays"].index(500)]],facecolors="none",edgecolors="white",s=85)
    ax.axhline(5,color="#82e8a9",ls=":",lw=1)
    ax.axhline(25,color="#ffb982",ls=":",lw=1)
    ax.set_title("Как калибровка меняет прогноз" if ru else "How calibration changes the forecast")
    ax.set_xlabel("Задержка в калибровочной серии" if ru else "Calibration delay setting")
    ax.set_ylabel("Предсказанная разница, п. п." if ru else "Predicted difference (percentage points)")
    ax.legend()
    fig.savefig(root/f"FIP-42-{lang}.png",dpi=140)
    plt.close(fig)
