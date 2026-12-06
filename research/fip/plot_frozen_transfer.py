"""Show all transfer observations against the two frozen reference values."""
import json
from pathlib import Path
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parent
rows = json.loads((root / "frozen_swap_transfer.json").read_text())["rows"]
pairs = sorted({(p["a"], p["b"]) for p in rows})
for lang in ["ru", "en"]:
    ru = lang == "ru"
    plt.style.use("dark_background")
    fig, ax = plt.subplots(figsize=(11, 5), layout="constrained")
    fig.patch.set_facecolor("#091914")
    ax.set_facecolor("#10241d")
    ax.axvspan(-.05,.05,color="#294335")
    for i, pair in enumerate(pairs):
        series = sorted((p for p in rows if (p["a"],p["b"]) == pair), key=lambda p:p["delay"])
        ax.scatter([p["observed"] for p in series], [i+.14*j/(len(series)-1) for j in range(len(series))],
                   s=14,color="#80efad", alpha=.65,label=("Измерения" if ru else "Measurements") if i==0 else None)
        for key, marker, color, label in [("frozen","D","#ffb483","Прогноз" if ru else "Forecast"),("carry","|","white","Первое измерение" if ru else "First measurement")]:
            ax.scatter(series[0][key],i-.11,marker=marker,color=color,s=65,label=label if i==0 else None)
    ax.set_yticks(range(len(pairs)),[a.replace("G","").upper()+" / "+b.replace("G","").upper() for a,b in pairs])
    ax.set_xlim(-.58,.58)
    ax.grid(axis="x",alpha=.14)
    ax.set_xlabel("Разница вероятностей исхода 0" if ru else "Difference in probability of outcome zero")
    ax.set_title("Один прогноз и 38 проверок для каждой пары" if ru else "One forecast and 38 checks for each pair")
    ax.legend(loc="upper center",bbox_to_anchor=(.5,-.17),ncol=3)
    fig.savefig(root/f"FIP-33-{lang}.png",dpi=135)
    plt.close(fig)
