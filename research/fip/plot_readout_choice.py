"""Generate bilingual FIP-36 figures from the recorded results."""
from pathlib import Path
import json
import matplotlib.pyplot as plt

root=Path(__file__).resolve().parent
result=json.loads((root/"select_readout.json").read_text())
for lang in ["ru","en"]:
    ru=lang=="ru"
    plt.style.use("dark_background")
    fig,ax=plt.subplots(figsize=(8,4),layout="constrained")
    fig.patch.set_facecolor("#091914")
    ax.set_facecolor("#10241d")
    for x,s in enumerate(["","xxx","y","yyy"]):
        rows=result["rows"]
        ax.scatter([x+.32*(i/(len(rows)-1)-.5) for i in range(len(rows))],
                   [r["observed"][s] for r in rows],s=12,color="#83e9b2",alpha=.7,
                   label=("Измерения" if ru else "Measured") if x==0 else None)
        ax.scatter(x,result["summary"]["forecasts"][s],marker="D",s=60,color="#ffb987",
                   label=("Прогноз" if ru else "Forecast") if x==0 else None)
    ax.axhline(0,color="gray",lw=.8)
    ax.set_xticks(range(4),["Без поворота" if ru else "Bare","XXX","Y","YYY"])
    ax.set_ylabel("Разница вероятностей исхода 0" if ru else "Difference in probability of outcome 0")
    ax.set_title("Как конечный поворот меняет видимость порядка XY и YX" if ru else "How a final rotation reveals the order of X and Y")
    ax.legend(loc="lower left")
    fig.savefig(root/f"FIP-36-{lang}.png",dpi=140)
    plt.close(fig)
