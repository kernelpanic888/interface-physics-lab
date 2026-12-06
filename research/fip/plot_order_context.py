"""Plot the two protocol-selected contrasts and the predictions."""
import json
from pathlib import Path
import matplotlib.pyplot as plt

root=Path(__file__).resolve().parent
data=json.loads((root/"order_context.json").read_text())
for lang in ["ru","en"]:
    ru=lang=="ru"
    plt.style.use("dark_background")
    fig,ax=plt.subplots(figsize=(9,4),layout="constrained")
    fig.patch.set_facecolor("#091914")
    ax.set_facecolor("#10241d")
    for key,color,label in [("empty","#85ecb9","XY − YX"),("witness","#ffba84","XYX − YXX")]:
        ref=data["summary"][key]
        row=next(c for c in data["contexts"] if c["first"]==ref["first"] and c["second"]==ref["second"])
        ax.axhline(row["ideal"],color=color,ls="--",lw=1)
        ax.scatter(data["delays"],row["observed"],s=16,color=color,label=label)
    ax.legend(loc="center right")
    ax.set_title("Один общий поворот делает порядок видимым" if ru else "One shared final rotation reveals gate order")
    ax.set_xlabel("Задержка по меткам архива" if ru else "Archive delay setting")
    ax.set_ylabel("Разница вероятностей исхода 0" if ru else "Difference in probability of outcome 0")
    fig.savefig(root/f"FIP-35-{lang}.png",dpi=140)
    plt.close(fig)
