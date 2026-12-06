"""Measured absolute order contrast across all six ion runs."""
import json
from pathlib import Path
import matplotlib.pyplot as plt

root=Path(__file__).resolve().parent
result=json.loads((root/"ion_readout_transfer.json").read_text())
for lang in ["ru","en"]:
    ru=lang=="ru"
    plt.style.use("dark_background")
    fig,ax=plt.subplots(figsize=(8,4),layout="constrained")
    fig.patch.set_facecolor("#091914")
    ax.set_facecolor("#10241d")
    for field,color,label,marker in [("winner","#7ee7a4","Выбор модели · YXX" if ru else "Model choice · YXX","D"),("uniform","#ffc17f","Среднее по 8 вариантам" if ru else "Mean over 8 options","o"),("bare","#acb9d1","Без поворота" if ru else "Bare","x")]:
        values=[r["observed"][result["winner"]] if field=="winner" else r["uniform"] if field=="uniform" else r["observed"][""] for r in result["rows"]]
        ax.scatter(range(6),values,color=color,marker=marker,label=label,s=55)
    ax.set_xticks(range(6),[r["file"][:10].replace("_","-") for r in result["rows"]],rotation=20)
    ax.set_ylabel("Модуль разницы вероятностей" if ru else "Absolute probability difference")
    ax.set_title("Выбор по сверхпроводящему кубиту, проверка на ионе" if ru else "Selected on a transmon, tested on an ion")
    ax.set_ylim(-.03,.68)
    ax.legend(loc="upper center",ncol=3,fontsize=8)
    fig.savefig(root/f"FIP-37-{lang}.png",dpi=145)
    plt.close(fig)
