"""Median absolute changes on the shared circuit menu, in percentage points."""
from pathlib import Path
import json
import numpy as np
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
s=json.loads((root/"ion_between_returns.json").read_text())["summary"]
for ru in (True,False):
    plt.style.use("dark_background")
    fig,ax=plt.subplots(figsize=(8,4.2),layout="constrained")
    fig.patch.set_facecolor("#091914")
    ax.set_facecolor("#10241d")
    x=np.arange(3)
    for offset,key,label,color in [(-.19,"original","16, 32, 64 X","#a9b9c9"),(.19,"primary","Между возвратами" if ru else "Between returns","#7be4ad")]:
        values=[100*s[key]["median_abs"][k] for k in ("y","yyy","")]
        bars=ax.bar(x+offset,values,.35,label=label,color=color)
        ax.bar_label(bars,fmt="%.1f",padding=3)
    ax.set_xticks(x,["Y","YYY","Без поворота" if ru else "No final rotation"])
    ax.set_ylabel("Медиана изменения по модулю, п. п." if ru else "Median absolute change (pp)")
    ax.set_ylim(0,60)
    ax.set_title("Что видно между полными оборотами" if ru else "What becomes visible between full rotations")
    ax.legend(loc="upper left")
    fig.savefig(root/("FIP-51-ru.png" if ru else "FIP-51-en.png"),dpi=140)
    plt.close(fig)
