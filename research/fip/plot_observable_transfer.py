"""Show signed changes and simultaneous equivalence decisions for FIP-50."""
from pathlib import Path
import json
import matplotlib.pyplot as plt
import numpy as np
root=Path(__file__).resolve().parent
r=json.loads((root/"ion_observable_transfer.json").read_text())["rows"]
files=sorted({v["file"] for v in r})
arr=np.full((5,9),np.nan)
for v in r:
    if "delta" in v:
        arr[files.index(v["file"]),3*["xx","xxx","yyy"].index(v["prep"])+[16,32,64].index(v["n"])]=100*v["delta"]
for ru in (True,False):
    fig,ax=plt.subplots(figsize=(9,4),layout="constrained")
    m=ax.imshow(arr,cmap="RdBu",vmin=-30,vmax=30,aspect="auto")
    for v in r:
        if v.get("status")=="inside":
            x=3*["xx","xxx","yyy"].index(v["prep"])+[16,32,64].index(v["n"])
            ax.scatter(x,files.index(v["file"]),marker="o",s=160,facecolor="none",edgecolor="#111111",linewidth=2)
    for x in (2.5,5.5):
        ax.axvline(x,color="black",lw=1)
    ax.set_xticks(range(9),[str(n) for n in (16,32,64)]*3)
    ax.set_yticks(range(5),[f[:10].replace("_","-") for f in files])
    ax.set_xlabel("Число X • приготовления слева направо: XX, XXX, YYY" if ru else "X repetitions • preparations from left: XX, XXX, YYY")
    ax.set_title("Круг: весь интервал в пределах ±5 п. п." if ru else "Circle: entire interval inside ±5 pp")
    fig.colorbar(m,ax=ax,label="Изменение, п. п." if ru else "Change (pp)")
    fig.savefig(root/("FIP-50-ru.png" if ru else "FIP-50-en.png"),dpi=140)
    plt.close(fig)
