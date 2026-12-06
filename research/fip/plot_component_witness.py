"""Simultaneous equivalence decisions for every ion preparation and run."""
import json
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
root=Path(__file__).resolve().parent
r=json.loads((root/"ion_component_witness.json").read_text())["records"]
files=sorted({v["file"] for v in r})
preps=["","x","xxx","xx","y","yyy"]
grid=np.zeros((6,24),int)
for v in r:
    if v["axis"]=="x":
        col=preps.index(v["prep"])*4+[1,2,4,8].index(v["n"])
        grid[files.index(v["file"]),col]={"inside":2,"unresolved":1,"outside":3,None:0}[v.get("family_class")]
colors=["#18201d","#657775","#77efad","#fd9d86"]
for ru in (True,False):
    fig,ax=plt.subplots(figsize=(11,3.8),layout="constrained")
    fig.patch.set_facecolor("#091914")
    ax.imshow(grid,cmap=ListedColormap(colors),vmin=0,vmax=3,aspect="auto",interpolation="nearest")
    ax.set_xticks(np.arange(6)*4+1.5,["∅","X","XXX","XX","Y","YYY"],color="white")
    ax.set_yticks(range(6),[f[:10].replace("_","-") for f in files],color="white")
    for x in range(4,24,4):
        ax.axvline(x-.5,color="#091914",lw=2)
    ax.set_title("Где измеренная разница укладывается в ±5 п. п." if ru else "Where the interval fits within ±5 percentage points",color="white")
    ax.set_xlabel("Приготовление • внутри каждой группы 1, 2, 4, 8 поворотов X" if ru else "Preparation • within each group: 1, 2, 4, 8 X rotations",color="white")
    labels=["Нет пары","Не определено","Весь интервал в допуске"] if ru else ["Missing pair","Unresolved","Entire interval inside"]
    fig.legend(handles=[Patch(color=c,label=t) for c,t in zip(colors,labels)],loc="outside lower center",ncol=3)
    fig.savefig(root/("FIP-49-ru.png" if ru else "FIP-49-en.png"),dpi=140)
    plt.close(fig)
