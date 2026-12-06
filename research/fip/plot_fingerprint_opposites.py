"""Empirical distance matrices; boxes mark farthest neighbours."""
from pathlib import Path
import json
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
root=Path(__file__).resolve().parent
for ru in (True,False):
    fig,axes=plt.subplots(1,2,figsize=(8,4),layout="constrained")
    for j,(ax,file) in enumerate(zip(axes,["fingerprint_forecast.json","fingerprint_result.json"]),1):
        d=json.loads((root/file).read_text())
        f=np.array(d["reference"])
        dist=np.linalg.norm(f[:,None]-f[None,:],axis=2)
        im=ax.imshow(dist,vmin=0,vmax=1,cmap="viridis")
        for i,k in enumerate(d["opposites"]):
            ax.add_patch(Rectangle((k-.47,i-.47),.94,.94,fc="none",ec="white",lw=2))
        labels=[w.upper() or "∅" for w in d["preps"]]
        ax.set_xticks(range(6),labels,rotation=35)
        ax.set_yticks(range(6),labels)
        ax.set_title(("Серия " if ru else "Run ")+str(j))
    fig.colorbar(im,ax=axes,label="Расстояние по трём считываниям" if ru else "Distance across three readouts")
    fig.suptitle("Самые далёкие пары повторились" if ru else "The farthest pairs recur")
    fig.savefig(root/("FIP-56-ru.png" if ru else "FIP-56-en.png"),dpi=140)
    plt.close(fig)
