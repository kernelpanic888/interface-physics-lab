"""Observed eight-block contrasts; each marker represents 37–41 passes."""
from pathlib import Path
import json
import numpy as np
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
runs=list(json.loads((root/"chronological_witness.json").read_text())["runs"].values())
for ru in (True,False):
    plt.style.use("dark_background")
    fig,axes=plt.subplots(1,2,sharey=True,figsize=(9,4),layout="constrained")
    fig.patch.set_facecolor("#091914")
    for j,(ax,r) in enumerate(zip(axes,runs),1):
        ax.set_facecolor("#10241d")
        ax.axhspan(-5,5,color="#284735")
        for i,col,title in [(0,"#81e6a1","После Y" if ru else "After Y"),(1,"#ffbd80","Прямое" if ru else "Direct")]:
            ax.plot(range(1,9),100*np.array(r["blocks"])[:,i],color=col,marker="o",label=title)
        ax.set_title(("Серия " if ru else "Run ")+str(j))
        ax.set_xticks(range(1,9))
        ax.set_xlabel("Временной блок" if ru else "Chronological block")
    axes[0].set_ylabel("Изменение вероятности, п. п." if ru else "Change in probability (pp)")
    axes[0].legend(loc="center right")
    fig.savefig(root/("FIP-54-ru.png" if ru else "FIP-54-en.png"),dpi=140)
    plt.close(fig)
