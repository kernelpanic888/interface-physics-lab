"""Confusion matrices for chronological and reversed composition."""
import json
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
root=Path(__file__).resolve().parent
r=json.loads((root/"empirical_composition_result.json").read_text())["rows"]
labels=["∅","X","XXX","Y","YYY","XX"]
for ru in (True,False):
    fig,axes=plt.subplots(1,2,figsize=(8,4),layout="constrained")
    for ax,key,title in zip(axes,["pred","reverse"],["Порядок опыта","Обратный порядок"] if ru else ["Experimental order","Reverse order"]):
        matrix=np.zeros((6,6),int)
        for v in r:
            matrix[v[key],v["measured"]]+=1
        ax.imshow(matrix,cmap="Blues",vmin=0,vmax=25)
        for (i,j),k in np.ndenumerate(matrix):
            if k:
                ax.text(j,i,str(k),ha="center",va="center",color="white" if k>12 else "black")
        ax.set_xticks(range(6),labels,rotation=35)
        ax.set_yticks(range(6),labels)
        ax.set_xlabel("Измеренная метка" if ru else "Measured label")
        ax.set_title(title)
    axes[0].set_ylabel("Прогноз" if ru else "Prediction")
    fig.suptitle("146 цепочек, шесть различимых исходов" if ru else "146 sequences, six distinguishable labels")
    fig.savefig(root/("FIP-57-ru.png" if ru else "FIP-57-en.png"),dpi=140)
    plt.close(fig)
