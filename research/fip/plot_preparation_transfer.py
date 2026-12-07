"""Descriptive out-of-anchor errors on each validation date."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

root=Path(__file__).parent
scores=json.loads((root/"affine_preparation_score.json").read_text())["by_file"]
for lang,labels in {
    "ru":("Прогноз для двух дополнительных подготовок","Калибровка по первой записи","Среднее четырёх опор","Среднеквадратичная ошибка, п.п."),
    "en":("Forecast for two additional preparations","First-recording calibration","Four-anchor average","Root mean squared error (percentage points)")
}.items():
    with plt.style.context("dark_background"):
        fig,ax=plt.subplots(figsize=(8,4),layout="constrained")
        x=np.arange(len(scores))
        for m,shift,color,label in zip(("forecast","uniform"),(-.18,.18),("#79eab3","#aab9cc"),labels[1:3]):
            ax.bar(x+shift,[100*d["rmse"][m] for d in scores.values()],.36,color=color,label=label)
        ax.set_xticks(x,[f[:10].replace("_","-") for f in scores])
        ax.set(title=labels[0],ylabel=labels[3],ylim=(0,45))
        ax.legend(ncols=2,fontsize=9)
        fig.savefig(root/f"FIP-76-{lang}.png",dpi=150)
        plt.close(fig)
