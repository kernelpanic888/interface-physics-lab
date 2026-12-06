"""Simultaneous contrast intervals and frozen within-ion predictions."""
import json
from pathlib import Path
import matplotlib.pyplot as plt

root=Path(__file__).resolve().parent
rows=json.loads((root/"within_ion_result.json").read_text())
for ru in (True,False):
    plt.style.use("dark_background")
    fig,ax=plt.subplots(figsize=(8,4.5),layout="constrained")
    fig.patch.set_facecolor("#091914")
    ax.set_facecolor("#10241d")
    ax.axvline(0,color="white",ls=":",label="Идеальная модель" if ru else "Nominal model")
    for i,r in enumerate(rows):
        v=100*r["observed"]
        lo,hi=[100*x for x in r["interval"]]
        ax.errorbar(v,i+.09,xerr=[[v-lo],[hi-v]],fmt="o",capsize=3,color="#85ecb9",label=("Измерение" if ru else "Measured") if i==0 else None)
        ax.scatter(100*r["forecast"],i-.09,marker="D",s=35,color="#ffba84",label=("Прогноз" if ru else "Forecast") if i==0 else None)
    ax.set_yticks(range(6),[r["file"][:10].replace("_","-") for r in rows])
    ax.invert_yaxis()
    ax.set_title("Калибровка и проверка на одном ионе" if ru else "Within-ion calibration and testing")
    ax.set_xlabel("Разница вероятностей, п. п." if ru else "Probability difference (percentage points)")
    ax.legend(loc="upper right",fontsize=8)
    fig.savefig(root/("FIP-46-ru.png" if ru else "FIP-46-en.png"),dpi=140)
    plt.close(fig)
