"""Show the precision of the six ion contrasts, with both frozen forecasts."""
import json
from pathlib import Path
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
rows=json.loads((root/"geometry_disagreement_result.json").read_text())
forecast=json.loads((root/"geometry_disagreement_forecast.json").read_text())
for ru in (True,False):
    plt.style.use("dark_background")
    fig,ax=plt.subplots(figsize=(8,4.2),layout="constrained")
    fig.patch.set_facecolor("#091914")
    ax.set_facecolor("#10241d")
    ax.axvline(0,color="white",ls=":",label="Идеальные повороты" if ru else "Nominal rotations")
    ax.axvline(100*forecast["median"],color="#ffbd80",label="Калибровка трансмона" if ru else "Transmon calibration")
    for i,r in enumerate(rows):
        v=r["observed"]*100
        lo,hi=[x*100 for x in r["interval"]]
        ax.errorbar(v,i,xerr=[[v-lo],[hi-v]],fmt="o",color="#81e6a1",capsize=3)
    ax.set_yticks(range(6),[r["file"][:10].replace("_","-") for r in rows])
    ax.invert_yaxis()
    ax.legend(loc="lower right",fontsize=8)
    ax.set_xlabel("Разница вероятностей, п. п." if ru else "Probability difference (percentage points)")
    ax.set_title("Два прогноза и шесть измерений на ионе" if ru else "Two forecasts and six ion measurements")
    fig.savefig(root/("FIP-45-ru.png" if ru else "FIP-45-en.png"),dpi=140)
    plt.close(fig)
