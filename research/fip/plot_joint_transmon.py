"""Per-setting measurements and simultaneous intervals for the means."""
from pathlib import Path
import json
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
r=json.loads((root/"joint_transmon_witness.json").read_text())
for ru in (True,False):
    plt.style.use("dark_background")
    fig,ax=plt.subplots(figsize=(8,3.8),layout="constrained")
    fig.patch.set_facecolor("#091914")
    ax.set_facecolor("#10241d")
    ax.axvspan(-5,5,color="#294335")
    for pos,(key,color) in enumerate([("direct","#ffbd80"),("final_y","#81e6a1")]):
        rec=r["records"][key]
        ax.scatter([100*v for v in rec["changes"]],[pos+.08+i*.004 for i in range(len(r["delays"]))],s=11,alpha=.7,color=color)
        m=100*rec["mean"]
        a,b=[100*v for v in rec["interval"]]
        ax.errorbar(m,pos-.08,xerr=[[m-a],[b-m]],color="white",fmt="D",capsize=4)
    ax.set_yticks([0,1],["Прямое","После Y"] if ru else ["Direct","After Y"])
    ax.set_ylim(-.35,1.52)
    ax.set_xlim(-102,12)
    ax.set_xlabel("Изменение вероятности исхода 0, п. п." if ru else "Change in probability of outcome zero (pp)")
    ax.set_title("Один полуповорот, два считывания" if ru else "One half turn, two readouts")
    fig.savefig(root/("FIP-52-ru.png" if ru else "FIP-52-en.png"),dpi=140)
    plt.close(fig)
