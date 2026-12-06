"""FIP-40. Point estimates and conservative per-run intervals."""
import json
from pathlib import Path
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
rows=json.loads((root/"geometry_readout_result.json").read_text())
for lang in ("ru","en"):
    ru=lang=="ru"
    plt.style.use("dark_background")
    fig,ax=plt.subplots(figsize=(9,4.6),layout="constrained")
    fig.patch.set_facecolor("#091914")
    ax.set_facecolor("#10241d")
    ax.axhspan(-.05,.05,color="#294335")
    for key,offset,color,label in [("low",-.1,"#86eba8","X"),("high",.1,"#ffbe82","YXX")]:
        for i,r in enumerate(rows):
            p=r[key]["difference"]
            lo,hi=r[key]["ci"]
            ax.errorbar(i+offset,p,yerr=[[p-lo],[hi-p]],fmt="o",capsize=3,color=color,label=label if i==0 else None)
    ax.legend(title="Конечные повороты" if ru else "Final rotations",ncol=2)
    ax.set_title("Одинаковое приготовление, два способа считывания" if ru else "Same preparation, two readout settings")
    ax.set_xticks(range(len(rows)),[r['file'][:10].replace('_','-') for r in rows],rotation=15)
    ax.set_ylabel("Разница вероятностей исхода plus" if ru else "Difference in probability of outcome plus")
    fig.savefig(root/f"FIP-40-{lang}.png",dpi=140)
    plt.close(fig)
