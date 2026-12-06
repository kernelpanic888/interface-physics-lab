"""Show the paired changes without implying interpolation between circuits."""
from pathlib import Path
import json
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
r=json.loads((root/"continuous_opposition.json").read_text())["rows"]
for ru in (True,False):
    plt.style.use("dark_background")
    fig,ax=plt.subplots(figsize=(8,4.2),layout="constrained")
    fig.patch.set_facecolor("#091914")
    ax.set_facecolor("#10241d")
    ax.axhspan(-.05,.05,color="#234039")
    ax.axhline(0,color="white",lw=.8)
    for prep,label,col,marker in [("","∅ / XX","#8af0ab","o"),("x","X / XXX","#ffbd80","x"),("y","Y / YYY","#96ceff","+")]:
        group=[v for v in r if v["a"]==prep]
        ax.scatter([len(v["s"]) for v in group],[v["change"] for v in group],s=28,c=col,label=label,marker=marker,alpha=.85)
    ax.set_xscale("log",base=2)
    ax.set_xticks([4,8,16,32,64,128,256],labels=["4","8","16","32","64","128","256"])
    ax.set_ylim(-.057,.057)
    ax.set_xlabel("Импульсов в общей цепочке" if ru else "Pulses in the common sequence")
    ax.set_ylabel("Изменение расстояния" if ru else "Change in fingerprint distance")
    ax.set_title("Насколько разошлись или сблизились два приготовления" if ru else "How much two operational preparations moved apart or closer")
    ax.legend(ncol=3,loc="upper right")
    fig.savefig(root/("FIP-58-ru.png" if ru else "FIP-58-en.png"),dpi=140)
    plt.close(fig)
