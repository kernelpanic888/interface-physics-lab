"""FIP-48: the same visible path under two reversible models."""
from pathlib import Path
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
for ru in (True,False):
    fig,ax=plt.subplots(figsize=(8,3.8),layout="constrained")
    fig.patch.set_facecolor("#091914")
    ax.set_facecolor("#10241d")
    ax.set_xlim(-.45,4.45)
    ax.set_ylim(-.5,2.7)
    ax.set_xticks(range(5),labels=range(5),color="white")
    ax.set_yticks([2,1,0],["Показание" if ru else "Visible reading","Скрытый бит A" if ru else "Hidden bit A","Скрытый бит B" if ru else "Hidden bit B"],color="white")
    ax.set_xlabel("Число нажатий" if ru else "Number of steps",color="white")
    ax.set_title("Одинаковые показания, разные сохранения" if ru else "Same readings, different invariants",color="white")
    for y,vals,color in [(2,[0,1,0,1,0],"#8eeeb7"),(1,[0]*5,"#b5cad5"),(0,[0,0,1,1,0],"#ffbf90")]:
        for x,v in enumerate(vals):
            ax.text(x,y,str(v),ha="center",va="center",color="#071811",fontsize=13,bbox=dict(boxstyle="round,pad=.4",fc=color,ec="none"))
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0)
    fig.savefig(root/("FIP-48-ru.png" if ru else "FIP-48-en.png"),dpi=140)
    plt.close(fig)
