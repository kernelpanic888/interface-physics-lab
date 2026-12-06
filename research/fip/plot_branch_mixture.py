"""Display the four measured fingerprints per branch in common readout coordinates."""
from itertools import combinations
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from halfturn_design import keys, load

root = Path(__file__).parent
rows = load("halfturn_mix.json")["rows"]
row = min(rows, key=lambda r:r["mixture"]["high"]-r["mixture"]["low"])
assert row["file"].startswith("2014_04_17")
def fingerprint(s):
    counts = np.asarray([[row["counts"][w] for w in line] for line in keys(s)])
    return counts[:,:,0]/counts[:,:,1]

tables = [fingerprint(s) for s in ("","xx","yy")]
tables.append(np.mean(tables,axis=0))
records = [*row["branches"].values(),row["mixture"]]
colors = ["#6df2ad","#ffd27c","#89bfff","#ef9fff"]
for lang, texts in {
    "ru": ("Три операции сохраняют знак. У смеси он меняется.",
           "Ионная запись от 17 апреля 2014 · один цвет обозначает одну и ту же подготовку во всех панелях",
           ["Без поворота","Поворот XX","Поворот YY","Смесь поровну"],
           "Ориентацию вычислили по трём вероятностям для каждой из четырёх подготовок.",
           "Смена знака в оценках: 6 из 6 записей. С учётом погрешности подтверждена в 1 из 6.",
           "Смесь рассчитана по отдельным измерениям. В скобках — совместные 95%-е границы при биномиальной модели."),
    "en": ("Three branches preserve the sign. Their mixture reverses it.",
           "Ion recording · 17 April 2014 · each colour tracks one preparation across all panels",
           ["No rotation","XX rotation","YY rotation","Equal mixture"],
           "Orientation was calculated from three probabilities for each of four preparations.",
           "Estimated reversal in 6 of 6 recordings. Resolved within uncertainty in 1 of 6.",
           "Mixture reconstructed from separate measurements. Brackets give simultaneous 95% bounds under binomial sampling.")
}.items():
    with plt.style.context("dark_background"):
        fig = plt.figure(figsize=(12,5.6),facecolor="#081410")
        fig.text(.04,.91,texts[0],fontsize=21,weight="bold",color="#91efb8")
        fig.text(.04,.84,texts[1],fontsize=11)
        for i,(p,r) in enumerate(zip(tables,records)):
            assert np.isclose(np.linalg.det(p[1:]-p[0]),r["point"])
            ax=fig.add_axes([.03+i*.24,.32,.23,.42],projection="3d",facecolor="#081410")
            ax.set(xlim=(0,1),ylim=(0,1),zlim=(0,1),title=texts[2][i])
            ax.set_box_aspect((1,1,1))
            ax.view_init(elev=18,azim=-53)
            ax.set_axis_off()
            for a,b in combinations(range(4),2):
                ax.plot(*p[[a,b]].T,color="#b2c7bd",lw=1.5)
            ax.scatter(*p.T,c=colors,s=55,depthshade=False)
            x=.145+i*.24
            fig.text(x,.33,f'{r["point"]:+.3f}',ha="center",fontsize=19,weight="bold",color=("#8cebb8" if i<3 else "#ffa598"))
            fig.text(x,.276,f'[{r["low"]:+.3f}, {r["high"]:+.3f}]',ha="center",fontsize=11)
        for y,t in zip((.18,.117,.05),texts[3:]):
            fig.text(.04,y,t,fontsize=11)
        fig.savefig(root/f"FIP-67-branches-{lang}.png",dpi=150)
        plt.close(fig)
