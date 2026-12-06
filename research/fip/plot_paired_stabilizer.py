"""Show per-cell paired trajectories across repeat counts."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

here=Path(__file__).parent
records=json.loads((here/'paired_stabilizer_result.json').read_text())['results']
fig,axes=plt.subplots(1,2,figsize=(10,4.6),sharey=True,facecolor='#0a1712')
for ax,group,label in zip(axes,(records[:3],records[3:]),('RZX · 8 показаний','RZZ · 16 показаний')):
    ax.set_facecolor('#10251c')
    ax.axhspan(-.05,.05,color='#204a35');ax.axhline(0,color='#9fcdb2',lw=.8)
    for cells in zip(*(r['entries'] for r in group)):
        if cells[0]['control']:continue
        assert len({(e['prep'],e['row']) for e in cells})==1
        values=[cells[0]['baseline']]+[e['post'] for e in cells]
        ax.plot([0,1,3,5],values,'o-',markersize=3,linewidth=1.2,alpha=.78,
                color='#8ce1be' if abs(values[0])<=.05 else '#f7a887')
    ax.set_xticks([0,1,3,5]);ax.set_xlabel('Число операций',color='white')
    ax.set_title(label,color='white');ax.tick_params(colors='#cadbd2')
    for s in ax.spines.values():s.set_color('#47624f')
axes[0].set_ylabel('Среднее поперечное показание',color='white')
fig.suptitle('Нулевой шаг — измеренный контроль на тех же приготовлениях',color='white',fontsize=15)
fig.text(.5,.015,'Полоса: допуск ±0,05. Оранжевым выделены показания, которые вышли за допуск уже в контроле.',ha='center',color='#d0e3d6')
fig.tight_layout(rect=(0,.06,1,.95));fig.savefig(here/'FIP-30-paired-reference.png',dpi=150)
