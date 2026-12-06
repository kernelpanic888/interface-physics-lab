"""Joint transverse expectation values on nominal +X input."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

here=Path(__file__).parent
rows=json.loads((here/'transverse_result.json').read_text())['runs']
fig,ax=plt.subplots(figsize=(7,5.2),facecolor='#0a1712')
ax.set_facecolor('#10251c')
ax.add_patch(Rectangle((-.05,-.05),.10,.10,facecolor='#1c4933',edgecolor='#81dba4'))
for passed,color in [(False,'#f49b89'),(True,'#86e0ac')]:
    subset=[r['residuals'] for r in rows if r['both']==passed]
    ax.scatter([r[0] for r in subset],[r[1] for r in subset],s=22,color=color,alpha=.72)
ax.plot(0,0,'+',color='white',markersize=13)
ax.set(xlim=(-.155,.07),ylim=(-.155,.07),aspect='equal',xlabel='Среднее показание Y',ylabel='Среднее показание Z')
ax.tick_params(colors='#cadbd2');ax.xaxis.label.set_color('white');ax.yaxis.label.set_color('white')
ax.set_title('Одна точка — один запуск IBM Brisbane',color='white')
for spine in ax.spines.values():spine.set_color('#4a6958')
fig.text(.5,.015,'Крест — прогноз симметрии. В квадрате допуска оказались 21 из 88 запусков.',ha='center',color='#d5e5dc')
fig.tight_layout(rect=(0,.06,1,1));fig.savefig(here/'FIP-29-transverse.png',dpi=150)
