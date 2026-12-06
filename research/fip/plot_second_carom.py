"""Plot the measured restitution and its geometry sensitivity."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

here=Path(__file__).parent
d=json.loads((here/'second_carom_result.json').read_text())
fig,ax=plt.subplots(figsize=(9,4),facecolor='#0a1712')
ax.set_facecolor('#10251c')
for i,k in enumerate((.95,1,1.05)):
    rows=[r['ratio'] for r in d['variants'] if r['valid'] and r['scale']==k]
    ax.plot([min(rows),max(rows)],[i,i],lw=6,color='#79b9ea',solid_capstyle='round')
ax.scatter(d['primary']['ratio'],1,s=80,color='#f3e19c',zorder=4,label='Основная оценка')
ax.axvline(.8533805,color='#82e4b7',ls='--',label='Прогноз по лобовому удару')
ax.axvline(1,color='#f3f4ef',ls=':',label='Упругий предел')
ax.set_yticks([0,1,2],['Диаметр −5%','По изображению','Диаметр +5%'])
ax.set_xlim(.83,1.04);ax.set_ylim(-.6,2.6);ax.tick_params(colors='#dbe7df')
ax.set_xlabel('Отношение скоростей вдоль линии удара',color='white')
ax.set_title('Второй удар: насколько результат зависит от геометрии?',color='white',pad=10)
ax.legend(loc='lower center',bbox_to_anchor=(.5,-.51),ncol=3,fontsize=9)
for spine in ax.spines.values():spine.set_visible(False)
fig.tight_layout();fig.savefig(here/'FIP-25-oblique-transfer.png',dpi=150)
