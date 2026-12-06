"""Visual summary of the external transfer trial."""
from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

here=Path(__file__).parent
d=json.loads((here/'carom_transfer_result.json').read_text())
values=[.5570808143,d['primary']['ratio'],1.]
fig,ax=plt.subplots(figsize=(8,3.8),facecolor='#0a1712')
ax.set_facecolor('#10251c')
bars=ax.barh([2,1,0],values,color=['#79b9ea','#76dfa7','#bbc6bf'],height=.48)
ax.set_yticks([2,1,0],['Прогноз по первому удару','Измерено на доске для каррома','Идеально упругий удар'])
ax.set_xlim(0,1.14);ax.tick_params(colors='#dbe7df')
for bar,v in zip(bars,values):
    ax.text(v+.012,bar.get_y()+.24,f'{v:.3f}'.replace('.',','),va='center',color='white')
ax.set_xlabel('Скорость расхождения / скорость сближения вдоль линии удара',color='white')
ax.set_title('Перенос коэффициента на другую установку',color='white',pad=14)
for spine in ax.spines.values():spine.set_visible(False)
fig.tight_layout()
fig.savefig(here/'FIP-24-carom-transfer.png',dpi=150)
