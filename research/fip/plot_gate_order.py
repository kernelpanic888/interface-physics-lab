"""Plot reconstructed order dependence in four hardware sessions."""
from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

here=Path(__file__).parent
records=json.loads((here/'gate_order_result.json').read_text())['sessions']
fig,axes=plt.subplots(1,2,figsize=(10,4.3),sharey=True,facecolor='#0a1712')
for ax,gate in zip(axes,('T','sqrtX')):
    ax.set_facecolor('#10251c')
    for i,place in enumerate(('control','target')):
        y=[next(e['rms'] for e in s['entries'] if e['place']==place and e['gate']==gate) for s in records]
        ax.bar(np.arange(4)+(i-.5)*.34,y,.32,color=['#79b9ea','#efa78e'][i],label=['На управляющем','На целевом'][i])
    ax.set_xticks(range(4),['Cairo\n13–14','Perth\n0–1','Perth\n0–5','Perth\n3–5'])
    ax.set_title('Операция '+gate,color='white')
    ax.tick_params(colors='#cadbd2');ax.set_ylim(0,.55)
    for s in ax.spines.values():s.set_color('#47624f')
axes[0].set_ylabel('Прогноз различия двух порядков (RMS)',color='white')
axes[0].legend(fontsize=9)
fig.suptitle('Когда перестановка с CNOT должна изменить результат?',color='white',fontsize=15)
fig.text(.5,.015,'Расчёт по измерениям отдельных операций. Парные последовательности ещё предстоит измерить.',ha='center',color='#d0e3d6')
fig.tight_layout(rect=(0,.06,1,.95));fig.savefig(here/'FIP-31-gate-order.png',dpi=150)
