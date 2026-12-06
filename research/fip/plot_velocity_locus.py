"""Visualize the complete direction-free vector prediction and residuals."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

here=Path(__file__).parent
d=json.loads((here/'velocity_locus.json').read_text())['primary']
v,w=np.array(d['v']),np.array(d['w'])
fig,(a,b)=plt.subplots(1,2,figsize=(11,4.7),facecolor='#0a1712')
colors=['#e59e89','#75e0b2','#8ab7fa']
for ax in (a,b):
    ax.set_facecolor('#10251c')
    ax.tick_params(colors='#caded4')
    for s in ax.spines.values():s.set_color('#4a6958')
a.set_aspect('equal')
for row,color in zip(d['scores'],colors):
    e=row['e']
    c=(1-e)*v/2
    a.add_patch(plt.Circle((c[0],-c[1]),(1+e)/2,color=color,fill=False,lw=2))
a.scatter(w[0],-w[1],marker='x',s=90,c='white',zorder=4)
a.annotate('Измерено',(w[0],-w[1]),xytext=(-72,14),textcoords='offset points',color='white')
a.set(xlim=(-1.12,1.12),ylim=(-1.12,1.12))
a.set_title('Возможные концы вектора скорости',color='white')
for i,(row,color) in enumerate(zip(d['scores'],colors)):
    val=row['distance']*100
    b.barh(2-i,val,color=color,height=.5)
    b.text(val+.45,2-i,f'{val:.1f}%'.replace('.',','),va='center',color='white')
b.set_yticks([2,1,0],['e = 0,557','e = 0,853','e = 1'])
b.set_xlim(0,27);b.set_xlabel('% входящей относительной скорости',color='white')
b.set_title('Наименьшее расхождение',color='white')
fig.suptitle('Косой удар: проверка сразу двух компонент скорости',color='white',fontsize=16)
fig.text(.5,.015,'Каждая окружность включает все направления контакта для одного коэффициента отскока.',ha='center',color='#d2e3d8')
fig.tight_layout(rect=(0,.06,1,.95));fig.savefig(here/'FIP-27-velocity-locus.png',dpi=150)
