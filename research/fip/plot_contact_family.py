"""Draw the FIP-23 family for the blue puck in the FIP-21 geometry."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

here=Path(__file__).parent
d=json.loads((here/'puck_contact_result.json').read_text())
a,b=np.array(d['primary']['inbound'])
n=np.array(d['primary']['normal'])
def v(e):
    return a+(1+e)/2*((b-a)@n)*n
fig,ax=plt.subplots(figsize=(8,5.5),facecolor='#0a1712')
ax.set_facecolor('#10251c')
for e,color in [(0,'#e1c98b'),(.5570808143,'#9bdfcf'),(1,'#73bcff')]:
    x,y=v(e);ax.plot([0,x],[0,-y],color=color,lw=2,ls='--' if 0<e<1 else '-')
    ax.scatter(x,-y,s=55,color=color)
    ax.annotate(f'e = {e:.3g}'.replace('.',','),(x,-y),xytext=(8,3),textcoords='offset points',color=color,fontsize=12)
x,y=d['measured'][0]
ax.scatter(x,-y,color='white',marker='x',s=90,zorder=5)
ax.annotate('Измерено',(x,-y),xytext=(-78,6),textcoords='offset points',color='white')
ax.set(xlim=(-1,6),ylim=(-.4,8.5),aspect='equal',xlabel='Вправо, пикселей за кадр',ylabel='Вверх, пикселей за кадр')
ax.grid(alpha=.12);ax.tick_params(colors='#caddcf')
for label in [ax.xaxis.label,ax.yaxis.label]:label.set_color('#caddcf')
for spine in ax.spines.values():spine.set_color('#486351')
fig.suptitle('Один удар — несколько возможных отскоков',color='white',fontsize=17)
fig.text(.5,.025,'Синяя шайба · e = 0,557 оценено по этому же удару',ha='center',color='#b9cec2')
fig.tight_layout(rect=(0,.06,1,.95))
fig.savefig(here/'FIP-23-contact-family.png',dpi=150)
