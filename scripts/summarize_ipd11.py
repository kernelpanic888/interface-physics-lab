import csv,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from src.spectroscopy import append_rows
root=Path('results/IPD-11-20261203')
if (root/'summary.json').exists():raise SystemExit('Refuse existing summary')
rows=list(csv.DictReader(open(root/'models/metrics.csv')));att=list(csv.DictReader(open(root/'decomposition/attribution.csv')));fail=list(csv.DictReader(open(root/'models/failures.csv')))
contrasts=[];summary=[]
for model in sorted({r['model'] for r in rows}):
 for filt in ('none','causal','forward_backward'):
  for ridge in (.01,1e-6):
   cs=[]
   for seed in range(12):
    g=[r for r in rows if r['model']==model and r['filter']==filt and float(r['ridge'])==ridge and int(r['seed'])==seed]
    d={round(float(r['k']),1):float(r['D']) for r in g}
    if len(d)!=11:raise ValueError((model,filt,ridge,seed,len(d)))
    w=np.mean([d[k] for k in (.1,.2)]);m=np.mean([d[k] for k in (.4,.5,.6)]);s=np.mean([d[k] for k in (.8,.9,1)])
    row=dict(model=model,filter=filt,ridge=ridge,seed=seed,weak=float(w),middle=float(m),strong=float(s),weak_minus_middle=float(w-m),strong_minus_middle=float(s-m),valley=bool(w>m and s>m));contrasts.append(row);cs.append(row)
   w=np.mean([r['weak_minus_middle'] for r in cs]);s=np.mean([r['strong_minus_middle'] for r in cs]);n=sum(r['valley'] for r in cs)
   summary.append(dict(model=model,filter=filt,ridge=ridge,valleys=n,total=12,weak_minus_middle_mean=float(w),strong_minus_middle_mean=float(s),weak_minus_middle_sd=float(np.std([r['weak_minus_middle'] for r in cs],ddof=1)),strong_minus_middle_sd=float(np.std([r['strong_minus_middle'] for r in cs],ddof=1)),sufficient_by_protocol=bool(w>0 and s>0 and n>=9)))
append_rows(root/'contrasts.csv',contrasts)
result=dict(model_conditions=len(rows),failed_literal_conditions=len(fail),summary=summary,attribution=att,ceiling_conditions=sum(float(r['D'])==1 for r in rows))
(root/'summary.json').write_text(json.dumps(result,indent=2)+'\n')
plt.rcParams.update({'figure.facecolor':'#07130f','axes.facecolor':'#0b1d16','axes.edgecolor':'#37614a','text.color':'#dcefe3','axes.labelcolor':'#dcefe3','xtick.color':'#dcefe3','ytick.color':'#dcefe3','font.size':10,'svg.fonttype':'none'})
fig,axs=plt.subplots(1,3,figsize=(15,5.5))
x=np.arange(8);edge=np.array([float(r['edge_component']) for r in att]);comp=np.array([float(r['competitor_component']) for r in att])
axs[0].bar(x-.18,edge,.36,color='#75f4ad',label='Known-edge rank component');axs[0].bar(x+.18,comp,.36,color='#ff8d97',label='Alternative-rank component');axs[0].set_xticks(x,[r['network']+'\n'+r['reference'] for r in att],fontsize=8);axs[0].axhline(0,color='#9aada2',lw=.8);axs[0].set(title='Real recordings: what lowers middle D?',ylabel='Contribution to middle minus reference D');axs[0].legend(fontsize=8,facecolor='#0b1d16',labelcolor='#dcefe3')
colors={'none':'#75f4ad','causal':'#ffce7b','forward_backward':'#92b9ff'}
for ax,model,title in zip(axs[1:],('linear','circuit_sign_variant'),('Linear model','Nonlinear sign variant (unverified)')):
 for filt,color in colors.items():
  ks=np.arange(11)/10;means=[np.mean([float(r['D']) for r in rows if r['model']==model and r['filter']==filt and float(r['ridge'])==.01 and float(r['k'])==k]) for k in ks]
  ax.plot(ks,means,'o-',color=color,label=filt,ms=4)
 ax.set(title=title,xlabel='Model coupling (not physically calibrated)',ylabel='Local D, mean over 12 seeds',ylim=(0,1.05));ax.legend(facecolor='#0b1d16',labelcolor='#dcefe3',fontsize=8);ax.grid(alpha=.12)
fig.text(.5,.015,'Source-literal circuit failed its gate. Sign variant is not an apparatus reconstruction. Real channel mapping remains unverified.',ha='center',color='#ff8d97',fontsize=10)
fig.tight_layout(rect=(0,.06,1,1));fig.savefig(root/'mechanisms.svg');fig.savefig(root/'mechanisms.png',dpi=160)
print(json.dumps(result,indent=2))
