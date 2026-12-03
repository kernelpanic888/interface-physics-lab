import csv,json,sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path('results/IPD-10-20261203')
for name in ('real-contrasts.csv','toy-contrasts.csv','summary.json','controls.svg','controls.png'):
 if (root/name).exists(): raise SystemExit('Refusing to overwrite or append existing summary: '+str(root/name))
def read(mode): return list(csv.DictReader(open(root/mode/'metrics.csv')))
def mean(v): return float(np.mean(v))
real=read('real');toy=read('toy');audit=read('audit')
rows=[]
for net in ('R11','R12','R13','R14'):
 for setting in sorted({r['setting'] for r in real}):
  for ridge in (1e-6,.01):
   d={int(r['index']):float(r['D']) for r in real if r['network']==net and r['setting']==setting and float(r['ridge'])==ridge}
   if len(d)!=9: raise ValueError((net,setting,ridge,len(d)))
   w=mean([d[i] for i in (3,5,7)]);m=mean([d[i] for i in (15,20,25)]);s=mean([d[i] for i in (90,95,100)])
   rows.append(dict(network=net,setting=setting,ridge=ridge,weak=w,middle=m,strong=s,weak_minus_middle=w-m,strong_minus_middle=s-m,valley=w>m and s>m))
from src.spectroscopy import append_rows
append_rows(root/'real-contrasts.csv',rows)
trows=[]
for setting in sorted({r['setting'] for r in toy}):
 for seed in range(20):
  d={round(float(r['k']),1):float(r['D']) for r in toy if r['setting']==setting and int(r['seed'])==seed}
  w=mean([d[i] for i in (.1,.2)]);m=mean([d[i] for i in (.4,.5,.6)]);s=mean([d[i] for i in (.8,.9,1)])
  trows.append(dict(setting=setting,seed=seed,weak=w,middle=m,strong=s,weak_minus_middle=w-m,strong_minus_middle=s-m,valley=w>m and s>m))
append_rows(root/'toy-contrasts.csv',trows)
summary={'audit_comparisons':len(audit),'audit_flags':[r for r in audit if r['flagged']=='True'],'audit_max_D_difference':max(abs(float(r['svd_D'])-float(r['gram_D'])) for r in audit),'real':[dict(setting=s,ridge=r,networks_with_valley=sum(v['valley'] for v in rows if v['setting']==s and v['ridge']==r)) for s in sorted({v['setting'] for v in rows}) for r in (1e-6,.01)],'toy':[]}
for s in sorted({v['setting'] for v in trows}):
 g=[r for r in trows if r['setting']==s]
 summary['toy'].append(dict(setting=s,seeds_with_valley=sum(r['valley'] for r in g),weak_minus_middle_mean=mean([r['weak_minus_middle'] for r in g]),strong_minus_middle_mean=mean([r['strong_minus_middle'] for r in g]),weak_minus_middle_sd=float(np.std([r['weak_minus_middle'] for r in g],ddof=1)),strong_minus_middle_sd=float(np.std([r['strong_minus_middle'] for r in g],ddof=1))))
(root/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
plt.rcParams.update({'figure.facecolor':'#081511','axes.facecolor':'#0b2018','axes.edgecolor':'#6ff5ad','text.color':'#dcf3e5','axes.labelcolor':'#dcf3e5','xtick.color':'#dcf3e5','ytick.color':'#dcf3e5','font.size':11,'svg.fonttype':'none'})
fig,axs=plt.subplots(1,2,figsize=(12,5))
for setting in sorted({r['setting'] for r in real}):
 x=[3,5,7,15,20,25,90,95,100];ys=[mean([float(r['D']) for r in real if r['setting']==setting and float(r['ridge'])==.01 and int(r['index'])==i]) for i in x]
 axs[0].plot(np.array(x)/100,ys,'o-',label=setting)
for setting in sorted({r['setting'] for r in toy}):
 x=np.arange(11)/10;ys=[mean([float(r['D']) for r in toy if r['setting']==setting and float(r['k'])==k]) for k in x]
 axs[1].plot(x,ys,'o-',label=setting)
for ax,title in zip(axs,('Existing recordings: mean R11–R14, ridge .01','Known five-node model: mean of 20 trajectories')):
 ax.set(title=title,xlabel='Nominal coupling (different scales)',ylabel='Local distinguishability D',ylim=(0,1.05));ax.axhline(.5,color='#ff7e88',ls=':');ax.legend(fontsize=8,facecolor='#0b2018',labelcolor='#dcf3e5');ax.grid(alpha=.15)
fig.text(.5,.015,'Diagnostic controls only. Physical channel mapping remains unverified; model is not a physical explanation.',ha='center',color='#ff7e88',fontsize=10)
fig.tight_layout(rect=(0,.04,1,1));fig.savefig(root/'controls.svg');fig.savefig(root/'controls.png',dpi=150)
print(json.dumps(summary,indent=2))
