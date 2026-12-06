"""Show measured pixels and fitted disk centers on each frame."""
import argparse
import json
from pathlib import Path
import cv2
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

here=Path(__file__).parent
p=argparse.ArgumentParser(description=__doc__);p.add_argument('video',type=Path);args=p.parse_args()
data=json.loads((here/'contact_frame_result.json').read_text())
inverse=np.linalg.inv(data['transform'])
fig,axes=plt.subplots(1,3,figsize=(11,3.8),facecolor='#0a1712')
cap=cv2.VideoCapture(str(args.video))
for ax,row in zip(axes,[r for r in data['rows'] if r['cut']==9 and r['threshold']==105]):
    cap.set(cv2.CAP_PROP_POS_FRAMES,row['frame']);ok,img=cap.read();assert ok
    ax.imshow(cv2.cvtColor(img,cv2.COLOR_BGR2RGB),interpolation='nearest')
    coords=[]
    for fit in row['fits']:
        center=np.asarray(fit['center']);coords.append(center@inverse)
        t=np.linspace(0,2*np.pi,180)
        rim=(center+fit['radius']*np.c_[np.cos(t),np.sin(t)])@inverse
        ax.plot(*rim.T,color='#ffdc78',lw=.8)
    ax.plot(*np.array(coords).T,'o-',color='#53e7c2',ms=4,lw=2)
    ax.set(xlim=(95,145),ylim=(125,92),xticks=[],yticks=[])
    ax.set_title(f"Кадр {row['frame']}  ·  e ≈ {row['ratio']:.3f}".replace('.',','),color='white')
cap.release()
fig.suptitle('Направление между центрами меняется за один кадр',fontsize=17,color='white')
fig.text(.5,.10,'Жёлтые линии — окружности, восстановленные по внешним дугам. Зелёная линия соединяет их центры.',ha='center',color='#d8e6db')
fig.text(.5,.035,'Три оценки одного удара по одним и тем же скоростям. Различается только направление проекции.',ha='center',color='#aac3b5')
fig.tight_layout(rect=(0,.13,1,.95));fig.savefig(here/'FIP-26-contact-frames.png',dpi=150)
