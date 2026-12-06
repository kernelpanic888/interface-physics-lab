"""Render FIP-21/22 velocity forecasts and rotation measurements in Russian."""
import argparse
import json
from pathlib import Path

import cv2
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np


def draw(video, output):
    here=Path(__file__).parent
    data=json.loads((here/'puck_contact_result.json').read_text())
    spin=json.loads((here/'puck_rotation_result.json').read_text())['variants'][0]
    colors=['#73c5ff','#ff927d']
    plt.rcParams.update({'text.color':'#ecf5f0','axes.labelcolor':'#c6d6cc','xtick.color':'#b0c1ba','ytick.color':'#b0c1ba','font.family':'DejaVu Sans'})
    fig=plt.figure(figsize=(12,6.6),facecolor='#091710')
    fig.text(.055,.91,'Куда полетели шайбы после удара?',fontsize=25,weight='bold')
    fig.text(.055,.845,'Прогноз зафиксирован по кадрам до контакта. Затем измерены скорости после удара.',fontsize=13)
    ax=fig.add_axes([.055,.16,.50,.61],facecolor='#10251c')
    for j,key in enumerate(['blue','red']):
        t=np.arange(4,13)
        track=np.array([data['centers'][str(i)][key][:2] for i in t])
        origin=np.polyval(np.polyfit(t,track,1).T[0],data['primary']['time'])
        center=np.array([origin,np.polyval(np.polyfit(t,track[:,1],1),data['primary']['time'])])
        ax.plot(track[:,0],track[:,1],'.',color=colors[j],alpha=.75)
        ax.plot(*center,'o',color=colors[j],ms=8)
        for vec,style in [(data['primary']['forecast'][j],'--'),(data['measured'][j],'-')]:
            end=center+7*np.array(vec)
            ax.annotate('',xy=end,xytext=center,arrowprops=dict(arrowstyle='-|>',mutation_scale=17,linewidth=2,linestyle=style,color=colors[j]))
    ax.set(xlim=(65,250),ylim=(175,55),aspect='equal',title='Вид сверху · стрелки в одном масштабе')
    ax.set_xticks([]);ax.set_yticks([])
    for s in ax.spines.values():s.set_color('#365345')
    ax.legend(handles=[Line2D([0],[0],color='white',ls='--',label='Прогноз'),Line2D([0],[0],color='white',label='Измерение')],loc='upper left',facecolor='#10251c',edgecolor='none',fontsize=10)
    cap=cv2.VideoCapture(str(video));cap.set(cv2.CAP_PROP_POS_FRAMES,8);ok,im=cap.read();cap.release();assert ok
    for j,key in enumerate(['blue','red']):
        cx,cy,r=data['centers']['8'][key];x,y=round(cx),round(cy)
        a=fig.add_axes([.60+j*.17,.49,.14,.21]);a.imshow(cv2.cvtColor(im[y-20:y+21,x-20:x+21],cv2.COLOR_BGR2RGB),interpolation='nearest')
        for fraction in spin['interval']:a.add_patch(plt.Circle((cx-x+20,cy-y+20),fraction*r,fill=False,color='#fff1a6',lw=1,ls=':'))
        a.axis('off')
    fig.text(.60,.746,'Как измерено вращение',fontsize=15,weight='bold')
    fig.text(.60,.40,'На кадре видны три спицы.\nПо ним внутри пунктирного кольца\nизмерен угол поворота каждой шайбы.',fontsize=12,linespacing=1.5)
    fig.text(.60,.235,'За кадр после удара',fontsize=12,color='#b0c1ba')
    for j,label in enumerate(['Синяя','Красная']):
        deg=np.degrees(spin['periods'][1][j]['rate'])
        fig.text(.60+j*.17,.175,f'{label}  {deg:.2f}°'.replace('.',','),color=colors[j],fontsize=13,weight='bold')
    fig.text(.055,.055,'Один удар двух шайб по 48 г  ·  кадры 4–12 и 18–24  ·  PhysicsMedia / Open Source Physics  ·  FIP-21–22',fontsize=10,color='#abc3b3')
    fig.savefig(output,dpi=150,facecolor=fig.get_facecolor());plt.close(fig)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('video',type=Path);p.add_argument('output',type=Path)
    args=p.parse_args();draw(args.video,args.output)
