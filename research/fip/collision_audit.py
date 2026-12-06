"""Native-figure digitization; no synthetic data presented as measurement."""
from pathlib import Path
import hashlib,json
import numpy as np,pymupdf
from scipy.ndimage import label,find_objects
ROOT=Path(__file__).parent/'sources/collision2025'
assert hashlib.sha256((ROOT/'article.pdf').read_bytes()).hexdigest()=='53e4537b3f6f858c3f7031c1f312a0891fcf5bd5f8ec7c4acd33099519b2d420'
def img(f):
    p=pymupdf.Pixmap(str(ROOT/f'{f}.png'))
    return np.frombuffer(p.samples,np.uint8).reshape(p.height,p.width,p.n)[:,:,:3].astype(int)
def mask(a,c,threshold):
    r,g,b=a.transpose(2,0,1)
    if c=='red':return (r>170)&(g<120)&(b<120)&(r-g>threshold)
    return (b>170)&(g<120)&(b-r>threshold)
def scan(m,x):
    xx=round(x);s=m[23:557,max(0,xx-2):xx+3].sum(axis=1)
    # 7-pixel compact marker density; annotation lines have much lower support.
    k=np.convolve(s,np.ones(7),mode='same');j=int(np.argmax(k))
    if k[j]<4:return np.nan
    lo=max(j-3,0);hi=min(j+4,len(s));w=s[lo:hi]
    return 23+float(np.sum(np.arange(lo,hi)*w)/sum(w))
def momentum(threshold,dy,ds):
    a=img('fig2'); t=np.arange(1.752,2.852,.004)
    x=454.5+(t-2.008)*(958.5-454.5)/.528
    curves=[]
    for c in ['blue','red']:
        m=mask(a,c,threshold)
        y=np.array([scan(m,p) for p in x])
        good=np.isfinite(y)
        assert good.sum()>.90*len(y)
        # Only interpolate missing columns; all marker estimates retained.
        y=np.interp(t,t[good],y[good]);v=(542+dy-y)/(2690+ds)
        curves.append(v)
    v1,v2=curves;total=v1+v2
    outer=(t<=1.98)|(t>=2.57);inner=(t>=2.008-1e-9)&(t<=2.536+1e-9)
    k,b=np.polyfit(t[outer],total[outer],1)
    h=k*t+b
    constant=np.mean(total[outer & (t<=1.98)])
    rms=lambda a:float(np.sqrt(np.mean(a*a)))
    return dict(threshold=threshold,y_offset=dy,scale_offset=ds,fit_slope=float(k),fit_intercept=float(b),
        event_rmse=rms((total-h)[inner]),constant_rmse=rms((total-constant)[inner]),
        event_max_residual=float(max(abs(total-h)[inner])),pre_mean=float(np.mean(total[outer&(t<=1.98)])),
        post_mean=float(np.mean(total[outer&(t>=2.57)])),
        max_individual_transfer=float(v1[inner].max()-v1[inner].min()),series=np.column_stack([t,v1,v2,total,h]).tolist())
def components(m,area_min):
    ll,n=label(m);out=[]
    for i,s in enumerate(find_objects(ll),1):
        if s is None:continue
        yy,xx=s;n=int((ll[s]==i).sum())
        if area_min<=n<=100 and xx.stop-xx.start<=12 and yy.stop-yy.start<=12:
            # Component centroid (not annotation bounding box).
            yp,xp=np.nonzero(ll[s]==i);out.append((float(xp.mean()+xx.start),float(yp.mean()+yy.start)))
    return np.array(out)
def work(threshold,area_min):
    a=img('fig4');results=[]
    for c in ['blue','red']:
        pts=components(mask(a,c,threshold),area_min)
        if c=='blue':
            p=pts[(pts[:,0]>=198)&(pts[:,0]<=646)&(pts[:,1]>=2)&(pts[:,1]<464)]
            # Plot coordinate s=.36 at x=198.5; .44 at x=619.
            x=.36+(p[:,0]-198.5)/(420.5/.08)
            y=-(p[:,1]-14)/231
        else:
            p=pts[(pts[:,0]>=775)&(pts[:,0]<=1267)&(pts[:,1]>=2)&(pts[:,1]<462)]
            x=(p[:,0]-777.5)/5200
            y=(452-p[:,1])/231
        idx=np.argsort(x);x=x[idx];y=y[idx]
        # Distances with nearly stationary cart have many force values at same x.
        # Integrate sorted points as an approximate work integral, with no time claim.
        W=np.trapezoid(y,x)
        results.append(dict(cart=c,points=len(x),work=float(W),force_extreme=float(min(y) if c=='blue' else max(y)),series=np.column_stack([x,y]).tolist()))
    return results
def run():
    m=momentum(100,0,0)
    sens=[]
    for k in (85,100,115):
        for dy in (-1,0,1):
            for ds in (-15,0,15):
                s=momentum(k,dy,ds);s.pop('series');sens.append(s)
    w=work(100,12)
    ws=[work(k,a) for k in (85,100,115) for a in (8,12,16)]
    return dict(schema=1,momentum=m,momentum_sensitivity=sens,work=w,
        work_ranges=[dict(cart=w[i]['cart'],work_range=[min(a[i]['work'] for a in ws),max(a[i]['work'] for a in ws)],
            extreme_range=[min(a[i]['force_extreme'] for a in ws),max(a[i]['force_extreme'] for a in ws)]) for i in range(2)])
if __name__=='__main__':print(json.dumps(run(),indent=2,allow_nan=False))
