"""Exact finite operational-distance controls + restricted empirical illustration."""
from itertools import product,combinations
from fractions import Fraction
import hashlib,zipfile,re,json,math
from pathlib import Path
ROOT=Path(__file__).parent
ZIP=ROOT/'sources/zenodo5146074/2103.03008.zip'
SHA='e3735bfc0d279f4bb9c477297610e686f098f64dc20c6c80b6c0b86d3414e794'
assert hashlib.sha256(ZIP.read_bytes()).hexdigest()==SHA
PAIRS=list(combinations(range(4),2))
def compose_effect(e,T):return tuple(e[t] for t in T)
def close(e,T):
    out={e};k=compose_effect(e,T)
    while k not in out:out.add(k);k=compose_effect(k,T)
    return out
def dist(E,x,y):return max(abs(e[x]-e[y]) for e in E)
def exact():
    result=dict(cases=0,pairs=0,reversible_cases=0,noninjective_isometric_nontrivial_cases=0,
                finite_horizon_increase_cases=0,nonisometric_cases=0)
    witness={}
    for T in product(range(4),repeat=4):
      for e in product((0,1),repeat=4):
        E=close(e,T);result['cases']+=1
        iso=True;increase=False
        for x,y in PAIRS:
            a=dist(E,x,y);b=dist(E,T[x],T[y])
            assert b<=a
            result['pairs']+=1
            iso &= a==b
            increase |= abs(e[T[x]]-e[T[y]])>abs(e[x]-e[y])
        if len(set(T))==4:
            result['reversible_cases']+=1;assert iso
        elif iso and len(set(e))>=2:
            result['noninjective_isometric_nontrivial_cases']+=1
            witness.setdefault('noninjective_isometry',dict(T=T,e=e,closed_effects=sorted(E)))
        if not iso:result['nonisometric_cases']+=1
        if increase:
            result['finite_horizon_increase_cases']+=1
            witness.setdefault('horizon_increase',dict(T=T,e=e,closed_effects=sorted(E)))
    # Stochastic bit flip at probability 1/4: distance of point masses
    # under all future binary measurements is maximal already at time zero.
    # p' = 1/4 + p/2. On any pair, |p'-q'|=|p-q|/2 exactly.
    p,q=Fraction(1,7),Fraction(5,7)
    assert abs((Fraction(1,4)+p/2)-(Fraction(1,4)+q/2))==abs(p-q)/2
    result['stochastic_control_ratio']='1/2'
    return dict(result=result,witness=witness)
def data():
    with zipfile.ZipFile(ZIP) as z:
        path=next(n for n in z.namelist() if n.endswith('no_Iz.txt'))
        raw=z.read(path).decode()
    delays=[int(v) for v in re.findall(r'delay_(\d+) 0 count',raw.splitlines()[0])]
    counts={}
    for line in raw.splitlines()[1:]:
        if not line.strip() or line.startswith('#'):continue
        label,*cs=line.split();seq=tuple(re.findall(r'G[xyi]',label))
        assert re.sub(r'[(){}]','',label)==''.join(seq)
        c=list(map(int,cs));assert len(c)==2*len(delays) and min(c)>=0
        a=[tuple(c[i:i+2]) for i in range(0,len(c),2)]
        if seq in counts:assert counts[seq]==a
        counts[seq]=a
    min_n=min(sum(c) for a in counts.values() for c in a)
    rad=math.sqrt(math.log(2*len(counts)*len(delays)/.05)/(2*min_n))
    P=[(),('Gx',),('Gy',),('Gx','Gx')]
    rows=[]
    for g in ['Gi','Gx','Gy']:
        T=[s for s in sorted(counts,key=lambda s:(len(s),s)) if all(p+s in counts and p+(g,)+s in counts for p in P)]
        U=[s for s in T if all(p+(g,)*4+s in counts for p in P)]
        changes=[];roundtrip=[]
        for i,delay in enumerate(delays):
            def pr(s):a,b=counts[s][i];return Fraction(a,a+b)
            for a,b in PAIRS:
                d0=max(abs(pr(P[a]+t)-pr(P[b]+t)) for t in T)
                d1=max(abs(pr(P[a]+(g,)+t)-pr(P[b]+(g,)+t)) for t in T)
                changes.append(dict(delay=delay,pair=[a,b],before=str(d0),after=str(d1),change=str(d1-d0)))
            if U:
                for j,p in enumerate(P):
                    err=max(abs(pr(p+(g,)*4+t)-pr(p+t)) for t in U)
                    roundtrip.append(dict(delay=delay,prep=j,error=str(err)))
        ds=[Fraction(x['change']) for x in changes]
        rt=[Fraction(x['error']) for x in roundtrip]
        rows.append(dict(gate=g,suffixes=[''.join(s) for s in T],roundtrip_suffixes=[''.join(s) for s in U],
             increases=sum(x>0 for x in ds),decreases=sum(x<0 for x in ds),ties=sum(x==0 for x in ds),
             min_change=float(min(ds)),max_change=float(max(ds)),mean_change=float(sum(ds)/len(ds)),
             changes_above_sampling_envelope=sum(float(abs(x))>4*rad for x in ds),
             roundtrip_max=float(max(rt)) if rt else None,roundtrip_above_envelope=sum(float(x)>2*rad for x in rt),
             roundtrip_records=roundtrip,records=changes))
    return dict(unique_sequences=len(counts),delays=len(delays),min_shots=min_n,conditional_simultaneous_probability_radius=rad,
                conditional_distance_change_radius=4*rad,results=rows)
if __name__=='__main__':print(json.dumps({'schema':1,'exact':exact(),'empirical':data()},indent=2))
