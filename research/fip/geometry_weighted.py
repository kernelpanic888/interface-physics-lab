"""Lock counts-only weights cancelling local preparation and readout directions."""
import hashlib
import json
import sys
from pathlib import Path
import numpy as np
from geometry_menu import shared_menu
from multiword_geometry import features,x,y
from ion_readout_transfer import short_word

root=Path(__file__).parent


def design(word):
    r=np.eye(3,dtype=int)
    for gate in word:
        r=(x if gate=='x' else y)@r
    base=features(word)
    return [*base[:4],*(r[2,:2]/2),*(r[:2,2]/2),base[-1]]


def weights(matrix,n):
    scale=np.sqrt(n)
    nuisance=scale[:,None]*matrix[:,:-1]
    tilt=scale*matrix[:,-1]
    residual=tilt-nuisance@np.linalg.lstsq(nuisance,tilt,rcond=None)[0]
    information=residual@residual
    if information<1e-14:
        return None
    w=scale*residual/information
    np.testing.assert_allclose(w@matrix,[0]*(matrix.shape[1]-1)+[1],atol=1e-9)
    return w


def build(directory):
    menu=shared_menu(directory)
    prior=json.loads((root/'multiword_geometry.json').read_text())['best']['weights']
    matrices={k:sorted(w for w in menu if len(w)==k) for k in sorted(set(map(len,menu)))}
    result={}
    for ref in json.loads((root/'ion_readout_transfer.json').read_text())['rows']:
        path=directory/ref['file']
        assert hashlib.sha256(path.read_bytes()).hexdigest()==ref['sha256']
        totals=dict.fromkeys(menu,0)
        for line in path.read_text().splitlines():
            if line.strip() and not line.startswith('#'):
                label,_,n,*_=line.split()
                w=short_word(label,34)
                if w in totals:
                    totals[w]+=int(float(n))
        variances={'original19':sum(v*v/totals[w] for w,v in prior.items())}
        parts=[]
        ranks={}
        for k,words in matrices.items():
            n=np.array([totals[w] for w in words])
            m=np.array([design(w) for w in words])
            ranks[k]=[int(np.linalg.matrix_rank(m[:,:-1])),int(np.linalg.matrix_rank(m))]
            if k==19:
                basic=weights(m[:,[0,1,2,3,8]],n)
                variances['weighted19']=sum(basic**2/n)
            full=weights(m,n)
            if full is not None:
                variance=sum(full**2/n)
                parts.append((words,full,variance))
                if k==19:
                    variances['robust19']=variance
        info=sum(1/v for _,_,v in parts)
        pooled={word:float(value/(v*info)) for words,values,v in parts
                for word,value in zip(words,values) if abs(value)>1e-14}
        variances['pooled']=sum(v*v/totals[w] for w,v in pooled.items())
        np.testing.assert_allclose(variances['pooled'],1/info)
        result[path.name]=dict(variances=variances,weights=pooled,ranks=ranks)
    return dict(original_nuisance=(sum(v*np.array(design(w)) for w,v in prior.items())[4:8]).tolist(),files=result)


if __name__=='__main__':
    print(json.dumps(build(Path(sys.argv[1])),indent=2))
