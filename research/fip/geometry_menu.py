"""Select a matched circuit pair without parsing any response or shot count."""
import hashlib
import itertools
import json
import sys
from pathlib import Path
from collections import defaultdict
import numpy as np
from scipy.spatial.transform import Rotation
from ion_readout_transfer import short_word

root = Path(__file__).parent


def probability(word, e, d):
    axes = {'x':np.array([1.,0.,0.]), 'y':np.array([-np.sin(d),np.cos(d),0.])}
    ops = {g:Rotation.from_rotvec((np.pi/2+e)*v).as_matrix() for g,v in axes.items()}
    state = np.array([0.,0.,1.])
    for g in word:
        state = ops[g] @ state
    return (1+state[2])/2


def shared_menu(directory):
    menus = []
    for ref in json.loads((root/'ion_readout_transfer.json').read_text())['rows']:
        path=directory/ref['file']
        assert hashlib.sha256(path.read_bytes()).hexdigest()==ref['sha256']
        words=set()
        for line in path.read_text().splitlines():
            if line.strip() and not line.startswith('#'):
                w=short_word(line.split(maxsplit=1)[0],34)
                if w and len(w)>=2 and 'i' not in w:
                    words.add(w)
        menus.append(words)
    return set.intersection(*menus)


def select(directory, strict):
    groups=defaultdict(list)
    menu=shared_menu(directory)
    h=1e-6
    for w in sorted(menu):
        p=probability(w,0,0)
        e=(probability(w,h,0)-probability(w,-h,0))/(2*h)
        d=(probability(w,0,h)-probability(w,0,-h))/(2*h)
        groups[len(w) if strict is not None else None,w.count('x') if strict else None,round(p,6),round(e,6)].append((w,round(d,6)))
    pairs=[(-abs(a[1]-b[1]),abs(len(a[0])-len(b[0])),max(len(a[0]),len(b[0])),a[0],b[0],key,a[1]-b[1])
           for key,group in groups.items() for a,b in itertools.combinations(group,2)]
    _,_,_,a,b,key,slope=min(pairs)
    return dict(words=[a,b],length=key[0],x_counts=[a.count('x'),b.count('x')],nominal=key[2],
                common_angle_slope=key[3],contrast_tilt_slope=slope,
                shared_words=len(menu),matched_pairs=len(pairs))


if __name__=='__main__':
    print(json.dumps({k:select(Path(sys.argv[1]),s) for k,s in [('strict',True),('relaxed',False),('unequal',None)]},indent=2))
