"""Enumerate functions independently of the stabilizer test."""
from itertools import permutations, product
import json


def audit(group):
    n=len(group[0]); states=range(n)
    stabilizers=[{g for g in group if g[i]==i} for i in states]
    relations=[set(),set()]
    counts=[0,0]
    for f in product(states,repeat=n):
        if all(f[g[i]]==g[f[i]] for g in group for i in states):
            relations[0].update(enumerate(f)); counts[0]+=1
            if len(set(f))==n:
                relations[1].update(enumerate(f)); counts[1]+=1
    for reversible,edges in enumerate(relations):
        expected={(i,j) for i,j in product(states,repeat=2) if
                  (stabilizers[i]==stabilizers[j] if reversible else stabilizers[i]<=stabilizers[j])}
        assert edges==expected
    return dict(functions=n**n,compatible=counts[0],bijective=counts[1],
                allowed=[sorted(edges) for edges in relations])


if __name__=='__main__':
    s3=[tuple(p)+(3,) for p in permutations(range(3))]
    flips=[(a,1-a,2+b,3-b,4) for a,b in product(range(2),repeat=2)]
    copies=[(0,1,2,3),(1,0,3,2)]
    print(json.dumps({name:audit(g) for name,g in [('lamps',s3),('independent_flips',flips),('interchangeable_orbits',copies)]},indent=2))
