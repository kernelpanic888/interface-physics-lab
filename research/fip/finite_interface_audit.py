"""Exhaustive finite audit of observation equivalence, not a physical model."""
import itertools as it
import json
from math import factorial

def partitions(n):
    def rec(labels):
        if len(labels)==n:
            yield tuple(labels)
        else:
            for a in range(max(labels,default=-1)+2):
                yield from rec(labels+[a])
    return rec([])

def orbit_components(n, maps):
    # Maps can be irreversible; invariant equality still forces undirected closure.
    parent=list(range(n))
    def root(i):
        while parent[i]!=i:
            i=parent[i]
        return i
    for f in maps:
        for i,j in enumerate(f):
            parent[root(i)]=root(j)
    return tuple(root(i) for i in range(n))

def same_partition(a,b):
    return all((a[i]==a[j])==(b[i]==b[j]) for i in range(len(a)) for j in range(i))

def preserving(labels,f):
    return same_partition(labels,tuple(labels[i] for i in f))

def audit():
    rows=[]
    for n in range(1,6):
        maps=list(it.product(range(n),repeat=n))
        perms=list(it.permutations(range(n)))
        row={"n":n,"partitions":0,"maps_examined":0,"preserving_maps":0,
             "bijections_examined":0,"preserving_bijections":0,
             "universal_invariant_single_component":0,"bijection_size_orbits":0}
        for labels in partitions(n):
            row["partitions"]+=1
            row["maps_examined"]+=len(maps)
            row["bijections_examined"]+=len(perms)
            p=[f for f in maps if preserving(labels,f)]
            b=[f for f in perms if preserving(labels,f)]
            row["preserving_maps"]+=len(p)
            row["preserving_bijections"]+=len(b)
            assert len(set(orbit_components(n,p)))==1
            row["universal_invariant_single_component"]+=1
            sizes=tuple(labels.count(c) for c in labels)
            assert same_partition(orbit_components(n,b),sizes)
            row["bijection_size_orbits"]+=1
            # Count all structure-preserving bijections independently.
            distinct=set(labels); k=len(distinct)
            expected=1
            for size in set(sizes):
                multiplicity=sum(labels.count(c)==size for c in distinct)
                expected*=factorial(multiplicity)*factorial(size)**multiplicity
            assert len(b)==expected
            # Maps realizing arbitrary class permutation, including nonbijections.
            quotient={tuple(labels[f[labels.index(c)]] for c in range(k)) for f in p}
            assert len(quotient)==factorial(k)
        rows.append(row)
    # Equivariance does not imply conservation: two independent orbits;
    # F is identity or flips the orbits while commuting with G.
    g=(1,0,3,2); f=(2,3,0,1); q=(0,0,1,1)
    assert all(f[g[i]]==g[f[i]] for i in range(4))
    assert all(q[g[i]]==q[i] for i in range(4))
    assert all(q[f[i]]!=q[i] for i in range(4))
    return {"schema":1,"rows":rows,"equivariance_counterexample":{"G":g,"F":f,"Q":q}}
if __name__=="__main__":
    print(json.dumps(audit(),indent=2))
