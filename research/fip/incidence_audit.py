"""Exact incidence conservation, component and cycle controls."""
import itertools,json
from fractions import Fraction
def run():
    graphs=0;vectors=0;cycles=0
    for n in range(1,6):
        edges=list(itertools.combinations(range(n),2))
        for bits in itertools.product((0,1),repeat=len(edges)):
            es=[e for e,b in zip(edges,bits) if b];graphs+=1
            adj=[[] for _ in range(n)]
            for i,(u,v) in enumerate(es):
                adj[u].append((v,i));adj[v].append((u,i))
            seen=set();groups=[];tree=set()
            for root in range(n):
                if root in seen:continue
                parent={root:None};order=[root];seen.add(root)
                for u in order:
                    for v,i in adj[u]:
                        if v not in seen:
                            parent[v]=(u,i);tree.add(i);seen.add(v);order.append(v)
                groups.append((root,parent,order))
            def solve(change):
                a=list(change);J=[0]*len(es)
                for root,parent,order in groups:
                    for v in reversed(order[1:]):
                        u,i=parent[v];J[i]=a[v] if es[i][1]==v else -a[v];a[u]+=a[v]
                    assert a[root]==0
                return J
            def action(J):
                b=[0]*n
                for (u,v),f in zip(es,J):b[u]-=f;b[v]+=f
                return b
            for u in range(n):
                for v in range(n):
                    if any(u in p and v in p for _,p,_ in groups):
                        a=[int(j==v)-int(j==u) for j in range(n)]
                        assert action(solve(a))==a;vectors+=1
            for i,e in enumerate(es):
                if i in tree:continue
                u,v=e;a=[int(j==u)-int(j==v) for j in range(n)]
                J=solve(a);J[i]=1
                assert action(J)==[0]*n;cycles+=1
            assert len(es)-len(tree)==len(es)-n+len(groups)
    return dict(schema=1,graphs=graphs,zero_sum_basis_checks=vectors,cycle_checks=cycles)
if __name__=='__main__':print(json.dumps(run(),indent=2))
