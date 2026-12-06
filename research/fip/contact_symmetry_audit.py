"""Exact controls for contact symmetry, reversibility and center drift."""
from fractions import Fraction as Q
from itertools import product
import json


def add(a,b):
    return tuple(x+y for x,y in zip(a,b))


def scale(a,k):
    return tuple(k*x for x in a)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def collide(pair,n,e):
    a,b=pair
    g=add(b,scale(a,-1))
    impulse=scale(n,(1+e)*dot(g,n)/2)
    return add(a,impulse),add(b,scale(impulse,-1))


def run():
    normals=[(Q(1),Q(0)),(Q(0),Q(1)),(Q(3,5),Q(4,5)),(Q(-4,5),Q(3,5))]
    velocities=list(product(range(-2,3),repeat=2))
    checks=0
    for a,b,n,e in product(velocities,velocities,normals,[Q(0),Q(1,3),Q(2,3),Q(1)]):
        gn=dot(add(b,scale(a,-1)),n)
        if gn>=0:
            continue
        p=(a,b)
        c,d=collide(p,n,e)
        neg=lambda pair:tuple(scale(v,-1) for v in pair)
        shift=(Q(2,7),Q(-1,5))
        assert collide((b,a),scale(n,-1),e)==(d,c)
        assert collide(neg(p),scale(n,-1),e)==neg((c,d))
        assert collide(tuple(add(v,shift) for v in p),n,e)==tuple(add(v,shift) for v in (c,d))
        assert add(a,b)==add(c,d)
        loss=(dot(a,a)+dot(b,b)-dot(c,c)-dot(d,d))/2
        assert loss==(1-e*e)*gn*gn/4
        if e:
            assert collide((c,d),n,1/e)==p
            assert (collide(neg((c,d)),n,e)==neg(p))==(e==1)
        checks+=1
    return dict(exact_incoming_cases=checks,normal_count=len(normals),restitution=["0","1/3","2/3","1"])


if __name__=="__main__":
    print(json.dumps(run(),indent=2))
