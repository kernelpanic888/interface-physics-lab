"""Enumerate projection-exchange collisions and compute their exact constraint rank."""
import itertools
import json
from fractions import Fraction


def independent_rows(rows):
    pivots = {}
    for original in rows:
        row = list(map(Fraction, original))
        for i in range(len(row)):
            a = row[i]
            if not a:
                continue
            if i not in pivots:
                pivots[i] = [v / a for v in row]
                break
            row = [v - a*w for v, w in zip(row, pivots[i])]
    return len(pivots)


def constraints(velocities, normals):
    index = {v: i for i, v in enumerate(velocities)}
    rows = set()
    for u, v in itertools.combinations(velocities, 2):
        for nx, ny in normals:
            num = (u[0]-v[0])*nx + (u[1]-v[1])*ny
            den = nx*nx + ny*ny
            if (num*nx) % den or (num*ny) % den:
                continue
            dx, dy = num*nx//den, num*ny//den
            a, b = (u[0]-dx,u[1]-dy), (v[0]+dx,v[1]+dy)
            if a not in index or b not in index or a in (u,v):
                continue
            row = [0]*len(index)
            for w in (u,v):
                row[index[w]] += 1
            for w in (a,b):
                row[index[w]] -= 1
            rows.add(min(tuple(row),tuple(-x for x in row)))
    return sorted(rows)


def run():
    results = []
    for L in range(2, 6):
        vs = list(itertools.product(range(L+1), repeat=2))
        for normals in [[(1,0)], [(1,0),(1,1)]]:
            rows = constraints(vs, normals)
            if len(normals)==1:
                basis = [[int(x==i) for x,y in vs] for i in range(L+1)]
                basis.extend([int(y==i) for x,y in vs] for i in range(1,L+1))
            else:
                basis = list(zip(*[(1,x,y,x*x+y*y) for x,y in vs]))
            rank = independent_rows(rows)
            assert all(sum(a*b for a,b in zip(row,v))==0 for row in rows for v in basis)
            assert independent_rows(basis)==len(vs)-rank==len(basis)
            broken = sum(sum(a*x*x for a,(x,y) in zip(row,vs))!=0 for row in rows)
            assert bool(broken)==(len(normals)==2)
            results.append(dict(L=L,normals=normals,constraints=len(rows),rank=rank,
                                dimension=len(basis),changes_x_squared=broken))
    return results


if __name__ == '__main__':
    print(json.dumps(run(),indent=2))
