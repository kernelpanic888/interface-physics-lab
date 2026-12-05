"""Exact integer determinant certificates for the necessary eigenvalue."""
import csv
from pathlib import Path
import numpy as np

def determinant(matrix):
    a = [list(map(int, row)) for row in matrix]
    n, sign, previous = len(a), 1, 1
    for k in range(n-1):
        p = next((i for i in range(k,n) if a[i][k]), None)
        if p is None:
            return 0
        if p != k:
            a[k], a[p] = a[p], a[k]
            sign = -sign
        pivot = a[k][k]
        for i in range(k+1,n):
            for j in range(k+1,n):
                value = a[i][j]*pivot-a[i][k]*a[k][j]
                assert value % previous == 0
                a[i][j] = value // previous
            a[i][k] = 0
        previous = pivot
    return sign*a[-1][-1]

source=Path("results/IPD-106-seeded-network")
out=Path("results/IPD-107-dyad-lift/exact-determinants.csv")
with out.open("x") as stream:
    writer=csv.writer(stream)
    writer.writerow(["network","det_L_minus_2I"])
    for n in range(1,21):
        net=f"R{n}"
        a=np.loadtxt(source/f"{net}-adjacency.txt",dtype=int)
        value=determinant(np.diag(a.sum(axis=1))-a-2*np.eye(28,dtype=int))
        assert value!=0
        writer.writerow([net,value])
