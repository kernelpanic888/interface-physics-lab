import unittest
import numpy as np
from src.geometric_conditions import geometry, cross_validate

class GeometryTests(unittest.TestCase):
    def test_triangle(self):
        a=np.ones((3,3),dtype=int)-np.eye(3,dtype=int)
        g=geometry(a,0,1)
        self.assertEqual(g,dict(common_neighbors=1,four_cycles=0,alternative_length=2,bridge=0))
    def test_square(self):
        a=np.array([[0,1,0,1],[1,0,1,0],[0,1,0,1],[1,0,1,0]])
        self.assertEqual(geometry(a,0,1)["four_cycles"],1)
        self.assertEqual(geometry(a,0,1)["alternative_length"],3)
    def test_bridge(self):
        a=np.array([[0,1,0],[1,0,1],[0,1,0]])
        self.assertEqual(geometry(a,0,1)["bridge"],1)
    def test_held_network(self):
        rows=[]
        for n in ("R1","R2","R3"):
            for i in range(4):
                rows.append(dict(network=n,index=5,method="conditional",node_i=1,node_j=i+2,
                                 D=i/4,plv=.5,common_neighbors=i,four_cycles=0,
                                 alternative_length=2,bridge=0,competitors=4))
        folds,pred=cross_validate(rows)
        self.assertEqual(len(folds),3)
        self.assertEqual(len(pred),12)
        self.assertTrue(all(f["mae_improvement"]>0 for f in folds))
