import unittest
import numpy as np
from src.local_geometry import local_candidates, local_rank, plv_matrix

class LocalGeometryTests(unittest.TestCase):
    def test_distance_two_candidates(self):
        a=np.array([[0,1,0,0],[1,0,1,0],[0,1,0,1],[0,0,1,0]])
        d,c=local_candidates(a)
        self.assertEqual(d[0,3],3)
        self.assertEqual(set(c[(0,1)]),{(0,2),(1,3)})
        self.assertEqual(set(c[(1,2)]),{(0,2),(1,3)})
    def test_rank_and_ties(self):
        m=np.zeros((4,4))
        m[0,1]=2
        m[0,2]=1
        m[1,3]=2
        self.assertEqual(local_rank(m,(0,1),[(0,2),(1,3)]),.75)
        self.assertIsNone(local_rank(m,(0,1),[]))
    def test_phase_locking(self):
        t=np.arange(2000)*2*np.pi/100
        x=np.column_stack([np.sin(t),-np.sin(t)])
        np.testing.assert_allclose(plv_matrix(x),np.ones((2,2)),atol=1e-10)

if __name__=="__main__":
    unittest.main()
