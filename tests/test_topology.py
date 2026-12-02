import unittest
import numpy as np
from src.topology import prediction_scores,validate_adjacency,ranking_metrics,decode_topology

class TopologyTests(unittest.TestCase):
    def test_adjacency(self):
        a=np.array([[0,1,0],[1,0,1],[0,1,0]])
        np.testing.assert_array_equal(validate_adjacency(a,3),a)
        with self.assertRaises(ValueError):
            validate_adjacency(a+np.eye(3),3)
    def test_edge_list_bases(self):
        edges=np.array([[0,1],[1,2]])
        expected=np.array([[0,1,0],[1,0,1],[0,1,0]])
        for base in (0,1):
            matrix,meta=decode_topology(edges+base,3)
            np.testing.assert_array_equal(matrix,expected)
            self.assertEqual(meta["node_id_base"],base)
        matrix,meta=decode_topology(expected,3)
        np.testing.assert_array_equal(matrix,expected)
        self.assertEqual(meta["format"],"adjacency_matrix")

    def test_invalid_edge_lists(self):
        for edges in ([[0,1],[1,2],[1,0]], [[0,0],[0,1],[1,2]],
                      [[0,1.5],[1,2]], [[0,1],[1,3]], [[0,1],[1,1]]):
            with self.subTest(edges=edges):
                with self.assertRaises(ValueError):
                    decode_topology(np.asarray(edges),3)

    def test_metrics_and_ties(self):
        y=np.array([1,0,1,0])
        self.assertAlmostEqual(ranking_metrics(y,np.ones(4))["precision_at_true_k"],.5)
        self.assertAlmostEqual(ranking_metrics(y,np.array([4.,1.,3.,2.]))["ap"],1.)
    def test_predictive_chain(self):
        rng=np.random.default_rng(42)
        def record():
            z=rng.normal(size=(5000,3))
            for t in range(1,len(z)):
                z[t,1]=.9*z[t-1,0]+.25*z[t,1]
                z[t,2]=.9*z[t-1,1]+.25*z[t,2]
            return z
        m=prediction_scores(record(),record())["conditional"]
        self.assertGreater(m[0,1],m[0,2])
        self.assertGreater(m[1,2],m[0,2])
        np.testing.assert_allclose(m,m.T)
        np.testing.assert_allclose(np.diag(m),0)

if __name__=="__main__":
    unittest.main()
