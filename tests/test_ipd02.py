import unittest
import numpy as np
from src.evaluate2 import two_sided, cross_gain, all_scores
from src.baseline import AutonomousModel

class IPD02Tests(unittest.TestCase):
    def test_symmetric_log(self):
        np.testing.assert_allclose(two_sided(np.array([.5,1.,2.])),[np.log(2),0,np.log(2)])
    def test_cross_predictable_signal(self):
        rng=np.random.default_rng(42)
        x=rng.normal(size=(4000,2))
        x[1:,1]=x[:-1,0]+.1*x[1:,1]
        self.assertGreater(np.median(cross_gain(x,100)),.2)
    def test_independent_signal(self):
        rng=np.random.default_rng(43)
        x=rng.normal(size=(4000,2))
        self.assertLess(abs(np.median(cross_gain(x,100))),.1)
    def test_window_alignment(self):
        x=np.random.default_rng(44).normal(size=(4000,3))
        m=AutonomousModel().fit(x)
        s=all_scores(m,x)
        self.assertEqual({len(v) for v in s.values()},{3})
        self.assertTrue(all(np.isfinite(v).all() for v in s.values()))

if __name__=="__main__":
    unittest.main()
