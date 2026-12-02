import unittest
import numpy as np
from src.baseline import AutonomousModel, lagged
from src.detector import rms_windows, scores, threshold

class DetectorTests(unittest.TestCase):
    def test_lags(self):
        x=np.arange(20).reshape(10,2)
        X,y=lagged(x,2)
        np.testing.assert_array_equal(X[0,:,0],x[1])
        np.testing.assert_array_equal(y[0],x[2])

    def test_zero_and_shift(self):
        self.assertTrue(np.all(rms_windows(np.zeros((20,2)),5)==0))
        self.assertTrue(np.all(rms_windows(np.ones((20,2))*3,5)==3))

    def test_no_cross_channel_features(self):
        rng=np.random.default_rng(42)
        x=rng.normal(size=(1000,3))
        m=AutonomousModel().fit(x)
        changed=x.copy()
        changed[:,1]+=10
        np.testing.assert_allclose(m.residual(x)[:,0],m.residual(changed)[:,0])
        self.assertEqual(len(scores(m,x,100)["residual"]),9)

    def test_threshold(self):
        self.assertEqual(threshold(np.arange(10),.5),5)

if __name__=="__main__":
    unittest.main()
