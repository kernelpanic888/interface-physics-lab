import unittest
import numpy as np
from src.window import phase_coherence,criteria

class WindowTests(unittest.TestCase):
    def test_coherence(self):
        t=np.arange(2000)*2*np.pi/100
        x=np.sin(t)
        self.assertAlmostEqual(phase_coherence(np.column_stack([x,x])),1,places=10)
        self.assertLess(phase_coherence(np.column_stack([x,-x])),1e-9)
    def test_criteria(self):
        ap={0:.1,5:.6,10:.7,50:.2,100:.3}
        s={5:.2,10:.3,50:.8,100:.9}
        self.assertTrue(criteria(ap,s)["passed"])
        ap[50]=ap[100]=.8
        self.assertFalse(criteria(ap,s)["passed"])
    def test_constant_channel_rejected(self):
        with self.assertRaises(ValueError):
            phase_coherence(np.ones((2000,2)))

if __name__=="__main__":
    unittest.main()
