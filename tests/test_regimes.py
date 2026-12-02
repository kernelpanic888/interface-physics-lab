import unittest
from src.regimes import contrasts, joint_decision, NETWORKS

class RegimeTests(unittest.TestCase):
    def test_strict_contrasts(self):
        self.assertTrue(contrasts({5:.7,20:.4,100:.6})["passed"])
        self.assertFalse(contrasts({5:.4,20:.4,100:.6})["passed"])
        self.assertFalse(contrasts({5:.7,20:.4,100:.3})["passed"])
    def test_joint_requires_all_networks(self):
        d={n:contrasts({5:.7,20:.4,100:.6}) for n in NETWORKS}
        self.assertEqual(joint_decision(d)["contrasts_passed"],8)
        d["R10"]=contrasts({5:.7,20:.4,100:.3})
        self.assertFalse(joint_decision(d)["passed"])
        self.assertEqual(joint_decision(d)["contrasts_passed"],7)
        del d["R7"]
        with self.assertRaises(ValueError):
            joint_decision(d)
