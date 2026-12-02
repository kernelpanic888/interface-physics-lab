import unittest
import numpy as np
from src.spectroscopy import conditional_variant, band_decision, INDICES, BANDS
from src.topology import prediction_scores

class SpectroscopyTests(unittest.TestCase):
    def test_canonical_equivalence(self):
        rng=np.random.default_rng(42)
        train=rng.normal(size=(500,5))
        test=rng.normal(size=(400,5))
        np.testing.assert_allclose(conditional_variant(train,test,2,.01),
                                   prediction_scores(train,test)["conditional"],atol=1e-12,rtol=1e-10)
    def test_other_lags(self):
        rng=np.random.default_rng(19)
        x=rng.normal(size=(300,4))
        for lag,ridge in ((1,.01),(4,.01),(2,.001)):
            q=conditional_variant(x[:150],x[150:],lag,ridge)
            self.assertTrue(np.isfinite(q).all())
            np.testing.assert_allclose(q,q.T)
            np.testing.assert_allclose(np.diag(q),0)
    def test_band_decision(self):
        d={i:.5 for i in INDICES}
        self.assertFalse(band_decision(d)["passed"])
        for i in BANDS["weak"]+BANDS["strong"]:
            d[i]=.7
        self.assertTrue(band_decision(d)["passed"])
        del d[0]
        with self.assertRaises(ValueError):
            band_decision(d)
