import unittest
import numpy as np
from src.conditioning import design,svd_fit,zero_scores
from src.spectroscopy import conditional_variant
class ConditioningTests(unittest.TestCase):
    def test_svd_ridge_and_gram(self):
        rng=np.random.default_rng(123);tr=rng.normal(size=(500,4));te=rng.normal(size=(400,4));a,b,c,d=design(tr,te)
        for ridge in (0,1e-6,.01,1):
            w=svd_fit(a,b,ridge); direct=np.linalg.lstsq(np.vstack([a,np.sqrt(len(a)*ridge)*np.eye(a.shape[1])]),np.vstack([b,np.zeros((a.shape[1],b.shape[1]))]),rcond=1e-12)[0]
            np.testing.assert_allclose(c@w,c@direct,atol=1e-10)
            g=a.T@a/len(a);h=a.T@b/len(a);gt=c.T@c/len(c);ht=c.T@d/len(c)
            np.testing.assert_allclose(np.mean((d-c@w)**2,0),np.mean(d*d,0)-2*np.sum(w*ht,0)+np.sum(w*(gt@w),0),atol=1e-12)
        np.testing.assert_allclose(zero_scores(a,b,c,d),conditional_variant(tr,te,2,0),atol=1e-10)
    def test_singular_design(self):
        rng=np.random.default_rng(12);x=rng.normal(size=(200,2));x=np.column_stack([x,x]);a,b,c,d=design(x,x)
        self.assertTrue(np.isfinite(svd_fit(a,b,0)).all());self.assertTrue(np.isfinite(zero_scores(a,b,c,d)).all())
