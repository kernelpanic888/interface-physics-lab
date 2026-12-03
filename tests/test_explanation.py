import numpy as np
from src.explanation import fit_scores, temporal_design, toy

def test_direct_gram_complete_scores():
    rng=np.random.default_rng(42); tr=rng.normal(size=(400,5)); te=rng.normal(size=(400,5)); abcd=temporal_design(tr,te,count=200)
    q,m=fit_scores(*abcd,[1e-6,.01]); qg,mg=fit_scores(*abcd,[1e-6,.01],gram=True)
    np.testing.assert_allclose(q,qg,atol=1e-12); np.testing.assert_allclose(m,mg,atol=1e-12)

def test_toy_independent_and_reproducible():
    adj,x,z=toy(1,.5); _,y,_=toy(1,.5)
    np.testing.assert_array_equal(x,y); assert not np.array_equal(x[0],x[1]); assert adj.sum()==8

def test_horizon_and_group_order():
    x=(np.arange(400.)**2)[:,None]*np.ones((1,2)); a,b,c,d=temporal_design(x,x,h=5,g=1,count=100)
    assert a.shape==(100,4); assert len(c)==380
    np.testing.assert_allclose(c[:,0],c[:,2])
    idx=160+np.arange(100); ti=np.arange(20,400); scale=x.std(0)[0]
    expected=((x[ti-6,0]-x[ti-5,0])-(x[idx-6,0]-x[idx-5,0]).mean())/scale
    np.testing.assert_allclose(c[:,1]-c[:,0],expected,atol=1e-14)
