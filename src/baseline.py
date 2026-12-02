"""Independent, per-channel autoregression; no cross-channel features."""
import numpy as np

def lagged(x, lag):
    x = np.asarray(x, dtype=float)
    if x.ndim != 2 or lag < 1 or len(x) <= lag or not np.isfinite(x).all():
        raise ValueError("Expected finite time-by-channel matrix longer than lag")
    return np.stack([x[lag-i-1:len(x)-i-1] for i in range(lag)], axis=-1), x[lag:]

class AutonomousModel:
    def __init__(self, lag=8, ridge=0.01):
        self.lag, self.ridge = lag, ridge

    def _design(self, z):
        x, y = lagged(z, self.lag)
        return np.concatenate([np.ones((*x.shape[:2], 1)), x, x*x], axis=-1), y

    def fit(self, x):
        x = np.asarray(x, dtype=float)
        self.mean = x.mean(axis=0)
        self.scale = np.maximum(x.std(axis=0), 1e-12)
        z = (x-self.mean)/self.scale
        X, y = self._design(z)
        penalty = np.eye(X.shape[-1])*self.ridge
        penalty[0, 0] = 0
        self.weights = np.stack([
            np.linalg.solve(a.T@a/len(a)+penalty, a.T@b/len(a))
            for a, b in zip(X.transpose(1,0,2), y.T)
        ])
        self.error_scale = np.maximum(np.sqrt(np.mean(self.residual(x)**2, axis=0)), 1e-12)
        return self

    def residual(self, x):
        z = (np.asarray(x, dtype=float)-self.mean)/self.scale
        X, y = self._design(z)
        return y-np.einsum("tcf,cf->tc", X, self.weights)
