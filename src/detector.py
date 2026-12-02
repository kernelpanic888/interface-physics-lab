"""Window scoring and calibration."""
import numpy as np

def windowed(x, window):
    n = len(x)//window
    if n < 1:
        raise ValueError("No complete windows")
    return x[:n*window].reshape(n,window,*x.shape[1:])

def rms_windows(residual, window):
    return np.sqrt(np.mean(windowed(residual, window)**2, axis=(1,2)))

def correlation_windows(x, window):
    scores = []
    for w in windowed(x,window):
        z = w-w.mean(axis=0)
        norms = np.linalg.norm(z,axis=0)
        z = z/np.maximum(norms,1e-12)
        c = z.T@z
        scores.append(np.abs(c[np.triu_indices(c.shape[0],1)]).mean())
    return np.asarray(scores)

def scores(model, x, window):
    return {"residual": rms_windows(model.residual(x)/model.error_scale,window),
            "persistence": rms_windows(np.diff(x,axis=0)[model.lag-1:]/model.scale,window),
            "correlation": correlation_windows(x[model.lag:],window)}

def threshold(scores, q=.95):
    return float(np.quantile(scores,q,method="higher"))
