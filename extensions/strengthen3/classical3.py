"""Classical baseline-wander methods for addendum 2b. All work on the last axis of an array."""
from s3common import *  # noqa: F403
from scipy.interpolate import CubicSpline  # noqa: E402
from scipy.ndimage import median_filter  # noqa: E402

OFFSETS_MS = (60, 70, 80, 90, 100)
METHODS = ("FIR 0.67 Hz", "FIR 0.5 Hz", "Median", "Spline")
LP_FC = (1.0, 2.0)
_HP = {}


def fir_hp(x, fc):
    """rv.fir067 generalised to any cutoff and to arrays."""
    if fc not in _HP:
        _HP[fc] = firwin(1441, fc, window=("kaiser", 3.4), pass_zero="highpass", fs=FS)
    h = _HP[fc]
    P = len(h)
    x = np.asarray(x, float)
    s = np.pad(x, [(0, 0)] * (x.ndim - 1) + [(P, P)], mode="reflect")
    hh = h.reshape((1,) * (x.ndim - 1) + (-1,))
    f1 = fftconvolve(s, hh, mode="same", axes=-1)
    f2 = fftconvolve(f1[..., ::-1], hh, mode="same", axes=-1)[..., ::-1]
    return f2[..., P:P + x.shape[-1]]


def median_hp(x):
    """Row by row: scipy's 1-D path gives the same values as the n-D call, about 75 times faster."""
    x = np.asarray(x, float)
    med = lambda v, n: median_filter(v, size=n, mode="reflect")
    rows = x.reshape(-1, x.shape[-1])
    return np.stack([v - med(med(v, 73), 217) for v in rows]).reshape(x.shape)


def spline_hp(x, r_peaks, d_ms):
    x = np.atleast_2d(np.asarray(x, float))
    n = x.shape[-1]
    c = np.asarray(r_peaks, int) - round(d_ms * FS / 1000)
    c = np.unique(c[(c >= 3) & (c + 3 < n)])
    if len(c) < 2:
        return x - np.median(x, axis=-1, keepdims=True)
    anchors = x[:, c[:, None] + np.arange(-3, 4)].mean(-1)
    t = np.clip(np.arange(n), c[0], c[-1])
    if len(c) < 4:
        base = np.stack([np.interp(t, c, a) for a in anchors])
    else:
        base = CubicSpline(c, anchors, axis=-1)(t)
    return x - base


def classical_outputs(noisy, r_peaks, d_ms, lp=LP_FC):
    """noisy: (leads, T). Returns {(method, 'plain' | 'LP1' | 'LP2'): array}."""
    out = {("FIR 0.67 Hz", "plain"): fir_hp(noisy, .67), ("FIR 0.5 Hz", "plain"): fir_hp(noisy, .5),
           ("Median", "plain"): median_hp(noisy), ("Spline", "plain"): spline_hp(noisy, r_peaks, d_ms)}
    for m in METHODS:
        for fc in lp:
            out[m, f"LP{fc:g}"] = x_lp(noisy, out[m, "plain"], fc)
    return out
