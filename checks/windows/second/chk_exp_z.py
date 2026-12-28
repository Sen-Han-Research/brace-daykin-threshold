import sys, random, numpy as np
sys.argv = [sys.argv[0], "4.8125", "0.0001", "128", "0.1", "3.6", "1.005"]
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', 'src'))
import reg2D as R
from mpmath import mp, mpf, exp, log
mp.dps = 40
random.seed(3)
xs = np.array([random.uniform(-12, 12) for _ in range(20000)] + [random.uniform(-1e-3, 1e-3) for _ in range(5000)] + [0.0, -0.0, 1e-300, -1e-300])
e = R.exp_up(xs)
bad = 0; mn = 1e9; mx = 0
for x, v in zip(xs, e):
    rel = mpf(float(v)) / exp(mpf(float(x))) - 1
    if rel < 0: bad += 1
    mn = min(mn, float(rel)); mx = max(mx, float(rel))
print("exp_up: %d samples, below-true count=%d, rel excess in [%.3e, %.3e]" % (len(xs), bad, mn, mx))
def z(c):
    if c <= 1: return mpf(1)
    lo, hi = mpf(0), 1 - log(c) / c
    for _ in range(140):
        mid = (lo + hi) / 2
        if exp(-c * (1 - mid)) - mid < 0: hi = mid
        else: lo = mid
    return lo
cs = np.array([random.uniform(0, 9.3) for _ in range(4000)] + [1.0, 1.0001, 1 + 1 / 8192, 2.0])
zu = R.Zup(cs); bad = 0; mxd = 0
for c, v in zip(cs, zu):
    t = z(mpf(float(c)) - mpf("1.2e-10"))
    if mpf(float(v)) < t: bad += 1
    mxd = max(mxd, float(mpf(float(v)) - t))
print("Zup: %d samples, below z(c-1.2e-10) count=%d, max excess %.3e ; KAPPA=%r >= %s" % (len(cs), bad, mxd, R.KAPPA, 1 / (1 - mpf(R.Q0)) ** 2))
print("Q0 double > 1e-4 exactly:", mpf(R.Q0) > mpf(1) / 10000, " M=", R.M, " H*M==C:", R.M * R.H == R.C)
