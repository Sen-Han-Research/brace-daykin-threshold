"""Rigorous arithmetic kernel for verify2 (independent second implementation).

Model: IEEE-754 binary64, round-to-nearest for + - * / (numpy elementwise).
Every bound is obtained by one float operation followed by one step of
np.nextafter in the safe direction ("up"/"dn"); since the float result of a
single operation is within half an ulp of the exact one, the stepped value is a
rigorous bound.  exp is NOT taken from libm: it is evaluated from a table of
enclosures of e^{-k/64} (computed once with mpmath.iv at 120 bits) and a Taylor
polynomial with an a-priori remainder/rounding bound.  log / log1p values from
libm are used only as CANDIDATES and are certified a posteriori with the
rigorous exp (an upper bound L of ln x is accepted only if exp_lo(L) >= x).
Sums are exact (math.fsum is correctly rounded) and then stepped outward.
"""
import numpy as np, math, os
INF = np.inf

def up(x): return np.nextafter(x, INF)
def dn(x): return np.nextafter(x, -INF)

KMAX = 64 * 700
_tab = os.path.join(os.path.dirname(os.path.abspath(__file__)), "exptab.npz")

def _build():
    from mpmath import iv, mpf
    iv.prec = 120
    lo = np.empty(KMAX + 1); hi = np.empty(KMAX + 1)
    for k in range(KMAX + 1):
        e = iv.exp(-iv.mpf(k) / 64)
        # float() of an mpf rounds to nearest; one extra step outward makes it a bound
        lo[k] = np.nextafter(float(mpf(e.a)), -INF)
        hi[k] = np.nextafter(float(mpf(e.b)), INF)
    np.savez(_tab, lo=lo, hi=hi)

if not os.path.exists(_tab):
    _build()
_d = np.load(_tab)
TLO = _d["lo"]; THI = _d["hi"]
assert TLO[0] < 1.0 < THI[0] and np.all(TLO > 0) and np.all(TLO < THI)

_C = [1.0, 1.0, 1 / 2, 1 / 6, 1 / 24, 1 / 120, 1 / 720, 1 / 5040]
PAD = 4e-15   # > truncation(0) + rounding (< 2e-15, see README) of the Horner evaluation

def _split(x):
    """x <= 0 (array).  Returns k (int), r with x = -k/64 + r exactly, r in (-1/64,0],
    and mask 'far' where x < -KMAX/64 (then k=KMAX, r=0)."""
    x = np.asarray(x, dtype=np.float64)
    assert np.all(x <= 0.0), "exp argument must be <= 0"
    t = -x * 64.0                      # exact (power of two), may be +inf
    far = t >= KMAX + 1
    k = np.where(far, KMAX, np.floor(np.where(far, 0.0, t))).astype(np.int64)
    r = np.where(far, 0.0, x + k / 64.0)   # exact by Sterbenz (k>=1) / trivially (k=0)
    assert np.all((r <= 0.0) & (r > -1 / 64))
    return k, r, far

def exp_up(x):
    """upper bound of e^x for x <= 0"""
    k, r, far = _split(x)
    h = _C[6]
    for c in (_C[5], _C[4], _C[3], _C[2], _C[1], _C[0]):
        h = h * r + c                  # degree 6 (even): >= e^r for r <= 0
    return up(THI[k] * (h + PAD))

def exp_lo(x):
    """lower bound of e^x for x <= 0 (0 if x < -700)"""
    k, r, far = _split(x)
    h = _C[7]
    for c in (_C[6], _C[5], _C[4], _C[3], _C[2], _C[1], _C[0]):
        h = h * r + c                  # degree 7 (odd): <= e^r for r <= 0
    v = dn(TLO[k] * (h - PAD))
    return np.where(far, 0.0, np.maximum(v, 0.0))

def exp_up_pos(x):
    """upper bound of e^x for x >= 0 (inf if x > 700)"""
    x = np.asarray(x, dtype=np.float64)
    assert np.all(x >= 0.0)
    l = exp_lo(-x)
    with np.errstate(divide="ignore"):
        return up(1.0 / l)

def exp_lo_pos(x):
    x = np.asarray(x, dtype=np.float64)
    assert np.all(x >= 0.0)
    return dn(1.0 / exp_up(-x))

def ln_up(x):
    """certified upper bound (<= 0) of ln x for 0 < x <= 1"""
    x = np.asarray(x, dtype=np.float64)
    assert np.all((x > 0) & (x <= 1.0))
    L = np.minimum(np.log(x) + 3e-14, 0.0)
    bad = exp_lo(L) < x
    if np.any(bad):
        L = np.where(bad, np.minimum(np.log(x) + 1e-11, 0.0), L)
        bad = exp_lo(L) < x
        L = np.where(bad, 0.0, L)      # 0 is always valid
    return L

def log1p_up(u):
    """certified upper bound (>= 0) of ln(1+u) for u >= 0"""
    u = np.asarray(u, dtype=np.float64)
    assert np.all(u >= 0)
    c = np.log1p(u) + 3e-14
    ok = exp_lo_pos(c) >= up(1.0 + u)
    c = np.where(ok, c, INF)
    return np.minimum(c, u)            # ln(1+u) <= u always

def sum_up(a):
    return float(np.nextafter(math.fsum(a), INF))
def sum_dn(a):
    return float(np.nextafter(math.fsum(a), -INF))
