# Table 8 rows by independent enumeration (shifted families), plus derived rows (5,5),(6,5) via Prop 8.1
from fractions import Fraction as Fr
from enumlib import *
import time, sys
def pieces(P, n):
    seq = []
    K = 4000
    for k in range(1, K):
        p = Fr(k, K); x = (1 - p) / p
        best = max(P, key=lambda f: evalf(f, x))
        if not seq or seq[-1][0] != best: seq.append((best, float(p)))
    return seq
def switch(f, g):
    lo, hi = 1e-9, 1 - 1e-9
    h = lambda p: evalf(f, (1 - p) / p) - evalf(g, (1 - p) / p)
    # f better for small p, g for large p: find sign change by scanning then bisect
    import math
    prev = None; pts = []
    N = 20000
    for k in range(1, N):
        p = k / N; v = h(p)
        if prev is not None and (prev[1] > 0) != (v > 0):
            a, b = prev[0], p
            for _ in range(60):
                m = (a + b) / 2
                if (h(m) > 0) == (h(a) > 0): a = m
                else: b = m
            pts.append(a)
        prev = (p, v)
    return pts
store = {}
for (r, s) in [(3, 4), (4, 4), (3, 5)] + ([(4, 5)] if len(sys.argv) > 1 else []):
    n = r + s; t0 = time.time()
    out, cnt = enum_complexes(n, r, 1, shifted=True, maxsize=s)
    P = pareto(out.keys()); store[(r, s)] = P
    seq = pieces(P, n)
    print("(r,s)=(%d,%d) n=%d: %d shifted non-trivial r-wise intersecting families (%.0fs)" % (r, s, n, cnt, time.time() - t0))
    for i, (f, p0) in enumerate(seq):
        assert f[0] == 1 and f[1] == n
        print("    piece (P-1-nx)/x^2 coefficients:", list(f[2:s + 1]), end="")
        if i + 1 < len(seq): print("   switch at p = %.5f" % switch(f, seq[i + 1][0])[0])
        else: print()
    sys.stdout.flush()
