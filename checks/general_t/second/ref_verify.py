#!/usr/bin/env python3
"""Independent exact-rational certification of B_1,B_2,B_3<0 (Lemma 5 / Lemma numer), written from
the mathematical statement of Proposition 4.  Roots are enclosed by exact bisection (no float guesses).
Usage: ref_verify.py r p_lo p_hi M [allN]     allN=1: additionally evaluate EVERY integer N in [N_lo,N_hi]
(exact, so the convexity-in-N reduction is not relied upon)."""
import sys
from fractions import Fraction as Fr
G = 1 << 70
def rup(x):  # round up to grid
    return Fr(-((-x.numerator * G) // x.denominator), G)
def least_root_upper(f, lo, hi):
    """f convex, f(lo)>0, f(hi)<=0: returns c on the grid with f(c)<=0, c - root < 2^-60"""
    assert f(lo) > 0 and f(hi) <= 0
    while hi - lo > Fr(1, 1 << 60):
        mid = rup((lo + hi) / 2)
        if not (lo < mid < hi): break
        if f(mid) <= 0: hi = mid
        else: lo = mid
    return hi
def beta_up(gam, j):
    f = lambda y: 1 + gam * y ** j - y
    hi = 1 + gam
    while f(hi) > 0:
        hi = 1 + (hi - 1) * Fr(5, 4); assert hi < 3
    return least_root_upper(f, Fr(1), hi)
def alpha_up(a, p):
    q = 1 - p
    if a == 2: return p / q
    f = lambda x: p + q * x ** a - x
    hi = Fr(99, 100); assert f(hi) <= 0
    return least_root_upper(f, Fr(0), hi)
def consts(r, p1, p2):
    q1, q2 = 1 - p1, 1 - p2
    rho_hi, rho_lo = q1 / p1, q2 / p2
    assert rho_lo >= 1 and rho_hi < r          # rho < N-2 for N>=r+2
    m = min(1 / rho_lo ** 2, Fr(1, 2))
    h = 2 * (rho_hi - 1) * m + min(1 / rho_lo ** 2, rho_hi ** 2 / 2)
    C = h + sum(rup(beta_up(q2 * p2 ** (j - 1), j) ** j) - 1 for j in range(3, r + 1))
    b = beta_up(q2 * p2 ** (r - 1), r)
    a2, a3, a4 = (alpha_up(a, p2) for a in (2, 3, 4))
    if r == 5: d1, k2, k3 = 4, a2 ** 2, min(a2 ** 3, a3 ** 3)
    else:      d1, k2, k3 = 6, min(a2 ** 3, a3 ** 3), min(a2 ** 4, a3 ** 4, a4 ** 4)
    kQ = min(a2 ** 4, a3 ** 5)
    return rho_hi, C, b, d1, k2, k3, kQ
def run(r, p_lo, p_hi, M, allN):
    worst = [None] * 3; ok = True; cnt = 0
    for i in range(M):
        p1 = p_lo + (p_hi - p_lo) * i / M; p2 = p_lo + (p_hi - p_lo) * (i + 1) / M
        x = (p1 ** (1 - r) - p1) / (1 - p1); Nhi = x.numerator // x.denominator
        y = 2 / p2 - 1; Nlo = max(r + 2, -((-y.numerator) // y.denominator))
        if Nhi < Nlo: continue
        rho, C, b, d1, k2, k3, kQ = consts(r, p1, p2)
        e = b - 1; b6 = rup(b ** 6); bd = rup(b ** d1)
        Ns = range(Nlo, Nhi + 1) if allN else sorted({Nlo, Nhi})
        # running sum for B_3:  sum_{j=r+1}^{N-1} (b^j - 1), accumulated term by term (rounded up)
        pw = rup(b ** (r + 1)); acc = Fr(0); cur = r + 1      # acc = sum_{j=r+1}^{cur-1}(b^j-1), pw=b^cur
        for N in Ns:
            if allN:
                while cur < N: acc += pw - 1; pw = rup(pw * b); cur += 1
                S3 = acc
            else:
                S3 = sum((rup(b ** j) - 1 for j in range(r + 1, N)), Fr(0)) if N < 400 else rup((rup(b ** N) - b ** (r + 1)) / e) - (N - 1 - r)
            B1 = (rho - (N - 2)) / 2 + C + (N - 1 - r) * (bd - 1)
            B2 = rho * kQ + C + e * b6 * sum(range(r + 1, N)) - (N - 2) * (1 - k2)
            B3 = rho * kQ + C + S3 - (N - 2) * (1 - k3)
            cnt += 1
            for k, v in enumerate((B1, B2, B3)):
                if worst[k] is None or v > worst[k][0]: worst[k] = (v, float(p1), float(p2), N)
                if v >= 0: ok = False; print("FAIL case", k + 1, float(p1), float(p2), N, float(v))
    print("r=%d p in [%s,%s] M=%d allN=%d: %s  (%d (interval,N) evaluations)" % (r, p_lo, p_hi, M, allN, "ALL NEGATIVE" if ok else "FAILED", cnt))
    for k in range(3): print("   max certified B_%d = %.5f at p in [%.6f,%.6f], N=%d" % ((k + 1, float(worst[k][0])) + worst[k][1:]))
if __name__ == "__main__":
    run(int(sys.argv[1]), Fr(sys.argv[2]), Fr(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]) if len(sys.argv) > 5 else 0)
