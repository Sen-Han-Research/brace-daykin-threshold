#!/usr/bin/env python3
r"""RIGOROUS (exact rational arithmetic) verification of the case inequalities B_1,B_2,B_3 < 0 of the paper.

Usage: verify.py r p_lo p_hi M        (p_lo, p_hi rationals like 1/5; M = number of equal subintervals)

Certified statement.  For every real p in [p_lo,p_hi] (subset of [1/5,1/2]) and every integer N with
max(r+2, 2/p-1) <= N <= (p^{1-r}-p)/(1-p)   [i.e. t=N-r>=2, p>=2/(N+1) and p^{r-1}(N(1-p)+p) <= 1]
the three numbers B_1(p,N), B_2(p,N), B_3(p,N) of the case analysis (Proposition "cases" of the paper) are negative.

Method.  On a subinterval [p1,p2] every p-dependent constant is replaced by a rational upper bound valid on the
whole subinterval (monotonicity in p):
  rho=q/p <= q1/p1, rho >= q2/p2;  gamma=q p^{r-1} <= gamma(p2);  beta (least root of x=1+gamma x^r) <= bt where
  bt is a rational with 1+gamma(p2) bt^r <= bt (checked exactly);  alpha_a <= x_a with p2+q2 x_a^a <= x_a (checked
  exactly);  T_j <= b_j^j-1 with 1+q2 p2^{j-1} b_j^j <= b_j (checked exactly);  h(rho) by its interval bound.
With these constants each B_k is a convex function of the integer N (B_1 linear; second differences of B_2, B_3
are eps*bt^d3 > 0 and bt^N (bt-1) > 0), so it is enough to check N=N_lo:=max(r+2,ceil(2/p2-1)) (<= every admissible N on the subinterval) and N=N_hi(p1) = floor((p1^{1-r}-p1)/q1),
which is >= N_hi(p) for p>=p1.  Powers bt^N are rounded UP.
Floats are used only to guess the rational upper bounds, which are then verified exactly.
"""
import sys, math
from fractions import Fraction as Fr

BITS = 96
def up(x):
    """smallest multiple of 2^-BITS that is >= x"""
    n = x.numerator * (1 << BITS); d = x.denominator
    return Fr(-((-n) // d), 1 << BITS)

def root_upper(gamma, r):
    """rational x >= least root of x = 1 + gamma x^r  (verified: 1+gamma x^r <= x and x close to the root)"""
    g = float(gamma); x = 1.0
    for _ in range(100000):
        y = 1 + g * x ** r
        if abs(y - x) < 1e-16: break
        x = y
    add = Fr(1, 10 ** 12)
    while True:
        c = up(Fr(x) + add)
        if 1 + gamma * c ** r <= c: return c
        add *= 10
        assert add < Fr(1, 100), "no root found"

def alpha_upper(a, p):
    """rational x >= alpha_a(p), the least root of x = p + q x^a in (0,1]"""
    q = 1 - p
    if a == 2:
        assert p <= Fr(1, 2); return p / q
    x = float(p)
    for _ in range(100000):
        y = float(p) + float(q) * x ** a
        if abs(y - x) < 1e-16: break
        x = y
    add = Fr(1, 10 ** 12)
    while True:
        c = up(Fr(x) + add)
        if p + q * c ** a <= c and c < 1: return c
        add *= 10
        assert add < Fr(1, 100)

def pow_up(x, n):
    """upper bound for x^n (x>0), rounding up after each multiplication"""
    res = Fr(1); base = x
    while n:
        if n & 1: res = up(res * base)
        n >>= 1
        if n: base = up(base * base)
    return res

def params(r):
    """(d1, d3) and the exponents used for kappa"""
    if r >= 6: return dict(d1=6, d3=6, pairs_sigma=3, triples_sigma=4)
    if r == 5: return dict(d1=4, d3=6, pairs_sigma=2, triples_sigma=3)
    raise ValueError

def constants(r, p1, p2):
    q1, q2 = 1 - p1, 1 - p2
    rho_hi, rho_lo = q1 / p1, q2 / p2
    assert rho_lo >= 1
    h = 2 * (rho_hi - 1) * min(1 / rho_lo ** 2, Fr(1, 2)) + min(1 / rho_lo ** 2, rho_hi ** 2 / 2)
    C = h
    for j in range(3, r + 1):
        C += root_upper(q2 * p2 ** (j - 1), j) ** j - 1
    bt = root_upper(q2 * p2 ** (r - 1), r)
    al = {a: alpha_upper(a, p2) for a in (2, 3, 4)}
    P = params(r)
    s2, s3 = P['pairs_sigma'], P['triples_sigma']
    k2 = min(al[a] ** s2 for a in range(2, s2 + 1))          # a-wise sigma-intersecting, 2<=a<=sigma
    k3 = min(al[a] ** s3 for a in range(2, min(s3, 4) + 1))
    kQ = min(al[2] ** 4, al[3] ** 5)                        # Q={N-1,N}, two pairs: sigma=2, a in {2,3}, s=2+a
    return dict(rho_hi=rho_hi, C=C, bt=bt, k2=k2, k3=k3, kQ=kQ, d1=P['d1'], d3=P['d3'])

def B_values(r, c, N):
    bt = c['bt']; eps = bt - 1
    B1 = (c['rho_hi'] - (N - 2)) / 2 + c['C'] + (N - 1 - r) * (bt ** c['d1'] - 1)
    S = Fr((N - 1) * N, 2) - Fr(r * (r + 1), 2)
    B2 = c['rho_hi'] * c['kQ'] + c['C'] + eps * bt ** c['d3'] * S - (N - 2) * (1 - c['k2'])
    G = (pow_up(bt, N) - bt ** (r + 1)) / eps - (N - 1 - r)
    B3 = c['rho_hi'] * c['kQ'] + c['C'] + G - (N - 2) * (1 - c['k3'])
    return B1, B2, B3

def main():
    r = int(sys.argv[1]); p_lo = Fr(sys.argv[2]); p_hi = Fr(sys.argv[3]); M = int(sys.argv[4])
    assert Fr(1, 5) <= p_lo < p_hi <= Fr(1, 2)
    P = params(r); assert P['d1'] <= r + 1 and P['d3'] <= r + 1
    worst = [(-10 ** 9, None)] * 3
    ok = True
    for i in range(M):
        p1 = p_lo + (p_hi - p_lo) * i / M; p2 = p_lo + (p_hi - p_lo) * (i + 1) / M
        q1 = 1 - p1
        Nhi = (p1 ** (1 - r) - p1) / q1
        Nhi = Nhi.numerator // Nhi.denominator
        if Nhi < r + 2: continue
        c = constants(r, p1, p2)
        assert c['rho_hi'] < r            # so that rho < N-2 for all N >= r+2 (used in Case 1)
        # p >= 2/(N+1) may be assumed (weighted Ahlswede-Khachatrian step), i.e. N >= 2/p - 1 >= 2/p2 - 1
        x = 2 / p2 - 1
        Nlo = max(r + 2, -((-x.numerator) // x.denominator))
        if Nhi < Nlo: continue
        for N in sorted({Nlo, Nhi}):
            vals = B_values(r, c, N)
            for k in range(3):
                if vals[k] > worst[k][0]: worst[k] = (vals[k], (float(p1), float(p2), N))
                if vals[k] >= 0:
                    ok = False
                    print("NOT VERIFIED: r=%d case %d on [%s,%s], N=%d: %.5f" % (r, k + 1, p1, p2, N, float(vals[k])))
    print("r=%d, p in [%s,%s], %d subintervals: %s" % (r, p_lo, p_hi, M, "ALL THREE CASES VERIFIED (B_k<0)" if ok else "FAILED"))
    for k in range(3):
        print("   max of the certified upper bound for B_%d: %.5f  at (p1,p2,N)=%s" % (k + 1, float(worst[k][0]), worst[k][1]))
    return ok

if __name__ == "__main__":
    sys.exit(0 if main() else 1)
