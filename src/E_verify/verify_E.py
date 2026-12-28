#!/usr/bin/env python3
r"""RIGOROUS verification (exact integer fixed-point arithmetic, all gain quantities rounded UP, all loss
quantities rounded DOWN) of the class inequalities of the paper (Proposition E3).

Usage: verify_E.py r p_lo p_hi M mode [Ncap]   (optional Ncap: only N<=Ncap is checked)
        mode in {AK, KS};  p_lo,p_hi rationals;  M equal subintervals.

Certified statement per subinterval [p1,p2] (reported line by line): for every real p in [p1,p2], every integer N
with max(r+2, 2/p-1) <= N <= (p^{1-r}-p)/(1-p), and every class (D2c,D3c,D4c,D5c), the number
   Bcls(p,N,class) = max_g [rho g - L(g)] + h(rho) + sum_{j=3..r} High_j + Low
of Proposition E3 is negative.  Mode AK: bounds for a-wise s-intersecting families are alpha_b^s (2<=b<=a) and the
Ahlswede-Khachatrian/Filmus bound A_s(p) for b=2.  Mode KS: additionally sup_d mu_p(K_d(b,s)) for 3<=b<=a
(conditional on Kupavskii-Shubin, Theorem 1.1(i)).
Monotonicity used on [p1,p2]: rho<=q1/p1; rho>=q2/p2; alpha_b, A_s, mu_p(K_d), beta_j=1+rho zeta_j (j>=3) are
non-decreasing in p<=1/2, so their values/upper bounds at p2 are used; N_hi(p)<=N_hi(p1); N_lo >= ceil(2/p2-1).
Floats are used only to guess rational upper bounds for roots, which are then certified exactly."""
import sys, math
from fractions import Fraction as Fr
from math import comb
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # import explore.py from this directory
from explore import configs, configsQ, configsPair      # exact combinatorial enumeration only

B = 100; SC = 1 << B
def UP(x):   # Fraction -> int, ceil(x*SC)
    return -((-x.numerator * SC) // x.denominator)
def mul(a, b): return -((-a * b) >> B)       # ceil(a*b/SC) for a,b>=0

def root_upper(gamma, r):
    g = float(gamma); x = 1.0
    for _ in range(200000):
        y = 1 + g * x ** r
        if abs(y - x) < 1e-16: break
        x = y
    add = Fr(1, 10 ** 12)
    while True:
        c = Fr(x).limit_denominator(10 ** 15) + add
        if 1 + gamma * c ** r <= c: return c
        add *= 10; assert add < Fr(1, 100)

def alpha_upper(a, p):
    q = 1 - p
    if a == 2: return min(Fr(1), p / q)
    x = float(p)
    for _ in range(200000):
        y = float(p) + float(q) * x ** a
        if abs(y - x) < 1e-16: break
        x = y
    add = Fr(1, 10 ** 12)
    while True:
        c = Fr(x).limit_denominator(10 ** 15) + add
        if p + q * c ** a <= c and c < 1: return c
        add *= 10; assert add < Fr(1, 100)

def A_AK(s, p):
    if p >= Fr(1, 2): return Fr(1, 2)
    q = 1 - p; d = 0
    while p > Fr(d + 1, s + 2 * d + 1):
        d += 1
        if d > 60: return Fr(1, 2)      # A_s(p) <= p < 1/2 always (intersecting families); avoids huge sums near p=1/2
    return min(Fr(1, 2), sum(comb(s + 2 * d, i) * q ** i * p ** (s + 2 * d - i) for i in range(d + 1)))

def KS_sup(b, s, p):
    """upper bound for sup_{d>=0} mu_p'(K_d(b,s)) for all p'<=p (p<=1/2, b>=3): exact for d<=D0, Chernoff tail c^d beyond"""
    q = 1 - p
    c = b * q * (b * p / (b - 1)) ** (b - 1); assert c < 1
    best = Fr(0); d = 0; cd = Fr(1)
    while True:
        v = sum(comb(s + b * d, i) * q ** i * p ** (s + b * d - i) for i in range(d + 1))
        best = max(best, v)
        cd = cd * c           # c^{d+1} bounds mu(K_{d'}) for all d'>=d+1
        if cd <= best: return best
        d += 1; assert d < 5000

class Consts:
    def __init__(self, r, p1, p2, mode):
        self.r = r; q1, q2 = 1 - p1, 1 - p2
        self.rho_hi = UP(q1 / p1); rho_hi, rho_lo = q1 / p1, q2 / p2; assert rho_lo >= 1
        self.h = UP(2 * (rho_hi - 1) * min(1 / rho_lo ** 2, Fr(1, 2)) + min(1 / rho_lo ** 2, rho_hi ** 2 / 2))
        self.e = {j: UP(root_upper(q2 * p2 ** (j - 1), j) - 1) for j in range(3, r + 1)}   # rho*zeta_j <= e_j
        self.eps = self.e[r]
        al = {a: alpha_upper(a, p2) for a in range(2, r + 1)}
        self.zr = UP(al[r] ** r)
        self._bd = {}; self.al = al; self.p2 = p2; self.mode = mode
    def bd(self, a, s):
        """int upper bound (scaled) for the measure of a shifted upward closed a-wise s-intersecting family"""
        key = (a, s)
        if key not in self._bd:
            best = min([Fr(1)] + [self.al[b] ** s for b in range(2, a + 1)])
            best = min(best, A_AK(s, self.p2))
            if self.mode == 'KS':
                for b in range(3, a + 1): best = min(best, KS_sup(b, s, self.p2))
            self._bd[key] = UP(best)
        return self._bd[key]

def levels(e, Dk, L):
    """offset coordinates o=N-x, 0..L.  returns T2 with T2[o] = sum over tails above offset o"""
    D3, D4, D5 = Dk
    b = SC + e
    T4 = [SC] * (L + 1)
    for o in range(1, L + 1): T4[o] = mul(T4[o - 1], b) if o <= D5 else T4[o - 1]
    T3 = [SC] * (L + 1); acc = 0
    for o in range(0, L + 1):
        T3[o] = SC + mul(e, acc)
        if o <= D4 - 1: acc += T4[o]
    T2 = [SC] * (L + 1); acc = 0
    for o in range(0, L + 1):
        T2[o] = SC + mul(e, acc)
        if o <= D3 - 1: acc += T3[o]
    return T2

def classes(r):
    for D2 in range(1, r + 1):
        for D3 in range(0, D2 + 1):
            for D4 in range(0, D3 + 1):
                for D5 in range(0, min(D4, 1) + 1):
                    yield (D2, D3, D4, D5)

def class_data(r, c, Dt):
    """N-independent data of a class"""
    def gbound(ioff):
        best = SC
        for (sigma, amax) in configs(r, Dt, ioff):
            if sigma >= 1 and amax >= 2: best = min(best, c.bd(amax, sigma))
        return best
    lb_low = SC - gbound(-1)
    lb_top = [SC - gbound(e) for e in range(r, 1, -1)]
    sQ = configsQ(r, Dt); gmax = SC
    for a0 in range(2, sQ + 2): gmax = min(gmax, c.bd(a0, sQ + a0))
    w2 = {}
    for yoff in list(range(0, r + 1)) + [-1]:
        best = c.zr
        for (sigma, extra) in configsPair(r, Dt, yoff):
            for a0 in range(1, sigma + 2):
                if a0 + extra >= 2: best = min(best, c.bd(a0 + extra, sigma + a0))
        w2[yoff] = min(c.eps, mul(c.rho_hi, best))
    D2, D3, D4, D5 = Dt
    # high patterns, j=3..r : offsets o<j, o<=D2-1
    C = c.h
    for j in range(3, r + 1):
        T = levels(c.e[j], (D3, D4, r if D5 else 0), r)
        C += sum(mul(c.e[j], T[o]) for o in range(0, min(j, D2)))
    return lb_low, lb_top, gmax, w2, C

def evaluate(r, c, N, Dt, cd):
    lb_low, lb_top, gmax, w2, C = cd
    t = N - r
    lbs = [lb_low] * (t - 1) + lb_top
    half = SC // 2
    A = [x for x in lbs if x >= half]; nB = len(lbs) - len(A); Bl = [x for x in lbs if x < half]
    def L(g):
        v = sum(max(x, g) for x in A)
        if nB >= 2: return v + nB * max(half, g)
        return v + sum(max(x, g) for x in Bl)
    cands = set([0, half, gmax] + lbs); cands = [g for g in cands if g <= gmax]
    core = max(mul(c.rho_hi, g) - L(g) for g in cands)
    D2, D3, D4, D5 = Dt; cap = r
    G = [N - 1 if D2 == cap else D2, N - 2 if D3 == cap else D3, N - 3 if D4 == cap else D4, N - 4 if D5 >= 1 else 0]
    for k in range(1, 4): G[k] = max(0, min(G[k], G[k - 1]))
    T2 = levels(c.eps, (G[1], G[2], G[3]), N)
    low = 0
    for o in range(0, G[0]):
        cnt = min(t - 1, N - o - 1)
        if cnt <= 0: continue
        low += cnt * (w2[o if o <= r else -1] + mul(c.eps, T2[o] - SC))
    return core + C + low

def main():
    r = int(sys.argv[1]); p_lo = Fr(sys.argv[2]); p_hi = Fr(sys.argv[3]); M = int(sys.argv[4]); mode = sys.argv[5]
    Ncap = int(sys.argv[6]) if len(sys.argv) > 6 else None
    assert mode in ('AK', 'KS') and 0 < p_lo < p_hi <= Fr(1, 2) and r in (4, 5)
    allok = True; gworst = None
    for i in range(M):
        p1 = p_lo + (p_hi - p_lo) * i / M; p2 = p_lo + (p_hi - p_lo) * (i + 1) / M
        q1 = 1 - p1
        Nhi = (p1 ** (1 - r) - p1) / q1; Nhi = Nhi.numerator // Nhi.denominator
        x = 2 / p2 - 1; Nlo = max(r + 2, -((-x.numerator) // x.denominator))
        if Ncap is not None: Nhi = min(Nhi, Ncap)
        c = Consts(r, p1, p2, mode)
        worst = None
        cds = {Dt: class_data(r, c, Dt) for Dt in classes(r)}
        for N in range(Nlo, Nhi + 1):
            for Dt in cds:
                v = evaluate(r, c, N, Dt, cds[Dt])
                if worst is None or v > worst[0]: worst = (v, N, Dt)
        if worst is None:
            print("[%s,%s] no admissible N" % (p1, p2)); continue
        ok = worst[0] < 0; allok &= ok
        if gworst is None or worst[0] > gworst[0]: gworst = worst + (p1, p2)
        print("[%s,%s] N=%d..%d  max=%.5f at N=%d class=%s  %s" % (p1, p2, Nlo, Nhi, worst[0] / SC, worst[1], worst[2], "OK" if ok else "NOT VERIFIED"), flush=True)
    if Ncap is not None: print("ONLY N <= %d CHECKED" % Ncap)
    print("r=%d mode=%s p in [%s,%s], %d subintervals: %s; largest certified value %.5f at N=%d class=%s on [%s,%s]" % (
        r, mode, p_lo, p_hi, M, "ALL VERIFIED (B<0)" if allok else "SOME NOT VERIFIED", gworst[0] / SC, gworst[1], gworst[2], gworst[3], gworst[4]))
if __name__ == "__main__": main()
