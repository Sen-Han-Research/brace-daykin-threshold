#!/usr/bin/env python3
"""Exact rational check of every numerical constant in the hand proof of Lemma G (r=4, p<=1/5).
exp is bounded by Taylor polynomials with explicit remainder; nothing is floating point."""
from fractions import Fraction as Fr
def exp_hi(x, K=30):      # upper bound for e^x, 0<=x<2: partial sum + x^K/K! * 1/(1-x/(K+1))
    s = Fr(0); term = Fr(1)
    for k in range(K):
        s += term; term = term * x / (k + 1)
    return s + term / (1 - x / (K + 1))
def ln1p_lo(x):           # ln(1+x) >= x - x^2/2  (x>=0)
    return x - x * x / 2
r = 4
gmax = Fr(4, 5) * Fr(1, 5) ** 3
assert gmax == Fr(4, 625)                                  # (K1) gamma <= 4/625 for p<=1/5
th = Fr(27, 1000)
assert (1 + th) * r * gmax < ln1p_lo(th)                   # (K2) Lemma beta with theta=0.027
k2 = 1 + th                                                # eps <= 1.027 gamma
# Region A: (N-1) gamma <= 1/6
lam = exp_hi(k2 / 6) - 1
assert lam < Fr(1867, 10000), float(lam)
C = Fr(68, 100)
# Br < -(N-3)/4 + C + lam (N-5)  is decreasing in N (lam<1/4) and negative at N=8
f = lambda N: -Fr(N - 3, 4) + C + Fr(1867, 10000) * (N - 5)
assert Fr(1867, 10000) < Fr(1, 4) and f(8) < 0 and f(10) < 0
print("region A: lam<%.5f, value at N=8: %.4f, at N=10: %.4f" % (float(lam), float(f(8)), float(f(10))))
# Region B: (N-1) gamma > 1/6
assert 1 / (6 * gmax) == Fr(625, 24) and Fr(625, 24) > 26      # N-1 > 26.04 => N>=28
# (1+rho)^4/rho^2 >= 625/16 for rho>=4 ; N-1 > (625/96) rho
assert Fr(5) ** 4 / 16 == Fr(625, 16) and Fr(96, 625) == Fr(1536, 10000)
# D<=4
low4 = 4 * k2 * exp_hi(4 * k2 * gmax)
assert low4 < Fr(422, 100), float(low4)
g1 = lambda N: Fr(1536, 10000) / 2 * N - Fr(N, 2) + 1 + C + Fr(422, 100)
assert g1(28) < 0 and Fr(1536, 20000) < Fr(1, 2)
print("region B, D<=4: Low<%.4f, value at N=28: %.4f (linear decreasing; zero at N=%.2f)" % (float(low4), float(g1(28)), 5.9 / 0.4232))
# D>=5
phi = (exp_hi(k2) - 1 - k2) / k2
assert phi < Fr(7456, 10000), float(phi)
g2 = lambda N: Fr(1536, 10000) * N / 64 + C + Fr(7456, 10000) * N - Fr(15, 16) * (N - 2)
assert g2(28) < 0 and Fr(1536, 640000) + Fr(7456, 10000) < Fr(15, 16)
print("region B, D>=5: phi(1.027)<%.5f, value at N=28: %.4f, slope %.4f" % (float(phi), float(g2(28)), float(g2(29) - g2(28))))
print("ALL CONSTANTS VERIFIED")
