#!/usr/bin/env python3
r"""Exact rational re-check of every numerical constant and final inequality in the two hand proofs of the paper:
  (H) Theorem 1 for r>=7 (section 6), and (S) the range p<=1/5 for r>=5 (section 7).
Not logically needed (the proofs are by hand), but removes arithmetic slips.  All comparisons are between
rationals; exp is bounded above by a truncated series with an explicit remainder.
"""
from fractions import Fraction as Fr
def F(s): return Fr(s)
def exp_up(x, terms=40):
    """rational upper bound of e^x for 0<=x<=2"""
    assert 0 <= x <= 2
    s = Fr(0); term = Fr(1)
    for k in range(terms):
        s += term; term = term * x / (k + 1)
    return s + 2 * term        # remainder sum_{k>=terms} x^k/k! <= 2 x^terms/terms!  (ratio <= 1/2)
def phi_up(x):
    """upper bound of (e^x-1-x)/x"""
    return (exp_up(x) - 1 - x) / x
ok = True
def check(name, cond):
    global ok
    print(("  ok   " if cond else "  FAIL ") + name)
    ok = ok and cond

print("(H) hand proof for r>=7")
g7 = Fr(1, 128)
check("r 2^-r <= 7/128 for r>=7 (decreasing since (r+1)/(2r)<1)", all(Fr(r, 2 ** r) <= Fr(7, 128) for r in range(7, 200)))
check("(C2) exp(1.065*7/128) <= 1.065  [so beta <= 1+1.065 gamma]", exp_up(F('1.065') * 7 / 128) <= F('1.065'))
eps = F('1.065') / 128
check("(C2) eps <= 1.065/128 < 0.00833", eps < F('0.00833'))
b6 = exp_up(6 * eps)
check("(C3) beta^6 <= exp(6 eps) < 1.0513", b6 < F('1.0513'))
check("(C4) (N-1) > 2^7/6 forces N >= 23", Fr(128, 6) > 21 and Fr(128, 6) < 22)
x3 = F('0.61804'); check("(C6) alpha_3(1/2) <= 0.61804:  1/2+x^3/2 <= x", Fr(1, 2) + x3 ** 3 / 2 <= x3)
x4 = F('0.5437'); check("(C6) alpha_4(1/2) <= 0.5437:   1/2+x^4/2 <= x", Fr(1, 2) + x4 ** 4 / 2 <= x4)
check("(C6) alpha_3^3 < 0.2361, alpha_3^5 < 0.0902, alpha_4^4 < 0.0874", x3 ** 3 < F('0.2361') and x3 ** 5 < F('0.0902') and x4 ** 4 < F('0.0874'))
check("(C7) phi(0.5325) < 0.3207, phi(1.065) < 0.7849", phi_up(F('0.5325')) < F('0.3207') and phi_up(F('1.065')) < F('0.7849'))
# Case 1
low1 = 6 * F('1.065') * F('1.0513')
check("Case 1: Low < 6*1.065*1.0513 < 6.72", low1 < F('6.72'))
B1 = lambda N: Fr(3, 128) * N + 1 - Fr(N, 2) + Fr(5, 2) + F('6.72')
check("Case 1: 3N/128+1-N/2+5/2+6.72 < 0 at N=23 (slope negative): value %.4f" % float(B1(23)), B1(23) < 0 and B1(24) < B1(23))
rq = F('0.0902') * 3 / 64
check("rho*a < 0.0902*3N/64 < 0.0043N", rq < F('0.0043'))
lam64 = F('1.065') * 64 / 128
check("N<=64: lambda <= 0.5325", lam64 == F('0.5325'))
Bs = lambda N: F('0.0043') * N + Fr(5, 2) + F('0.3207') * N - F('0.7639') * (N - 2)
check("Cases 2,3, N<=64: bound %.4f at N=23, slope %.4f" % (float(Bs(23)), float(Bs(24) - Bs(23))), Bs(23) < 0 and Bs(24) < Bs(23))
g2 = F('1.065') * F('1.0513') / 2
check("Case 2: lambda beta^6/2 < 0.5599", g2 < F('0.5599'))
B2 = lambda N: F('0.0043') * N + Fr(5, 2) + F('0.5599') * N - F('0.7639') * (N - 2)
check("Case 2, N>=65: bound %.4f at N=65, slope %.4f" % (float(B2(65)), float(B2(66) - B2(65))), B2(65) < 0 and B2(66) < B2(65))
B3 = lambda N: F('0.0043') * N + Fr(5, 2) + F('0.7849') * N - F('0.9126') * (N - 2)
check("Case 3, N>=65: bound %.4f at N=65, slope %.4f" % (float(B3(65)), float(B3(66) - B3(65))), B3(65) < 0 and B3(66) < B3(65))

print("(S) hand proof for p<=1/5, r>=5")
check("r*(4/5)*5^(1-r) <= 4/625 for r>=5", all(r * Fr(4, 5) * Fr(1, 5) ** (r - 1) <= Fr(4, 625) for r in range(5, 200)))
check("exp(1.007*4/625) <= 1.007", exp_up(F('1.007') * 4 / 625) <= F('1.007'))
check("N-1 > 3125/24 forces N >= 132", 130 < Fr(3125, 24) < 131)
check("rho < 96(N-1)/3125 < 0.03072 (N-1)", Fr(96, 3125) <= F('0.03072'))
e4 = exp_up(4 * F('1.007') * Fr(4, 3125))
check("Low (D<=4) <= 4*1.007*exp(4 eps) < 4.05", 4 * F('1.007') * e4 < F('4.05'))
S1 = lambda N: F('0.03072') * (N - 1) / 2 + 1 - Fr(N, 2) + F('0.68') + F('4.05')
check("Case D<=4: bound %.3f at N=132, slope negative" % float(S1(132)), S1(132) < 0 and S1(133) < S1(132))
check("phi(1.007) < 0.7254", phi_up(F('1.007')) < F('0.7254'))
S2 = lambda N: F('0.03072') * N + F('0.68') + F('0.7254') * N - Fr(15, 16) * (N - 2)
check("Case D>=5: bound %.3f at N=132, slope negative" % float(S2(132)), S2(132) < 0 and S2(133) < S2(132))

print("(P) independent exact re-check of the two consequences of the paper's inequality (phi) that are used")
import sys; sys.argv = ['x']
import verify as V
def C0_upper(p1, p2, J=40):
    """upper bound of C_0 = h(rho) + sum_{j>=3} T_j on [p1,p2]; tail by T_j <= j 2^(2-j)"""
    q1, q2 = 1 - p1, 1 - p2
    rho_hi, rho_lo = q1 / p1, q2 / p2
    h = 2 * (rho_hi - 1) * min(1 / rho_lo ** 2, Fr(1, 2)) + min(1 / rho_lo ** 2, rho_hi ** 2 / 2)
    s = h + sum(V.root_upper(q2 * p2 ** (j - 1), j) ** j - 1 for j in range(3, J + 1))
    return s + 4 * Fr(J + 2, 2 ** J)          # sum_{j>J} j 2^(2-j) = 4 (J+2)/2^J
M = 400; worst = 0; worst2 = -10
for i in range(M):
    p1 = Fr(2, 9) + (Fr(1, 2) - Fr(2, 9)) * i / M; p2 = Fr(2, 9) + (Fr(1, 2) - Fr(2, 9)) * (i + 1) / M
    c0 = C0_upper(p1, p2)
    worst = max(worst, c0)
    worst2 = max(worst2, c0 - (6 - (1 - p2) / p2) / 2)     # (phi): C_0 < (6-rho)/2, rho >= rho(p2)
check("C_0(rho) < 5/2 for 1 <= rho <= 7/2 (400 subintervals): max bound %.4f" % float(worst), worst < Fr(5, 2))
check("(phi) itself: C_0 < (6-rho)/2 on 1 <= rho <= 7/2: max of C_0-(6-rho)/2 is %.4f" % float(worst2), worst2 < 0)
# rho >= 7/2: h=(2rho-1)/rho^2 is decreasing for rho>=1 and the T_j are increasing in p, so C_0(rho) <= C_0(7/2)
p = Fr(2, 9)
c0 = (2 * Fr(7, 2) - 1) / Fr(7, 2) ** 2 + sum(V.root_upper((1 - p) * p ** (j - 1), j) ** j - 1 for j in range(3, 41)) + 4 * Fr(42, 2 ** 40)
check("C_0(rho) < 0.68 for rho >= 7/2: C_0(7/2) <= %.4f" % float(c0), c0 < F('0.68'))
print("ALL OK" if ok else "SOME CHECK FAILED")
