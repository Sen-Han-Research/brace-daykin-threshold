#!/usr/bin/env python3
"""Exact check of the constants of the hand proofs (r>=7, and p<=1/5) and of (phi) in the forms used."""
from fractions import Fraction as Fr
from ref_verify import beta_up, alpha_up, rup
def exp_up(x, terms=30):   # upper bound of e^x for 0<=x<2: Taylor + geometric tail
    s = Fr(0); t = Fr(1)
    for k in range(terms): s += t; t = t * x / (k + 1)
    return s + 2 * t
def phi(x): return (exp_up(x) - 1 - x) / x
D = lambda s: Fr(s)
chk = []
def C(name, cond): chk.append((name, bool(cond))); print(("ok   " if cond else "FAIL ") + name)
# r>=7
C("C2: exp(1.065*7/128)<1.065", exp_up(D('1.065') * 7 / 128) < D('1.065'))
C("eps<0.00833", D('1.065') / 128 < D('0.00833'))
C("C3: exp(6*0.00833)<1.0513", exp_up(6 * D('0.00833')) < D('1.0513'))
C("C4: 128/6>21 => N>=23", Fr(128, 6) > 21 and Fr(128, 6) + 1 > 22)
a3 = alpha_up(3, Fr(1, 2)); a4 = alpha_up(4, Fr(1, 2))
C("C6: alpha3<0.61804, alpha4<0.5437", a3 < D('0.61804') and a4 < D('0.5437'))
C("C6: powers", D('0.61804') ** 3 < D('0.2361') and D('0.61804') ** 5 < D('0.0902') and D('0.5437') ** 4 < D('0.0874'))
C("rho*kQ: 0.0902*3/64<0.0043", D('0.0902') * 3 / 64 < D('0.0043'))
C("C7: phi(0.5325)<0.3207, phi(1.065)<0.7849", phi(D('0.5325')) < D('0.3207') and phi(D('1.065')) < D('0.7849'))
C("Case1: 6*1.065*1.0513<6.72; 10.22-(61/128)*23<0", 6 * D('1.065') * D('1.0513') < D('6.72') and D('10.22') - Fr(61, 128) * 23 < 0)
C("Case2/3 N<=64: coefficient and N>=23", D('0.0043') + D('0.3207') - D('0.7639') <= -D('0.4389') and Fr(5, 2) + 2 * D('0.7639') < D('4.03') and D('4.03') - D('0.4389') * 23 < 0)
C("Case2 N>=65", D('1.065') * D('1.0513') / 2 < D('0.5599') and D('0.0043') + D('0.5599') - D('0.7639') <= -D('0.1997') and D('4.03') - D('0.1997') * 65 < 0)
C("Case3 N>=65", D('0.0043') + D('0.7849') - D('0.9126') <= -D('0.1234') and Fr(5, 2) + 2 * D('0.9126') < D('4.33') and D('4.33') - D('0.1234') * 65 < 0)
# p<=1/5
g5 = Fr(4, 5) / 625
C("L6: r*gamma<=4/625 (r=5; decreasing in r)", 5 * g5 == Fr(4, 625) and all(r * Fr(4, 5) * Fr(1, 5) ** (r - 1) <= Fr(4, 625) for r in range(5, 40)))
C("L6: exp(1.007*4/625)<1.007", exp_up(D('1.007') * 4 / 625) < D('1.007'))
C("L6: N>=132", 1 / (6 * g5) == Fr(3125, 24) and Fr(3125, 24) + 1 > 131)
C("L6: rho<0.03072(N-1)", Fr(96, 3125) <= D('0.03072'))
C("L6: D<=4", 4 * D('1.007') * exp_up(4 * D('1.007') * g5) < D('4.05') and D('5.73') - (Fr(1, 2) - D('0.01536')) * 132 < 0)
C("L6: D>=5", phi(D('1.007')) < D('0.7254') and D('0.68') + 2 * Fr(15, 16) + (D('0.03072') + D('0.7254') - Fr(15, 16)) * 132 < 0)
# (phi) weak forms: C_0<=5/2 on rho in [1,7/2]; C_0<0.68 at rho=7/2 (C_0 decreasing beyond sqrt2)
tail = Fr(21, 2 ** 17)
def C0_up(r1, r2):
    p2 = 1 / (1 + r1); q2 = 1 - p2
    h = 2 * (r2 - 1) * min(1 / r1 ** 2, Fr(1, 2)) + min(1 / r1 ** 2, r2 ** 2 / 2)
    return h + sum(rup(beta_up(q2 * p2 ** (j - 1), j) ** j) - 1 for j in range(3, 20)) + tail
M = 250; mx = max(C0_up(1 + Fr(5, 2) * i / M, 1 + Fr(5, 2) * (i + 1) / M) - (6 - (1 + Fr(5, 2) * (i + 1) / M)) / 2 for i in range(M))
C("(phi): C_0<(6-rho)/2 on [1,7/2]; max of C0-(6-rho)/2 = %.4f" % float(mx), mx < 0)
v = C0_up(Fr(7, 2), Fr(7, 2)); C("(phi): C_0(7/2)<0.68: %.4f" % float(v), v < D('0.68'))
print("ALL OK" if all(c for _, c in chk) else "SOME FAILED")
