"""Sanity (not part of the proof): re-evaluate the certified box margin of reg1.verify_box with
40-digit mpmath arithmetic (roots alpha_a computed independently by Newton in mp) for the same
option selection.  Expect  0 <= mp_margin - certified_margin  and small."""
import sys, math
from fractions import Fraction
import numpy as np
from mpmath import mp, mpf
import reg1
mp.dps = 40
def alpha(q, a):
    p = 1 - q
    if a * q <= 1: return mpf(1)
    x = p
    for _ in range(2000):
        f = p + q * x**a - x; fp = q * a * x**(a - 1) - 1
        xn = x - f / fp
        if abs(xn - x) < mpf(10)**-36: return xn
        x = xn
    raise RuntimeError
def run(C, q1, q2, D1, D2):
    r0 = math.floor(Fraction(C) / Fraction(q2)) + 1
    T = reg1.tables(q1, q2, r0 + 1)
    lo, go, tail = reg1.search(T, r0, D1, D2)
    m = reg1.verify_box(T, r0, D1, D2, lo, go)
    Q1 = mpf(q1); Q2 = mpf(q2); rho = Q2 / (1 - Q2)
    al = {}
    def A(a):
        if a not in al: al[a] = alpha(Q1, a)
        return al[a]
    def Z(a): return mpf(1) if a == 1 else A(a)**a
    loss = mpf(0); gain = mpf(0)
    for j in range(0, r0 + 1):
        t, v1, v2 = int(lo[0][j]), int(lo[1][j]), int(lo[2][j])
        if t == 1: loss += 1 - A(j - v1)**v1
        if t == 2: loss += 1 - A(j - v1 + v2)**(v1 + v2)
        if j >= 1:
            t, v1, v2 = int(go[0][j-1]), int(go[1][j-1]), int(go[2][j-1]); e = min(j, D2)
            if t == 0: gain += (1 + rho * Z(j))**e - 1
            elif t == 1: gain += A(j - v1)**v1 * ((1 + rho * Z(j - v1))**e - 1)
            else:
                a0 = j - v1 + v2; z = Z(a0)
                y = z / ((1 - Q2) * (1 - z) + z) if v1 >= 1 else z
                gain += A(a0)**(v1 + v2) * ((1 + rho * y)**e - 1)
    mm = loss - gain
    print("C=%s q=[%r,%r) r0=%d D=%d..%d certified margin=%.12f mp margin=%.12f diff=%.3e" % (C, q1, q2, r0, D1, D2, m, float(mm), float(mm - mpf(m))), flush=True)
    assert mm >= mpf(m)
run("5", 0.3327158357651901, 0.334379414944016, 4, 4)
run("5", 0.49751243781094534, 0.5, 2, 2)
run("5", 0.05, 0.05025, 23, 23)
run("5", 0.005307600753005, 0.005360676760535051, 201, 207)
run("4.875", 0.32452126710408513, 0.32614387343960555, 4, 4)
run("5", 0.0010303010000000002, 0.0010406040100000003, 1034, 1065)
