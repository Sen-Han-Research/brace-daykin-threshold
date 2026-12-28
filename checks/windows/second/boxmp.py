#!/usr/bin/env python3
"""Independent re-evaluation (mpmath, 30 digits, own z-solver, own formulas from the mathematical
statement of options (A',y),(B,y1,y2),(0)) of the right side of (cells) on given boxes; compared with reg2D.check_box.
Not a certification, a cross-check of the program's arithmetic: expect  tot_mp <= tot_prog  and a small difference."""
import sys, random
from mpmath import mp, mpf, exp, log, findroot
mp.dps = 30
sys.argv = sys.argv[:1] + ["4.8125", "0.0001", "128", "0.1", "3.6", "1.005"] if len(sys.argv) < 2 else sys.argv
Cs = sys.argv[1]
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', 'src'))
import reg2D as R
C = mpf(Cs); Q0 = mpf(R.Q0); H = mpf(1) / 128; M = int(C * 128); om = 1 / (1 - Q0) ** 2
zc = {}
def z(c):
    c = mpf(c)
    if c <= 1: return mpf(1)
    if c in zc: return zc[c]
    lo, hi = mpf(0), 1 - log(c) / c      # psi(hi)<0 , psi(0)>0
    for _ in range(110):
        mid = (lo + hi) / 2
        if exp(-c * (1 - mid)) - mid < 0: hi = mid
        else: lo = mid
    zc[c] = hi; return hi
def box(n1, n2, d1, d2):
    n1, n2, d1, d2 = map(mpf, (n1, n2, d1, d2)); tot = mpf(0)
    for k in range(M):
        cm = k * H; cp = cm + H
        eps = n2 if cm >= 2 * n2 else min(cp, d2)
        G = exp(om * eps * z(cm)) - 1; Lam = mpf(0)
        for i in range(1, 11):
            y = min(mpf(i) / 10 * (d1 - Q0), cm - 2 * Q0)
            if y < Q0: continue
            zb = z(cm - y); e = exp(-(y - Q0) * (1 - zb))
            Lam = max(Lam, 1 - e); G = min(G, e * (exp(om * eps * zb) - 1))
        if cp <= d1:
            for f2 in (0.25, 0.5, 0.75, 1.0):
                y2 = mpf(f2) * (d1 - cp) / 2
                for f1 in (0.0, 0.5, 1.0):
                    y1 = mpf(f1) * cm / 2
                    ca = cm - y1 + y2 - Q0
                    if ca < 2 * Q0: continue
                    Y = max(0, y1 + y2 - 2 * Q0); zb = z(ca); e = exp(-Y * (1 - zb))
                    Lam = max(Lam, 1 - e); G = min(G, e * (exp(om * eps * zb) - 1))
        tot += (H + Q0) * G - (H - Q0) * Lam
    return tot
random.seed(7)
boxes = [(1.0794721889825758, 1.0848695499274885, 1.0794721889825758, 1.0848695499274885)]
for _ in range(7):
    n1 = random.uniform(0.1, 3.5); d1 = random.uniform(n1, min(2 * n1, 3.55))
    boxes.append((n1, n1 * 1.005, d1, d1 * 1.005))
for b in boxes:
    res = R.check_box(*b); t = box(*b)
    print("box %s: prog tot=%.6f (ok=%s)  mp tot=%.6f  diff=%.2e  %s" % (tuple(round(x, 4) for x in b), res[1], res[0], float(t), float(res[1] - float(t)), "OK" if t <= res[1] else "PROGRAM BELOW MP!"), flush=True)
