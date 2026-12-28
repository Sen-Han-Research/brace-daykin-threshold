#!/usr/bin/env python3
"""Independent verifier for Regime II (0<q<=q0), written from the mathematical statement.
Scaled variables n=qE, d=qD, c=qj.  Cells (c-,c+] with c- = k*h, h a binary fraction (all cell and
z-grid boundaries are exact doubles).  z-table certified by mpmath.iv; exp via the certified exp_up of mycheck.py.
usage: myreg2.py C q0 hinv n0 dT ratio      (h = 1/hinv, hinv a power of two; C*hinv must be an integer)
"""
import sys, math, time
import numpy as np
from mpmath import iv
sys_argv = sys.argv[:]; sys.argv = [sys.argv[0]]
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', 'src'))
from mycheck import exp_up, fup
iv.prec = 100
C = float(sys_argv[1]); Q0 = float(sys_argv[2]); HINV = int(sys_argv[3]); N0 = float(sys_argv[4]); DT = float(sys_argv[5]); RN = float(sys_argv[6])
H = 1.0 / HINV; M = int(round(C * HINV)); assert M * H == C and HINV & (HINV - 1) == 0
GINV = HINV * 64                       # z-grid step eta = 1/GINV
KAPPA = fup(1 / (1 - iv.mpf(Q0)) ** 2)
SH = 1 - 1e-12                         # shrink factor for free parameters

def ztable(cmax):
    G = int(cmax * GINV) + 2
    out = np.ones(G + 1)
    for g in range(GINV + 1, G + 1):
        c = g / GINV                   # exact
        # float proposal for the smaller root of x = exp(-c(1-x))
        lo, hi = 0.0, 1 - math.log(c) / c
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if math.exp(-c * (1 - mid)) - mid < 0: hi = mid
            else: lo = mid
        x = hi * (1 + 1e-12) + 1e-14
        if x < 1:
            X = iv.mpf(x)
            if (iv.exp(-iv.mpf(c) * (1 - X)) - X).b < 0: out[g] = x      # certified: z(c) < x
    return np.minimum.accumulate(out)   # z non-increasing
ZT = ztable(C + DT + 1)
def Zup(c):
    """upper bound for z(c') for every real c' >= c - 1e-9  (c float array)"""
    g = np.floor(np.asarray(c, dtype=float) * GINV - 1e-6).astype(np.int64)
    return ZT[np.clip(g, 0, len(ZT) - 1)]

cm = np.arange(M) * H; cp = cm + H      # exact
FA = [0.1 * i for i in range(1, 11)]

def check_box(n1, n2, d1, d2):
    eps = np.where(cm >= 2 * n2, n2, np.minimum(cp, d2))
    G = exp_up(KAPPA * eps * Zup(cm)) - 1.0
    X = np.zeros(M)
    def use(Y, carg, ok):
        nonlocal G, X
        z = Zup(carg)
        x = np.where(ok, -np.maximum(Y, 0.0) * (1 - z), 0.0)
        X = np.minimum(X, x)
        G = np.minimum(G, np.where(ok, exp_up(x) * (exp_up(KAPPA * eps * z) - 1.0), np.inf))
    ymax = (n1 - Q0) * SH
    for f in FA:                                        # options (A,y)
        y = np.minimum(f * ymax, (cm - 2 * Q0) * SH - 1e-15)
        ok = y >= Q0
        use(y - Q0, cm - y, ok)
    inb = cp <= d1
    for f2 in (0.25, 0.5, 0.75, 1.0):                   # options (B,y1,y2)
        y2 = f2 * np.maximum(d1 - cp, 0.0) / 2 * SH
        for f1 in (0.0, 0.5, 1.0):
            y1 = f1 * cm / 2 * SH
            carg = cm - y1 + y2 - Q0
            ok = inb & (carg >= 2 * Q0 * (1 + 1e-12))
            use(y1 + y2 - 2 * Q0, carg, ok)
    Lam = 1.0 - exp_up(X)
    sg = float(G.sum()); sl = float(Lam.sum())
    tot = (H + Q0) * sg - (H - Q0) * sl + 1e-9 * (sg + float(np.abs(Lam).sum())) + 1e-9
    if not C >= d2: return False, tot, "C<d2"
    epsT = n2 if C >= 2 * n2 else d2
    okT = False
    for f in FA:
        y = f * ymax
        if y < Q0 or C - y < 2 * Q0 * (1 + 1e-12): continue
        zT = float(Zup(np.array([C - y]))[0])
        if KAPPA * epsT * zT * (1 + 1e-9) + 1e-9 <= (y - Q0) * (1 - zT): okT = True
    return (tot < -1e-4 and okT), tot, okT

if __name__ == "__main__":
    t0 = time.time()
    zs = float(Zup(np.array([(DT - Q0) / 2]))[0])
    tw = (0.5 - Q0 / DT) * (1 - zs) > KAPPA * zs + 1e-9 and DT / Q0 >= 4
    # Lemma SN at n=N0, q=Q0, lambda=C  (interval arithmetic)
    n_ = iv.mpf(N0); q_ = iv.mpf(Q0); x = 2 * n_ / (1 - q_); th = (iv.exp(x) - 1) / x; P6 = iv.pi ** 2 / 6
    lhs = (1 - n_ / 2) * (iv.mpf(C) - 2 * n_ - P6); rhs = th * (4 * n_ + P6) / (1 - q_)
    sn = lhs.a > rhs.b
    print("TW at dT=%g: z*<=%.6f -> %s ; SN at n0=%g: %s > %s -> %s" % (DT, zs, tw, N0, lhs.a, rhs.b, sn), flush=True)
    ok = bool(tw and sn)
    ns = [N0]
    while ns[-1] < DT: ns.append(ns[-1] * RN)
    worst = (0, None); nb = 0; wrel = (1e9, None)
    for k in range(len(ns) - 1):
        n1, n2 = ns[k], ns[k + 1]
        dhi = min(2 * n2, DT)
        ds = [n1]
        while ds[-1] < dhi: ds.append(ds[-1] * RN)
        for m in range(len(ds) - 1):
            d1, d2 = ds[m], ds[m + 1]
            if d2 > dhi: d2 = max(dhi, d1)
            res = check_box(n1, n2, d1, d2); nb += 1
            if not res[0]:
                ok = False; print("FAIL box", (n1, n2, d1, d2), res, flush=True); break
            if res[1] > worst[0] or worst[1] is None: worst = (res[1], (n1, n2, d1, d2)) if (worst[1] is None or res[1] > worst[0]) else worst
        if not ok: break
    print("RESULT C=%g q0=%g h=1/%d n0=%g dT=%g ratio=%g: %s ; boxes=%d ; worst tot=%s ; time %.0fs" % (
        C, Q0, HINV, N0, DT, RN, "ALL VERIFIED" if ok else "FAILED", nb, worst, time.time() - t0))
