#!/usr/bin/env python3
"""Lemma S on Frankl families K_d(r,t) (known r-wise t-intersecting; shiftedness re-verified). Usage: n r t d"""
import sys, itertools, numpy as np
from bf_lemmaS import popcnt, check_struct, max_sigma
n, r, t, d = map(int, sys.argv[1:5]); N = t + r; nx = n - N
ALL = np.arange(1 << n, dtype=np.int64)
M = popcnt(ALL & ((1 << (t + r * d)) - 1)) <= d
assert check_struct(M, n, ALL)
XALL = np.arange(1 << nx, dtype=np.int64); XPC = popcnt(XALL)
alive = [P for P in range(1, 1 << N) if M[P]]
res = {}
for kap in (1, 2):
    for Qt in itertools.combinations(range(N), kap):
        Q = sum(1 << x for x in Qt)
        MQ = M[Q | (XALL << N)]
        if not MQ.any(): continue
        zs = XALL[MQ]; mx = np.ones(len(zs), dtype=bool)
        for b in range(nx):
            free = (zs >> b) & 1 == 0
            mx[free] &= ~MQ[zs[free] | (1 << b)]
        mxs = [int(z) for z in zs[mx]]
        sig = max_sigma(alive, ((1 << N) - 1) & ~Q, r + 1 - kap)
        reach = np.zeros(1 << nx, dtype=bool); reach[0] = True
        for a in range(1, sig + kap):
            new = np.zeros(1 << nx, dtype=bool); idx = np.nonzero(reach)[0]
            for g in mxs: new[idx | g] = True
            reach = new
            mn = nx - int(XPC[reach].max()); s = sig + a * (kap - 1)
            u = res.setdefault((kap, sig, a), [0, 0, 0]); u[0] += 1; u[1] += mn < s; u[2] += mn == s
print("K_%d(%d,%d), n=%d: (kappa,sigma,a): [instances, failures, tight]" % (d, r, t, n), dict(sorted(res.items())))
