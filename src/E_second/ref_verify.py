#!/usr/bin/env python3
"""Run of the independent re-implementation.
usage: ref_verify.py r p_lo p_hi M mode [first_index [time_budget_s]]
Resumable: start at subinterval first_index; stops after time budget and prints 'RESUME k'."""
import sys, time
from fractions import Fraction as Fr
import ref_core as C

r = int(sys.argv[1]); plo = Fr(sys.argv[2]); phi = Fr(sys.argv[3]); M = int(sys.argv[4]); mode = sys.argv[5]
first = int(sys.argv[6]) if len(sys.argv) > 6 else 0
budget = float(sys.argv[7]) if len(sys.argv) > 7 else 270.0
t0 = time.time()
cls = C.classes(r)
allok = True
gw = None
k = first
while k < M:
    if time.time() - t0 > budget:
        print("RESUME %d" % k, flush=True)
        break
    p1 = plo + (phi - plo) * k / M
    p2 = plo + (phi - plo) * (k + 1) / M
    env = C.Env(r, p1, p2, mode)
    nlo, nhi = C.N_range(r, p1, p2)
    cds = [C.ClassData(env, tau) for tau in cls]
    worst = None
    cache = {}
    nev = 0
    for N in range(nlo, nhi + 1):
        for cd in cds:
            v = C.B_value(env, cd, N, cache)
            nev += 1
            if worst is None or v > worst[0]:
                worst = (v, N, cd.tau)
    ok = worst is not None and worst[0] < 0
    allok &= ok
    if gw is None or worst[0] > gw[0]:
        gw = worst + (p1, p2)
    print("%d [%s,%s] N=%d..%d evals=%d max=%.5f at N=%d class=%s %s" % (
        k, p1, p2, nlo, nhi, nev, worst[0] / C.ONE, worst[1], worst[2], "OK" if ok else "FAIL"), flush=True)
    k += 1
else:
    print("DONE r=%d mode=%s [%s,%s] M=%d from %d: %s ; largest %.5f at N=%d class=%s on [%s,%s]" % (
        r, mode, plo, phi, M, first, "ALL OK" if allok else "SOME FAIL", gw[0] / C.ONE, gw[1], gw[2], gw[3], gw[4]))
