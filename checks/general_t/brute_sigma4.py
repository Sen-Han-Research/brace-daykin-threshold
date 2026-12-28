#!/usr/bin/env python3
r"""SANITY TEST of Lemma S in the configuration used in Case 3 for r>=6 (two disjoint alive triples, sigma=4, a<=4),
which the random families of brute_lemma.py do not reach.  (n,r,t)=(19,6,1), N=7.
Families: weighted threshold families {F: sum_{i not in F} w_i <= W} with w_i=2 for i<=s and w_i=1 for i>s
(shifted and upward closed), kept if they are 6-wise intersecting (checked by brute force) and contain the
required sets.  (s,W)=(0,3) is the Frankl family K_3(6,1), for which the lemma is tight with sigma=a=4.
"""
import sys, time
import numpy as np
import brute_lemma as BL
n, r, t = 19, 6, 1
N = t + r; M = 1 << n
idx = np.arange(M, dtype=np.int64)
has = [((idx >> i) & 1).astype(bool) for i in range(n)]
pc = np.zeros(M, dtype=np.int8)
for i in range(n): pc += has[i]
def minimal(mem):
    mn = mem.copy()
    for i in range(n):
        src = idx[mem & has[i]]
        mn[src[mem[src & ~(1 << i)]]] = False
    return idx[mn]
def rwise_ok(mins):
    cur = np.zeros(M, dtype=bool); cur[mins] = True
    for _ in range(r - 1):
        c = idx[cur]; nxt = np.zeros(M, dtype=bool)
        for m in mins: nxt[c & int(m)] = True
        if (pc[nxt] < t).any(): return False
        cur = nxt
    return True
stats = dict(families=0, instances=0, FAIL=0, tight=0, measure=0, FAILmeasure=0, maxsigma=0, maxalive=0, by={})
t0 = time.time()
for (s, W) in [(0, 3), (1, 3), (2, 3), (1, 4), (3, 4), (0, 2), (4, 4)]:
    if time.time() - t0 > 200: break
    w = [2] * s + [1] * (n - s)
    wsum = np.zeros(M, dtype=np.int64)
    for i in range(n): wsum += np.where(has[i], 0, w[i])
    mem = wsum <= W
    full = M - 1
    good = all(mem[full & ~(1 << (i - 1))] for i in range(t, n + 1)) and mem[full & ~(3 << (N - 2))]
    mins = minimal(mem)
    okr = good and len(mins) < 5000 and rwise_ok(mins)
    print("s=%d W=%d: %d minimal sets, required sets %s, 6-wise intersecting %s  (%.0fs)" % (s, W, len(mins), good, okr, time.time() - t0)); sys.stdout.flush()
    if okr:
        BL.test(mem, n, r, t, stats)
print("TOTAL", {k: v for k, v in stats.items() if k != 'by'})
print("by (|Q|, sigma, a): [instances, tight]")
for k in sorted(stats['by']): print("  ", k, stats['by'][k])
