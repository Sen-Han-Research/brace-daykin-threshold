#!/usr/bin/env python3
"""SANITY TEST (not a proof) of the extended savings lemma (Lemma E1 of the paper) by brute force.
Families: random shifted (on the whole ground set [n]), upward closed, non-trivial r-wise t-intersecting families
produced by the generator of checks/general_t/brute_lemma.py (imported read-only; it re-verifies all hypotheses).
Statement tested: Q subset [N], kappa=|Q| in {1,2,3}; P_1..P_w disjoint alive patterns in [N]\\Q, c<=r+1-kappa,
sigma=c-w; J' = up to r+1-kappa-c elements of [t,N]\\(Q u P) larger than min Q, e=|J'|;
1<=a0<=sigma+kappa-1, s=sigma+a0(kappa-1), a=a0+e  ==>  any a members of F_Q have >= s common elements."""
import sys, itertools
import os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'general_t'))
from brute_lemma import generate
bc = lambda x: bin(x).count('1')

def test(mem, n, r, t, stats):
    N = t + r; X = n - N; low = (1 << N) - 1; fullY = (1 << X) - 1
    alive_big = [S for S in range(1 << N) if bc(S) >= 2 and mem[(low & ~S) | (fullY << N)]]
    tN = sum(1 << x for x in range(t - 1, N))          # the set [t,N] (0-based bits t-1..N-1)
    for qsize in (1, 2, 3):
        cap = r + 1 - qsize
        for Qt in itertools.combinations(range(N), qsize):
            Q = sum(1 << x for x in Qt); mq = min(Qt)
            fam = [Y for Y in range(1 << X) if mem[(low & ~Q) | (Y << N)]]
            if not fam: continue
            cand = [S for S in alive_big if not (S & Q) and bc(S) <= cap]
            res = set()
            def dfs(k0, used, c, w):
                free = tN & ~(Q | used)
                e = min(cap - c, bc(free >> (mq + 1) << (mq + 1)))
                res.add((c - w, e))
                for k in range(k0, len(cand)):
                    S = cand[k]
                    if not (S & used) and c + bc(S) <= cap: dfs(k + 1, used | S, c + bc(S), w + 1)
            dfs(0, 0, 0, 0)
            res = [x for x in res if not any(y != x and y[0] >= x[0] and y[1] >= x[1] for y in res)]
            fs = set(fam)
            minsQ = [Y for Y in fam if all(not ((Y >> b) & 1) or (Y & ~(1 << b)) not in fs for b in range(X))]
            amax = max(sg + qsize - 1 + e for sg, e in res)
            cur = set(minsQ); m = {1: min(bc(y) for y in cur)}
            for a in range(2, amax + 1):
                cur = {x & y for x in cur for y in minsQ}; m[a] = min(bc(y) for y in cur)
            for sg, e in res:
                for a0 in range(1, sg + qsize):
                    s = sg + a0 * (qsize - 1); a = a0 + e
                    stats['inst'] += 1
                    key = (qsize, sg, e, a0)
                    st = stats['by'].setdefault(key, [0, 0]); st[0] += 1
                    if m[a] < s:
                        stats['FAIL'] += 1; print("FAIL", n, r, t, Qt, sg, e, a0, s, m[a], flush=True)
                    elif m[a] == s: st[1] += 1; stats['tight'] += 1

if __name__ == "__main__":
    stats = dict(fam=0, inst=0, FAIL=0, tight=0, by={})
    for (n, r, t, trials) in eval(sys.argv[1]):
        f0, i0 = stats['fam'], stats['inst']
        for mem in generate(n, r, t, trials, 4242 + n * 100 + r * 10 + t):
            stats['fam'] += 1; test(mem, n, r, t, stats)
        print("n=%d r=%d t=%d: families %d, instances %d, failures so far %d" % (n, r, t, stats['fam'] - f0, stats['inst'] - i0, stats['FAIL']), flush=True)
    print("TOTAL", {k: v for k, v in stats.items() if k != 'by'})
    print("by (|Q|, sigma, e, a0): [instances, tight]")
    for k in sorted(stats['by']): print("  ", k, stats['by'][k])
