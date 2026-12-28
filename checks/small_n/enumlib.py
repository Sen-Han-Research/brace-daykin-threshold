"""Independent brute-force enumerator.
A family F (upward closed) is represented by its complex of MISSING sets M = {[n]\F : F in F} (down-closed).
F is r-wise t-intersecting  <=>  any r members of M have |union| <= n-t.
F non-trivial (upward closed) <=> at least n-t+1 singletons in M.
F shifted (members prefer small elements) <=> M closed under replacing x by x+1.
Elements are 0..n-1 (bit i = element i+1)."""
import sys
from itertools import combinations
sys.setrecursionlimit(100000)

def enum_complexes(n, r, t, shifted=True, maxsize=None, want_families=False):
    full = (1 << n) - 1
    pc = [bin(m).count("1") for m in range(1 << n)]
    if maxsize is None: maxsize = n
    sets = [m for m in range(1, 1 << n) if pc[m] <= maxsize]
    def key(m):
        return (pc[m], -sum(i for i in range(n) if m >> i & 1))
    sets.sort(key=key)
    pos = {m: k for k, m in enumerate(sets)}
    req = []
    for m in sets:
        R = []
        for i in range(n):
            if m >> i & 1:
                sub = m & ~(1 << i)
                if sub: R.append(sub)
                if shifted and i + 1 < n and not (m >> (i + 1) & 1):
                    R.append(sub | (1 << (i + 1)))
        for x in R: assert pos[x] < pos[m]
        req.append(R)
    out = {}          # f-vector -> one example (tuple of members) if want_families else count
    lim = n - t
    inM = bytearray(1 << n)
    members = []
    count = [0]
    def rec(k, unions, fvec):
        # unions[j] = frozenset of unions of at most j members (j=0..r-1)
        if k == len(sets):
            if fvec[1] >= n - t + 1:
                count[0] += 1
                key = tuple(fvec)
                if key not in out:
                    out[key] = tuple(members) if want_families else 1
            return
        m = sets[k]
        # exclude
        rec(k + 1, unions, fvec)
        # include
        if all(inM[x] for x in req[k]):
            if pc[m] > lim: return
            new = [unions[0]]
            ok = True
            for j in range(1, r + 1):
                add = {b | m for b in unions[j - 1]} if j - 1 < len(unions) else set()
                if any(pc[u] > lim for u in add): ok = False; break
                if j < r: new.append(unions[j] | add)
            if not ok: return
            inM[m] = 1; members.append(m); fvec[pc[m]] += 1
            rec(k + 1, new, fvec)
            fvec[pc[m]] -= 1; members.pop(); inM[m] = 0
    unions0 = [frozenset([0]) for _ in range(r)]
    fvec = [0] * (n + 1); fvec[0] = 1
    rec(0, unions0, fvec)
    return out, count[0]

def pareto(fvs):
    """remove f-vectors dominated coefficientwise"""
    fvs = list(fvs); res = []
    for a in fvs:
        if not any(b != a and all(y >= x for x, y in zip(a, b)) for b in fvs): res.append(a)
    return res

def evalf(fv, x):
    s = 0
    for c in reversed(fv): s = s * x + c
    return s
