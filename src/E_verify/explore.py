#!/usr/bin/env python3
"""FLOAT EXPLORATION ONLY (not a proof).  Class-based bracket bound for non-trivial r-wise t-intersecting families.
Classes: (D2,D3,D4) capped at r (value r means >= r)."""
import sys, itertools, math
from functools import lru_cache
from math import comb

def alpha(a, p):
    q = 1 - p
    if a == 1: return 1.0
    x = p
    for _ in range(200000):
        y = p + q * x ** a
        if abs(y - x) < 1e-15: break
        x = y
    return min(x, 1.0)

@lru_cache(maxsize=None)
def AK(s, p):
    """sup_d mu_p(K_d(2,s)); for p>=1/2 return 1/2 if p==1/2"""
    if p >= 0.5: return 0.5 if s >= 2 else p
    q = 1 - p; d = 0
    while p > (d + 1) / (s + 2 * d + 1): d += 1
    return sum(comb(s + 2 * d, i) * q ** i * p ** (s + 2 * d - i) for i in range(d + 1))

KSMODE = False
@lru_cache(maxsize=None)
def KSb(a, s, p):
    q = 1 - p; best = 0; d = 0
    while True:
        v = sum(comb(s + a * d, i) * q ** i * p ** (s + a * d - i) for i in range(d + 1))
        if v > best: best = v
        elif d > 3: break
        d += 1
        if d > 400: break
    return best

_al = lru_cache(maxsize=None)(alpha)
def bd(a, s, p, useAK=True, KS=False):
    """upper bound for measure of a shifted upward closed a-wise s-intersecting family"""
    best = 1.0
    if KSMODE: return min(KSb(b, s, p) for b in range(2, a + 1))
    for b in range(2, a + 1):
        best = min(best, _al(b, p) ** s)
    if a >= 2 and useAK: best = min(best, AK(s, p))
    return best

def alive(block_offsets, D):
    """block given by offsets e=N-x (0 = top). D dict k->D_k"""
    k = len(block_offsets)
    Dk = D.get(k, 0)
    if Dk <= 0: return False
    e = sorted(block_offsets, reverse=True)
    return all(e[c - 1] <= Dk + k - 1 - c for c in range(1, k + 1))

def partitions(elems, minsize=2):
    """all collections of disjoint blocks (size>=minsize) of subsets of elems"""
    elems = list(elems)
    if not elems:
        yield []; return
    first, rest = elems[0], elems[1:]
    # first unused
    for P in partitions(rest, minsize): yield P
    for k in range(minsize - 1, len(rest) + 1):
        for others in itertools.combinations(rest, k):
            blk = (first,) + others
            rem = [x for x in rest if x not in others]
            for P in partitions(rem, minsize): yield [blk] + P

@lru_cache(maxsize=None)
def configs(r, Dt, ioff):
    """ioff: offset N-i of i if i in [t,N] (0..r), or -1 if i<t.  Returns set of (sigma, amax) achievable."""
    D = dict(zip(range(2, 2 + len(Dt)), Dt))
    U = [e for e in range(0, r + 1) if e != ioff]
    res = set()
    for P in partitions(U):
        c = sum(len(b) for b in P)
        if c > r: continue
        if not all(alive(b, D) for b in P): continue
        w = len(P); sigma = c - w
        used = set(x for b in P for x in b)
        free = [e for e in U if e not in used]
        need = r - c
        assert len(free) >= need
        if ioff < 0: extra = need
        else: extra = min(need, sum(1 for e in free if e < ioff))
        res.add((sigma, sigma + extra))
    # prune dominated
    out = [x for x in res if not any(y != x and y[0] >= x[0] and y[1] >= x[1] for y in res)]
    return tuple(sorted(out))

@lru_cache(maxsize=None)
def configsQ(r, Dt):
    """Q={N-1,N}: blocks inside offsets 2..r ; c<=r-1; returns achievable sigma set"""
    D = dict(zip(range(2, 2 + len(Dt)), Dt))
    U = list(range(2, r + 1)); res = set()
    for P in partitions(U):
        c = sum(len(b) for b in P)
        if c > r - 1 or not all(alive(b, D) for b in P): continue
        res.add(c - len(P))
    return max(res)

@lru_cache(maxsize=None)
def configsPair(r, Dt, yoff):
    """Q={m,y}, m<t, y at offset yoff (0..r) or yoff=-1 (y<t). blocks inside [t,N]\\{y}, c<=r-1. returns (sigma, extra)"""
    D = dict(zip(range(2, 2 + len(Dt)), Dt))
    U = [e for e in range(0, r + 1) if e != yoff]; res = set()
    for P in partitions(U):
        c = sum(len(b) for b in P)
        if c > r - 1 or not all(alive(b, D) for b in P): continue
        res.add((c - len(P), r - 1 - c))
    return tuple(sorted(res))

def pair_g(r, Dt, yoff, p, useAK=True):
    best = alpha(r, p) ** r
    for (sigma, extra) in configsPair(r, Dt, yoff):
        for a0 in range(1, sigma + 2):
            if a0 + extra >= 2:
                best = min(best, bd(a0 + extra, sigma + a0, p, useAK))
    return best

def lb_g(r, Dt, ioff, p, useAK=True):
    best = 1.0
    for (sigma, amax) in configs(r, Dt, ioff):
        if sigma >= 1 and amax >= 2:
            best = min(best, bd(amax, sigma, p, useAK))
    return best

def hfun(rho): return 2 * (rho - 1) * min(rho ** -2, 0.5) + min(rho ** -2, 0.5 * rho * rho)

def bracket(r, N, p, Dt, Dgain, useAK=True, detail=False):
    """Dt: capped D's (for the loss), Dgain: (D2,D3,D4) used for the gain"""
    q = 1 - p; rho = q / p; t = N - r
    beta = alpha(r, p) / p; eps = beta - 1
    C = hfun(rho) + sum((alpha(j, p) / p) ** j - 1 for j in range(3, r + 1))
    # loss
    glow = lb_g(r, Dt, -1, p, useAK)
    gs = [glow] * (t - 1) + [lb_g(r, Dt, e, p, useAK) for e in range(r, 1, -1)]   # i = t..N-2 : offsets r..2
    lbs = [1 - x for x in gs]
    sQ = configsQ(r, Dt)
    gmax = 1.0
    for a0 in range(2, sQ + 2):
        gmax = min(gmax, bd(a0, sQ + a0, p, useAK))
    def loss(g):
        A = [max(x, g) for x in lbs if x >= 0.5]
        B = [x for x in lbs if x < 0.5]
        if len(B) >= 2: return sum(A) + len(B) * max(0.5, g)
        return sum(A) + sum(max(x, g) for x in B)
    cands = sorted(set([0.0, 0.5, gmax] + [x for x in lbs if x <= gmax]))
    cands = [g for g in cands if g <= gmax]
    core = max(rho * g - loss(g) for g in cands)
    # low gain
    D2, D3, D4, D5 = Dgain
    def levels(e):
        T4 = [0.0] * (N + 3); T3 = [0.0] * (N + 3); T2 = [0.0] * (N + 3)
        b = 1 + e
        for x in range(N, -1, -1): T4[x] = b ** min(D5, N - x)
        acc = 0.0
        for x in range(N, -1, -1):
            T3[x] = 1 + e * acc           # acc = sum_{x3>x, x3 in V4} T4[x3]
            if x >= N - D4 + 1: acc += T4[x]
        acc = 0.0
        for x in range(N, -1, -1):
            T2[x] = 1 + e * acc
            if x >= N - D3 + 1: acc += T3[x]
        return T2
    T2 = levels(eps)
    low = 0.0
    for x1 in range(N - D2 + 1, N + 1):
        yoff = N - x1 if N - x1 <= r else -1
        w2 = rho * pair_g(r, Dt, yoff, p, useAK)
        low += min(t - 1, x1 - 1) * (min(w2, eps) + eps * (T2[x1] - 1))
    # high gain j=3..r refined
    C = hfun(rho)
    for j in range(3, r + 1):
        e = rho * alpha(j, p) ** j; m = N - j
        Tj = levels(e)
        C += sum(e * Tj[x1] for x1 in range(max(N - D2 + 1, m + 1), N + 1))
    val = core + C + low
    if detail: return val, core, C, low, gs[0], gmax
    return val

def worst(r, N, p, useAK=True):
    cap = r
    best = (-1e9, None)
    for D2 in range(1, cap + 1):
        for D3 in range(0, D2 + 1):
            for D4 in range(0, D3 + 1):
                for D5 in range(0, min(D4, 1) + 1):
                    Dt = (D2, D3, D4, D5)
                    Dg = [N - 1 if D2 == cap else D2, N - 2 if D3 == cap else D3, N - 3 if D4 == cap else D4, N - 4 if D5 >= 1 else 0]
                    for k in range(1, 4): Dg[k] = max(0, min(Dg[k], Dg[k - 1]))
                    v = bracket(r, N, p, Dt, tuple(Dg), useAK)
                    if v > best[0]: best = (v, Dt)
    return best

def Nhi(r, p):
    q = 1 - p
    return int(math.floor((p ** (1 - r) - p) / q + 1e-12))

if __name__ == "__main__":
    r = int(sys.argv[1]); useAK = (len(sys.argv) < 5 or sys.argv[4] != 'noAK')
    plo, phi = float(sys.argv[2]), float(sys.argv[3])
    steps = 24
    for k in range(steps + 1):
        p = plo + (phi - plo) * k / steps
        nh = Nhi(r, p)
        w = (-1e9, None, None)
        for N in range(r + 2, nh + 1):
            if p < 2 / (N + 1): continue
            v, cls = worst(r, N, p, useAK)
            if v > w[0]: w = (v, N, cls)
        print("p=%.4f Nhi=%d worst=%.4f at N=%s class=%s" % (p, nh, w[0], w[1], w[2]), flush=True)
