#!/usr/bin/env python3
"""INDEPENDENT re-implementation of the class bounds B_tau(p,N) of Proposition E3
written from the statement only.  No code of the first program (src/E_verify) is imported.

Coordinates: the top block [t,N] is described by offsets o = N-x in {0..r}.
Arithmetic: integers scaled by 2^96; every upper bound is rounded up.
"""
from fractions import Fraction as Fr
from math import comb
from functools import lru_cache
from itertools import combinations

SH = 96
ONE = 1 << SH


def up(x):
    """ceil(x * 2^SH) for a Fraction x"""
    return -((-x.numerator << SH) // x.denominator)


def mulup(a, b):
    """ceil(a*b/2^SH), a,b >= 0 scaled ints"""
    return -((-(a * b)) >> SH)


# ---------------------------------------------------------------- combinatorics
def classes(r):
    out = []
    for d2 in range(1, r + 1):
        for d3 in range(0, d2 + 1):
            for d4 in range(0, d3 + 1):
                for d5 in ((0, 1) if d4 >= 1 else (0,)):
                    out.append((d2, d3, d4, d5))
    return out


def block_alive(offs, tau):
    """offs: set of offsets (distinct).  Alive by E2(a) given D_k >= tau_k:
    the c-th smallest ELEMENT (c-th largest offset) has offset <= tau_k + k - 1 - c."""
    k = len(offs)
    if k < 2 or k > 5:
        return False
    dk = tau[k - 2]
    if dk < 1:
        return False
    o = sorted(offs, reverse=True)
    for c in range(1, k + 1):
        if o[c - 1] > dk + k - 1 - c:
            return False
    return True


@lru_cache(maxsize=None)
def alive_blocks(r, tau):
    """all alive blocks (as bitmasks over offsets 0..r)"""
    res = []
    for k in range(2, 6):
        for cmb in combinations(range(r + 1), k):
            if block_alive(cmb, tau):
                res.append(sum(1 << o for o in cmb))
    return tuple(res)


def collections(r, tau, allowed_mask, cmax):
    """yield (usedmask, c, w) for all collections (including the empty one) of pairwise disjoint alive
    blocks inside allowed_mask with total size c <= cmax.  Each collection is produced once
    (blocks in increasing order of their lowest bit)."""
    blocks = [b for b in alive_blocks(r, tau) if b & ~allowed_mask == 0]
    blocks.sort(key=lambda b: b & -b)

    def rec(start, used, c, w):
        yield used, c, w
        for idx in range(start, len(blocks)):
            b = blocks[idx]
            if b & used:
                continue
            # enforce canonical order: lowest bit of b larger than lowest bits of previous blocks
            k = bin(b).count("1")
            if c + k > cmax:
                continue
            yield from rec2(idx, used, c, w, b, k)

    def rec2(idx, used, c, w, b, k):
        # next blocks must have lowest bit > lowest bit of b
        low = b & -b
        nxt = idx + 1
        while nxt < len(blocks) and (blocks[nxt] & -blocks[nxt]) <= low:
            nxt += 1
        yield from rec(nxt, used | b, c + k, w + 1)

    yield from rec(0, 0, 0, 0)


@lru_cache(maxsize=None)
def single_configs(r, tau, off):
    """Q={i}.  off = offset of i (2..r) or None if i<t.  Set of (a, s) with a>=2 from Lemma E1:
    s = sigma, a = sigma + e."""
    full = (1 << (r + 1)) - 1
    allowed = full if off is None else full & ~(1 << off)
    res = set()
    for used, c, w in collections(r, tau, allowed, r):
        if w == 0:
            continue
        sigma = c - w
        free = allowed & ~used
        if off is None:
            bigger = bin(free).count("1")
        else:
            bigger = bin(free & ((1 << off) - 1)).count("1")   # offsets < off  <=> elements > i
        e = min(r - c, bigger)
        assert bin(free).count("1") >= r - c
        if sigma + e >= 2 and sigma >= 1:
            res.add((sigma + e, sigma))
    return frozenset(res)


@lru_cache(maxsize=None)
def sigmaQ(r, tau):
    """Q={N-1,N}: max sigma of collections inside offsets 2..r with c <= r-1"""
    allowed = ((1 << (r + 1)) - 1) & ~3
    return max(c - w for used, c, w in collections(r, tau, allowed, r - 1))


@lru_cache(maxsize=None)
def pair_configs(r, tau, yoff):
    """Q={m,x1}, m<t; yoff offset of x1 (0..r) or None if x1<t.  Set of (a, s): a=a0+e, s=sigma+a0,
    e=r-1-c, 1<=a0<=sigma+1, a>=2."""
    full = (1 << (r + 1)) - 1
    allowed = full if yoff is None else full & ~(1 << yoff)
    res = set()
    for used, c, w in collections(r, tau, allowed, r - 1):
        sigma = c - w
        e = r - 1 - c
        assert bin(allowed & ~used).count("1") >= e
        for a0 in range(1, sigma + 2):
            if a0 + e >= 2:
                res.add((a0 + e, sigma + a0))
    return frozenset(res)


# ---------------------------------------------------------------- analytic constants
def alpha_up(b, p):
    """rational x<1 (or 1) with alpha_b(p) <= x; certified by p+q x^b <= x (psi(x)<=0, psi>0 on [0,alpha))"""
    q = 1 - p
    if b == 2:
        return min(Fr(1), p / q)
    if b * q <= 1:
        return Fr(1)
    x = float(p)
    for _ in range(100000):
        y = float(p) + float(q) * x ** b
        if abs(y - x) < 1e-17:
            break
        x = y
    den = 1 << 44
    k = int(x * den) + 2
    while True:
        c = Fr(k, den)
        if c >= 1:
            return Fr(1)
        if p + q * c ** b <= c:
            return c
        k += 1 + (k >> 30)


def beta_up(j, p):
    """rational y with beta_j(p) = least positive root of y = 1+q p^{j-1} y^j  <= y"""
    gam = (1 - p) * p ** (j - 1)
    y = 1.0
    for _ in range(100000):
        z = 1 + float(gam) * y ** j
        if abs(z - y) < 1e-17:
            break
        y = z
    den = 1 << 44
    k = int(y * den) + 2
    while True:
        c = Fr(k, den)
        if 1 + gam * c ** j <= c:
            return c
        k += 1 + (k >> 30)
        assert c < 3


def mu_frankl(b, s, d, p):
    """mu_p(K_d(b,s)) = P[Bin(s+b d, q) <= d]"""
    q = 1 - p
    n = s + b * d
    return sum(comb(n, i) * q ** i * p ** (n - i) for i in range(d + 1))


import os
# default: cap 40, fallback bound p.  REFE_ACAP=60 reproduces the rule of the first program (cap 60, fallback 1/2) for log comparison.
ACAP = (60, Fr(1, 2)) if os.environ.get('REFE_ACAP') == '60' else (40, None)


@lru_cache(maxsize=None)
def A_up(s, p):
    """upper bound for A_s(p') for all p' <= p (p<=1/2).  For p<1/2: exact A_s(p) (monotone in p)."""
    if p >= Fr(1, 2):
        return Fr(1, 2)
    d = 0
    while p > Fr(d + 1, s + 2 * d + 1):
        d += 1
        if d > ACAP[0]:
            return ACAP[1] if ACAP[1] is not None else p          # 2-wise s-intersecting (s>=1) => intersecting => measure <= p for p<=1/2
    return min(p if ACAP[1] is None else Fr(1, 2), mu_frankl(2, s, d, p))


@lru_cache(maxsize=None)
def KS_up(b, s, p):
    """upper bound for sup_d mu_{p'}(K_d(b,s)), p'<=p<=1/2, b>=3 (Chernoff tail c^d)."""
    q = 1 - p
    c = b * q * (b * p / (b - 1)) ** (b - 1)
    assert 0 < c < 1 and q * b >= 1
    best = Fr(0)
    cp = Fr(1)
    d = 0
    while True:
        best = max(best, mu_frankl(b, s, d, p))
        cp *= c
        if cp <= best:
            return best
        d += 1
        assert d < 3000


class Env:
    """upper bounds valid for all p in [p1,p2]"""

    def __init__(self, r, p1, p2, mode):
        assert 0 < p1 <= p2 <= Fr(1, 2) and mode in ("AK", "KS")
        self.r, self.p1, self.p2, self.mode = r, p1, p2, mode
        rho_hi = (1 - p1) / p1
        rho_lo = (1 - p2) / p2
        self.rho = up(rho_hi)
        hh = 2 * (rho_hi - 1) * min(1 / rho_lo ** 2, Fr(1, 2)) + min(1 / rho_lo ** 2, rho_hi ** 2 / 2)
        self.h = up(hh)
        self.ej = {j: up(beta_up(j, p2) - 1) for j in range(3, r + 1)}
        self.eps = self.ej[r]
        self.alpha = {b: alpha_up(b, p2) for b in range(2, r + 1)}
        self.zeta_r = up(self.alpha[r] ** r)
        self._bd = {}

    def bd(self, a, s):
        assert a >= 2 and s >= 1
        key = (a, s)
        v = self._bd.get(key)
        if v is None:
            best = A_up(s, self.p2)
            for b in range(2, a + 1):
                best = min(best, self.alpha[b] ** s)
                if self.mode == "KS" and b >= 3:
                    best = min(best, KS_up(b, s, self.p2))
            v = self._bd[key] = up(min(best, Fr(1)))
        return v


def tails(e, n3, n4, n5, L):
    """T2[o], o=0..L: sum over tails x2<x3<... above the element at offset o of e^{len},
    x2 in V3 (offsets < n3), x3 in V4 (offsets < n4), x4,x5,... in V5 (offsets < n5)."""
    b = ONE + e
    T4 = []
    cur = ONE
    for o in range(L + 1):
        # number of V5-elements above offset o is min(o, n5)
        if 1 <= o <= n5:
            cur = mulup(cur, b)
        T4.append(cur)
    T3 = []
    s = 0
    for o in range(L + 1):
        T3.append(ONE + mulup(e, s))
        if o < n4:
            s += T4[o]
    T2 = []
    s = 0
    for o in range(L + 1):
        T2.append(ONE + mulup(e, s))
        if o < n3:
            s += T3[o]
    return T2


class ClassData:
    def __init__(self, env, tau):
        r = env.r
        self.tau = tau

        def chi(off):
            best = ONE
            for (a, s) in single_configs(r, tau, off):
                best = min(best, env.bd(a, s))
            return best
        self.chi_low = chi(None)
        self.chi_top = {off: chi(off) for off in range(2, r + 1)}
        sq = sigmaQ(r, tau)
        self.gmax = ONE
        for a0 in range(2, sq + 2):
            self.gmax = min(self.gmax, env.bd(a0, sq + a0))
        self.pg = {}
        self.w2 = {}
        for yoff in list(range(r + 1)) + [None]:
            best = env.zeta_r
            for (a, s) in pair_configs(r, tau, yoff):
                best = min(best, env.bd(a, s))
            self.pg[yoff] = best
            self.w2[yoff] = min(env.eps, mulup(env.rho, best))
        d2, d3, d4, d5 = tau
        self.high = {}
        for j in range(3, r + 1):
            # x1 at offsets 0..j-1 intersected with V2; tails live at offsets < j <= r, so caps at r are exact
            T2 = tails(env.ej[j], d3, d4, (r if d5 else 0), r)
            self.high[j] = sum(mulup(env.ej[j], T2[o]) for o in range(min(j, d2)))
        self.const = env.h + sum(self.high.values())


def gain_sets(r, tau, N):
    d2, d3, d4, d5 = tau
    n2 = d2 if d2 < r else N - 1
    n3 = d3 if d3 < r else N - 2
    n4 = d4 if d4 < r else N - 3
    n5 = 0 if d5 == 0 else N - 4
    n3 = min(n3, n2)
    n4 = min(n4, n3)
    n5 = min(n5, n4)
    return n2, n3, n4, n5


def core_term(env, cd, N):
    r = env.r
    t = N - r
    lam = [ONE - cd.chi_low] * (t - 1) + [ONE - cd.chi_top[off] for off in range(2, r + 1)]
    half = ONE >> 1
    A = [x for x in lam if x >= half]
    Bs = [x for x in lam if x < half]

    def Lf(g):
        v = sum(max(x, g) for x in A)
        if len(Bs) >= 2:
            v += len(Bs) * max(half, g)
        else:
            v += sum(max(x, g) for x in Bs)
        return v
    cand = {0, cd.gmax}
    for x in lam + [half]:
        if x <= cd.gmax:
            cand.add(x)
    return max(mulup(env.rho, g) - Lf(g) for g in cand)


_tail_cache = {}


def low_term(env, cd, N, cache):
    r = env.r
    t = N - r
    n2, n3, n4, n5 = gain_sets(r, cd.tau, N)
    key = (N, n3, n4, n5)
    T2 = cache.get(key)
    if T2 is None:
        T2 = cache[key] = tails(env.eps, n3, n4, n5, N)
    low = 0
    for o in range(n2):
        x1 = N - o
        cnt = min(t - 1, x1 - 1)
        if cnt <= 0:
            continue
        w = cd.w2[o if o <= r else None]
        low += cnt * (w + mulup(env.eps, T2[o] - ONE))
    return low


def B_value(env, cd, N, cache):
    return core_term(env, cd, N) + cd.const + low_term(env, cd, N, cache)


def N_range(r, p1, p2):
    x = 2 / p2 - 1
    nlo = max(r + 2, -((-x.numerator) // x.denominator))
    y = (p1 ** (1 - r) - p1) / (1 - p1)
    nhi = y.numerator // y.denominator
    return nlo, nhi
