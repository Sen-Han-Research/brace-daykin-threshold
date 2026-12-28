#!/usr/bin/env python3
"""Own generator of shifted (on the whole ground set), upward closed, non-trivial,
r-wise t-intersecting families on [n]; sets are bitmasks, element x <-> bit x-1."""
import random
from itertools import combinations


class Ctx:
    def __init__(self, n):
        self.n = n
        self.full = (1 << n) - 1
        self.pc = [bin(m).count("1") for m in range(1 << n)]
        # prefix missing counts
        self.miss = []
        for m in range(1 << n):
            v = []
            c = 0
            for x in range(n):
                if not (m >> x) & 1:
                    c += 1
                v.append(c)
            self.miss.append(tuple(v))

    def up_filter(self, g):
        """all sets G' with |X_k \\ G'| <= |X_k \\ G| for all k (Lemma dom: these must be members)"""
        mg = self.miss[g]
        return [m for m in range(1 << self.n) if all(a <= b for a, b in zip(self.miss[m], mg))]


def minimal_members(members, nbits):
    s = members if isinstance(members, (set, frozenset)) else set(members)
    out = []
    for m in s:
        mm = m
        ok = True
        while mm:
            b = mm & -mm
            if (m ^ b) in s:
                ok = False
                break
            mm ^= b
        if ok:
            out.append(m)
    return out


def min_inter_sizes(mins, amax, pc):
    """res[a] = minimum size of the intersection of a members (repetition allowed), a=1..amax,
    for the up-closed family with minimal members mins."""
    res = {}
    cur = set(mins)
    res[1] = min(pc[x] for x in cur)
    for a in range(2, amax + 1):
        cur = {x & y for x in cur for y in mins}
        # keep only inclusion-minimal-ish: dedupe is enough for small n
        res[a] = min(pc[x] for x in cur)
        if res[a] == 0:
            for b in range(a + 1, amax + 1):
                res[b] = 0
            break
    return res


def is_rwise(members, r, t, ctx):
    mins = minimal_members(members, ctx.n)
    cur = set(mins)
    if min(ctx.pc[x] for x in cur) < t:
        return False
    for a in range(2, r + 1):
        cur = {x & y for x in cur for y in mins}
        if min(ctx.pc[x] for x in cur) < t:
            return False
    return True


def check_family(members, r, t, ctx):
    """independent full re-check of all hypotheses (slow, direct definitions)"""
    n = ctx.n
    s = set(members)
    for m in s:                       # upward closed
        for x in range(n):
            if not (m >> x) & 1:
                assert (m | (1 << x)) in s
    for m in s:                       # shifted: j in F, i notin F, i<j
        for j in range(n):
            if (m >> j) & 1:
                for i in range(j):
                    if not (m >> i) & 1:
                        assert ((m ^ (1 << j)) | (1 << i)) in s
    assert is_rwise(s, r, t, ctx)
    inter = ctx.full
    for m in s:
        inter &= m
    assert ctx.pc[inter] < t          # non-trivial
    for x in range(t, n + 1):
        assert (ctx.full ^ (1 << (x - 1))) in s
    return True


def random_family(n, r, t, ctx, rng, tries=40, seedpat=True):
    N = t + r
    fam = {ctx.full}
    for x in range(t, n + 1):
        fam.add(ctx.full ^ (1 << (x - 1)))
    maxmiss = n - (N - 1)

    def attempt(g):
        nonlocal fam
        if g in fam:
            return
        new = fam | set(ctx.up_filter(g))
        if is_rwise(new, r, t, ctx):
            fam = new
    if seedpat:
        # force some alive patterns inside [N]
        for _ in range(rng.randint(0, 3)):
            k = rng.randint(2, min(4, maxmiss)) if maxmiss >= 2 else 1
            lo = rng.randint(1, N - k + 1)
            S = rng.sample(range(lo, N + 1), k)
            g = ctx.full
            for x in S:
                g ^= 1 << (x - 1)
            attempt(g)
    for _ in range(tries):
        u = rng.randint(1, maxmiss)
        # bias towards large elements
        pool = list(range(1, n + 1))
        wts = [1 + rng.random() * x for x in pool]
        S = set()
        while len(S) < u:
            S.add(rng.choices(pool, wts)[0])
        g = ctx.full
        for x in S:
            g ^= 1 << (x - 1)
        attempt(g)
    return fam


def frankl(n, r, t, d, ctx):
    L = t + r * d
    assert L <= n
    low = (1 << L) - 1
    return {m for m in range(1 << n) if L - ctx.pc[m & low] <= d}


def patterns_data(fam, n, N):
    """dict S(mask over [N]) -> list of Y (masks over Xi, shifted down by N bits)"""
    lowmask = (1 << N) - 1
    d = {}
    for m in fam:
        S = lowmask & ~m
        d.setdefault(S, []).append(m >> N)
    return d


def mixed_family(n, r, t, d, ctx, rng, cuts=3, tries=25):
    """start from the Frankl family K_d(r,t), remove a few random down-sets (w.r.t. domination/inclusion),
    then try random additions.  Result: shifted, up-closed, non-trivial, r-wise t-intersecting."""
    fam = frankl(n, r, t, d, ctx)
    for _ in range(rng.randint(1, cuts)):
        cand = [m for m in fam if n - ctx.pc[m] >= 2]
        if not cand:
            break
        g = rng.choice(cand)
        mg = ctx.miss[g]
        fam = {m for m in fam if not all(a >= b for a, b in zip(ctx.miss[m], mg))}
    maxmiss = n - (t + r - 1)
    for _ in range(tries):
        u = rng.randint(1, maxmiss)
        S = rng.sample(range(1, n + 1), u)
        g = ctx.full
        for x in S:
            g ^= 1 << (x - 1)
        if g in fam:
            continue
        new = fam | set(ctx.up_filter(g))
        if is_rwise(new, r, t, ctx):
            fam = new
    return fam
