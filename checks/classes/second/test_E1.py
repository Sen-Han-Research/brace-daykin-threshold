#!/usr/bin/env python3
"""Brute-force test of Lemma E1 (own code).  For every family, every Q subset of [N] with |Q|<=3,
every collection of pairwise disjoint non-empty ALIVE patterns P_l in [N]\\Q (singletons included) with
c<=r+1-kappa, the maximal e (J' = elements of J larger than min Q, J in [t,N]\\(Q u P)), and every
1<=a0<=sigma+kappa-1:  check that any a=a0+e members of F_Q have >= s=sigma+a0(kappa-1) common elements.
usage: test_E1.py mode seed budget_s   (mode: random | frankl)"""
import sys, time, random
from itertools import combinations
import fam as Fm


def disjoint_collections(blocks, cmax):
    blocks = sorted(blocks, key=lambda b: b & -b)

    def rec(start, used, c, w):
        yield used, c, w
        for idx in range(start, len(blocks)):
            b = blocks[idx]
            if b & used:
                continue
            k = bin(b).count("1")
            if c + k > cmax:
                continue
            low = b & -b
            nxt = idx + 1
            while nxt < len(blocks) and (blocks[nxt] & -blocks[nxt]) <= low:
                nxt += 1
            yield from rec(nxt, used | b, c + k, w + 1)
    yield from rec(0, 0, 0, 0)


def test_family(fam, n, r, t, ctx, stats):
    N = t + r
    pd = Fm.patterns_data(fam, n, N)
    xi_full = (1 << (n - N)) - 1
    alive = [S for S in pd if S != 0 and xi_full in pd[S]]
    topmask = ((1 << N) - 1) & ~((1 << (t - 1)) - 1)       # [t,N]
    pcx = ctx.pc
    for kappa in (1, 2, 3):
        for Qc in combinations(range(N), kappa):
            Q = sum(1 << x for x in Qc)
            if Q not in pd:
                continue                                   # F_Q empty: nothing to check
            mins = Fm.minimal_members(pd[Q], n - N)
            mi = Fm.min_inter_sizes(mins, r, pcx)
            minQ = Qc[0]
            blocks = [S for S in alive if S & Q == 0]
            seen = set()
            for used, c, w in disjoint_collections(blocks, r + 1 - kappa):
                sigma = c - w
                avail = topmask & ~(Q | used)
                jsize = r + 1 - kappa - c
                assert bin(avail).count("1") >= jsize
                bigger = bin(avail >> (minQ + 1)).count("1")
                e = min(jsize, bigger)
                key = (sigma, e)
                if key in seen:
                    continue
                seen.add(key)
                for a0 in range(1, sigma + kappa):
                    a = a0 + e
                    s = sigma + a0 * (kappa - 1)
                    assert a <= r
                    got = mi[a]
                    k4 = (kappa, sigma, e, a0)
                    st = stats.setdefault(k4, [0, 0, 0])
                    st[0] += 1
                    if got == s:
                        st[1] += 1
                    if got < s:
                        st[2] += 1
                        print("FAILURE", n, r, t, "Q", Qc, "sigma", sigma, "e", e, "a0", a0, "s", s, "got", got,
                              "mins", sorted(Fm.minimal_members(fam, n)), flush=True)


MIX = [(10, 4, 2, 2), (9, 4, 1, 2), (11, 4, 3, 2), (12, 5, 2, 2), (11, 5, 1, 2), (11, 3, 2, 3), (10, 3, 1, 3), (8, 3, 2, 2), (12, 4, 4, 2), (12, 3, 3, 3)]


def main():
    mode = sys.argv[1]; seed = int(sys.argv[2]); budget = float(sys.argv[3])
    rng = random.Random(seed)
    t0 = time.time()
    stats = {}
    nf = 0
    if mode == "frankl":
        cfgs = [(n, r, t, d) for (n, r, t, d) in [(9, 3, 1, 2), (10, 3, 2, 2), (11, 4, 1, 2), (12, 4, 2, 2), (12, 5, 1, 2),
                                                    (12, 5, 2, 2), (11, 3, 1, 3), (12, 3, 2, 3), (13, 4, 1, 3), (12, 3, 3, 2),
                                                    (13, 3, 1, 4), (14, 3, 2, 4), (14, 4, 2, 3), (16, 5, 1, 3)]]
        for (n, r, t, d) in cfgs:
            ctx = Fm.Ctx(n)
            f = Fm.frankl(n, r, t, d, ctx)
            Fm.check_family(f, r, t, ctx)
            test_family(f, n, r, t, ctx, stats); nf += 1
            print("frankl", n, r, t, d, "done", round(time.time() - t0, 1), flush=True)
    else:
        cfgs = [(8, 3, 1), (9, 3, 2), (9, 4, 1), (10, 4, 2), (10, 3, 3), (10, 5, 1), (11, 5, 2), (11, 4, 3), (11, 3, 2), (12, 5, 2), (12, 4, 2)]
        ctxs = {}
        i = 0
        while time.time() - t0 < budget:
            n, r, t = cfgs[i % len(cfgs)]; i += 1
            if n not in ctxs:
                ctxs[n] = Fm.Ctx(n)
            ctx = ctxs[n]
            if i % 2 == 0:
                n, r, t, d = MIX[(i // 2) % len(MIX)]
                if n not in ctxs:
                    ctxs[n] = Fm.Ctx(n)
                ctx = ctxs[n]
                f = Fm.mixed_family(n, r, t, d, ctx, rng, cuts=rng.choice([1, 2, 4, 8]), tries=rng.choice([0, 10, 25]))
            else:
                f = Fm.random_family(n, r, t, ctx, rng, tries=rng.choice([20, 50]))
            if i % 5 == 0:
                Fm.check_family(f, r, t, ctx)
            test_family(f, n, r, t, ctx, stats); nf += 1
    tot = [sum(v[j] for v in stats.values()) for j in range(3)]
    print("mode=%s seed=%d families=%d instances=%d tight=%d FAILURES=%d" % (mode, seed, nf, tot[0], tot[1], tot[2]))
    print("(kappa,sigma,e,a0): [instances, tight, failures]")
    for k in sorted(stats):
        print("  ", k, stats[k])


if __name__ == '__main__':
    main()
