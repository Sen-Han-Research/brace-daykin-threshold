#!/usr/bin/env python3
"""Independent brute force of Lemma S.
Families are represented by their MISSING sets M = {[n]\\F : F in F} as a boolean numpy array over bitmasks
(element x <-> bit x-1).  F shifted+upward closed  <=>  M down-closed and closed under moving an element to the
right.  M is generated as the union of 'dominated cones' of generators, and both properties are re-verified by
brute force over all masks.  r-wise t-intersecting <=> no r sets of M (repetition allowed) have a union with
more than n-t elements; verified by a DP over all reachable unions.
Usage: bf_lemmaS.py n r t nfam seed [mode]
"""
import sys, itertools, random
import numpy as np

def popcnt(a):
    a = a.copy(); c = np.zeros(a.shape, dtype=np.int64)
    while a.any():
        c += a & 1; a >>= 1
    return c

def cone(S, n, ALL, PREF):
    """all masks S' dominated by S: |S' cap [k]| <= |S cap [k]| for all k   (then [n]\\S' in F if [n]\\S in F)"""
    ok = np.ones(ALL.shape, dtype=bool)
    for k in range(1, n + 1):
        ok &= PREF[k] <= bin(S & ((1 << k) - 1)).count('1')
    return ok

def maximal(M, n, ALL):
    mx = M.copy()
    for b in range(n):
        has = (ALL >> b) & 1 == 0
        idx = ALL[has & M]
        sup = idx | (1 << b)
        mx[idx[M[sup]]] = False
    return ALL[mx]

def max_union(gens, a, nbits):
    """max popcount of a union of a sets from gens (masks); returns array reach of all unions"""
    size = 1 << nbits
    reach = np.zeros(size, dtype=bool); reach[0] = True
    for _ in range(a):
        new = np.zeros(size, dtype=bool)
        idx = np.nonzero(reach)[0]
        for g in gens:
            new[idx | g] = True
        reach = new
    return reach

def is_valid(M, n, r, t, ALL, PC):
    mx = maximal(M, n, ALL)
    reach = max_union(mx, r, n)
    return PC[reach].max() <= n - t

def check_struct(M, n, ALL):
    """brute-force re-verification: down-closed and right-shift closed"""
    idxM = ALL[M]
    for b in range(n):
        sub = idxM[(idxM >> b) & 1 == 1]
        if not M[sub & ~(1 << b)].all(): return False
        for c in range(b + 1, n):
            s2 = sub[(sub >> c) & 1 == 0]
            if not M[(s2 & ~(1 << b)) | (1 << c)].all(): return False
    return True

def gen_family(n, r, t, rng, ALL, PREF, PC, mode):
    N = t + r
    M = np.zeros(1 << n, dtype=bool)
    M |= cone(1 << (t - 1), n, ALL, PREF)          # [n]\{x} in F for x >= t
    if mode == 'thr':
        # weighted threshold family: missing sets with weight <= theta, weights decreasing
        for _ in range(200):
            w = sorted([rng.random() ** rng.choice([1, 2, 3]) for _ in range(n)], reverse=True)
            th = rng.uniform(0.2, 3.0)
            W = np.zeros(1 << n)
            for b in range(n): W += ((ALL >> b) & 1) * w[b]
            M2 = M | (W <= th)
            # threshold sets are down-closed and right-shift closed (weights decreasing)
            if is_valid(M2, n, r, t, ALL, PC): return M2
        return M
    tries = 0; added = 0
    target = rng.randint(2, 12)
    while tries < 60 and added < target:
        tries += 1
        k = rng.choice([2, 2, 2, 3, 3, 4, 5])
        if rng.random() < 0.5:
            S = rng.sample(range(n), k)
        else:   # biased: some elements inside [N], some outside
            kin = rng.randint(1, min(k, N)); S = rng.sample(range(N), kin) + rng.sample(range(N, n), min(k - kin, n - N))
        m = 0
        for x in S: m |= 1 << x
        if M[m]: continue
        M2 = M | cone(m, n, ALL, PREF)
        if is_valid(M2, n, r, t, ALL, PC):
            M = M2; added += 1
    return M

def max_sigma(alive, avail_mask, limit):
    """max over collections of pairwise disjoint alive patterns inside avail_mask with total size <= limit of (c-w)"""
    pats = [(P, bin(P).count('1')) for P in alive if P & ~avail_mask == 0 and bin(P).count('1') >= 2]
    best = 0
    def rec(start, used, c, sig):
        nonlocal best
        if sig > best: best = sig
        for j in range(start, len(pats)):
            P, k = pats[j]
            if P & used == 0 and c + k <= limit:
                rec(j + 1, used | P, c + k, sig + k - 1)
    rec(0, 0, 0, 0)
    return best

def main():
    n, r, t, nfam, seed = map(int, sys.argv[1:6]); mode = sys.argv[6] if len(sys.argv) > 6 else 'gen'
    rng = random.Random(seed)
    N = t + r; nx = n - N
    ALL = np.arange(1 << n, dtype=np.int64); PC = popcnt(ALL)
    PREF = [None] + [popcnt(ALL & ((1 << k) - 1)) for k in range(1, n + 1)]
    XALL = np.arange(1 << nx, dtype=np.int64); XPC = popcnt(XALL)
    stats = dict(fam=0, inst=0, fail=0, tight=0, fail_plus1=0, fail_a_plus1=0, inst_a_plus1=0, fail_c_plus1=0, inst_c_plus1=0)
    used = {}
    seen = set()
    for f in range(nfam):
        M = gen_family(n, r, t, rng, ALL, PREF, PC, mode)
        key = hash(M.tobytes())
        if key in seen: continue
        seen.add(key)
        assert check_struct(M, n, ALL), "family not shifted/up-closed"
        assert is_valid(M, n, r, t, ALL, PC), "not r-wise t-intersecting"
        for x in range(t, n + 1): assert M[1 << (x - 1)]
        stats['fam'] += 1
        Nmask = (1 << N) - 1
        alive = [P for P in range(1, 1 << N) if M[P]]
        for kap in (1, 2, 3):
            if kap > N: continue
            for Qt in itertools.combinations(range(N), kap):
                Q = sum(1 << x for x in Qt)
                # F_Q missing sets inside X
                MQ = M[Q | (XALL << N)]
                if not MQ.any(): continue        # F_Q empty: vacuous
                # maximal missing sets of F_Q
                mxs = [int(z) for z in XALL[MQ] if not any(((z >> b) & 1 == 0) and MQ[z | (1 << b)] for b in range(nx))]
                for extra_c in (0, 1):           # extra_c=1: mutated hypothesis c <= r+2-kappa (should fail sometimes)
                    lim = r + 1 - kap + extra_c
                    if lim < 0: continue
                    sig = max_sigma(alive, Nmask & ~Q, lim)
                    amax = sig + kap - 1 + (1 if extra_c == 0 else 0)   # a = sigma+kappa is the mutated (out of range) a
                    reach = np.zeros(1 << nx, dtype=bool); reach[0] = True
                    for a in range(1, amax + 1):
                        new = np.zeros(1 << nx, dtype=bool); idx = np.nonzero(reach)[0]
                        for g in mxs: new[idx | g] = True
                        reach = new
                        mn = nx - int(XPC[reach].max())      # min a-wise intersection in F_Q
                        s = sig + a * (kap - 1)
                        if extra_c == 1:
                            if a <= sig + kap - 1:
                                stats['inst_c_plus1'] += 1
                                if mn < s: stats['fail_c_plus1'] += 1
                            continue
                        if a == sig + kap:       # mutated range of a
                            stats['inst_a_plus1'] += 1
                            if mn < s: stats['fail_a_plus1'] += 1
                            continue
                        stats['inst'] += 1
                        kk = (kap, sig, a)
                        u = used.setdefault(kk, [0, 0])
                        u[0] += 1
                        if mn < s:
                            stats['fail'] += 1
                            print("FAILURE", n, r, t, Qt, sig, a, mn, s)
                        if mn < s + 1:
                            stats['tight'] += 1; stats['fail_plus1'] += 1; u[1] += 1
    print("n=%d r=%d t=%d mode=%s seed=%d:" % (n, r, t, mode, seed), stats)
    print("   (kappa,sigma,a): [instances, tight]  ", dict(sorted(used.items())))

if __name__ == "__main__":
    main()
