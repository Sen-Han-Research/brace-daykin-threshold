#!/usr/bin/env python3
"""End-to-end brute-force test of Proposition E3 on explicit families (own code).
For each shifted, upward closed, non-trivial r-wise t-intersecting family F on [n] with F not in K_1:
compute all g_S exactly as floats, the true D_k, the class tau, the true bracket Br(F), and compare with
every ingredient of E3 at several p:   g_{i} <= chi_i(tau);  g_{N-1,N} <= g_max(tau);  g_{m,x1} <= pg;
High_j(actual) <= High_j(tau);  Low(actual) <= Low(tau,N);  Br(F) <= B_tau(p,N)   (modes AK and KS).
usage: test_E3.py seed budget_s"""
import sys, time, random
from fractions import Fraction as Fr
import fam as Fm
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', 'src', 'E_second'))
import ref_core as C

PS = [Fr(1, 4), Fr(2, 5), Fr(9, 20), Fr(1, 2)]
TOL = 1e-9


def measures(pd, n, N, p):
    m = n - N
    q = 1 - p
    wt = [p ** bin(y).count("1") * q ** (m - bin(y).count("1")) for y in range(1 << m)]
    return {S: sum(wt[y] for y in ys) for S, ys in pd.items()}


def test_family(fam, n, r, t, stats, label=""):
    N = t + r
    pd = Fm.patterns_data(fam, n, N)
    xi_full = (1 << (n - N)) - 1
    alive = {S for S in pd if xi_full in pd[S]}
    if (3 << (N - 2)) not in alive:
        return False                      # F inside K_1
    D = []
    for k in range(2, 6):
        zk = None
        for z in range(1, N - k + 2):
            if (((1 << k) - 1) << (z - 1)) in alive:
                zk = z
                break
        D.append(0 if zk is None else N - zk - k + 2)
    # E2(c) and E2(b) sanity
    assert D[0] >= D[1] >= D[2] >= D[3] and D[0] >= 1
    for S in alive:
        el = [x + 1 for x in range(N) if (S >> x) & 1]
        for k in range(2, min(len(el), 5) + 1):
            assert N - D[k - 2] + 1 <= el[k - 1] <= N, ("E2(b) fails", el, D)
    tau = (min(D[0], r), min(D[1], r), min(D[2], r), min(D[3], 1))
    stats["classes"][tau] = stats["classes"].get(tau, 0) + 1
    for p in PS:
        pf = float(p); rho = (1 - pf) / pf
        g = measures(pd, n, N, pf)
        gs = lambda S: g.get(S, 0.0)
        # true bracket
        gain = 0.0; low = 0.0; high = {j: 0.0 for j in range(1, r + 1)}
        for S, v in g.items():
            k = bin(S).count("1")
            if k >= 2:
                term = rho ** (k - 1) * v
                gain += term
                mn = (S & -S).bit_length()
                if mn < t:
                    low += term
                else:
                    high[N - mn] += term
        delta = [1 - gs(1 << (i - 1)) for i in range(1, N + 1)]
        br = gain - sum(delta)
        for mode in ("AK", "KS"):
            env = C.Env(r, p, p, mode)
            cd = C.ClassData(env, tau)
            sc = float(C.ONE)
            def chk(name, actual, bound):
                stats["checks"] += 1
                if actual > bound + TOL:
                    stats["fail"] += 1
                    print("VIOLATION", name, label, "n,r,t", n, r, t, "p", p, mode, "tau", tau, "D", D, "actual", actual, "bound", bound,
                          "mins", sorted(Fm.minimal_members(fam, n)), flush=True)
                elif abs(actual - bound) < 1e-7:
                    stats["tight"][name] = stats["tight"].get(name, 0) + 1
            for i in range(1, N - 1):
                off = N - i if i >= t else None
                bnd = (cd.chi_low if off is None else cd.chi_top[off]) / sc
                chk("chi", gs(1 << (i - 1)), bnd)
            chk("gmax", gs(3 << (N - 2)), cd.gmax / sc)
            for m in range(1, t):
                for x1 in range(m + 1, N + 1):
                    off = N - x1
                    chk("pair", gs((1 << (m - 1)) | (1 << (x1 - 1))), cd.pg[off if off <= r else None] / sc)
            for j in range(3, r + 1):
                chk("high", high[j], cd.high[j] / sc)
            lowb = C.low_term(env, cd, N, {}) / sc
            chk("low", low, lowb)
            B = C.B_value(env, cd, N, {}) / sc
            chk("Br", br, B)
            key = (r, t, mode)
            sl = B - br
            if key not in stats["slack"] or sl < stats["slack"][key][0]:
                stats["slack"][key] = (sl, str(p), tau, n)
    return True


MIX = [(10, 4, 2, 2), (9, 4, 1, 2), (11, 4, 3, 2), (12, 5, 2, 2), (11, 5, 1, 2), (11, 3, 2, 3), (10, 3, 1, 3), (8, 3, 2, 2), (12, 4, 4, 2), (12, 3, 3, 3)]


def main():
    seed = int(sys.argv[1]); budget = float(sys.argv[2])
    rng = random.Random(seed)
    t0 = time.time()
    stats = {"classes": {}, "checks": 0, "fail": 0, "tight": {}, "slack": {}}
    nf = 0
    ctxs = {}
    def ctx(n):
        if n not in ctxs:
            ctxs[n] = Fm.Ctx(n)
        return ctxs[n]
    # Frankl families K_2, K_3 and their restrictions
    for (n, r, t, d) in [(10, 3, 2, 2), (10, 4, 2, 2), (12, 5, 2, 2), (11, 3, 2, 3), (11, 4, 3, 2), (12, 3, 3, 3)]:
        c = ctx(n)
        f = Fm.frankl(n, r, t, d, c)
        nf += test_family(f, n, r, t, stats, "frankl%d" % d)
    cfgs = [(9, 4, 2), (10, 4, 2), (10, 5, 2), (11, 5, 2), (10, 4, 3), (11, 4, 3), (11, 5, 3), (9, 3, 2), (10, 3, 3), (11, 4, 2), (12, 5, 2), (11, 4, 4), (8, 4, 1), (9, 5, 1)]
    i = 0
    while time.time() - t0 < budget:
        n, r, t = cfgs[i % len(cfgs)]; i += 1
        c = ctx(n)
        if i % 2 == 0:
            n, r, t, d = MIX[(i // 2) % len(MIX)]
            c = ctx(n)
            f = Fm.mixed_family(n, r, t, d, c, rng, cuts=rng.choice([1, 2, 4, 8]), tries=rng.choice([0, 10, 25]))
        else:
            f = Fm.random_family(n, r, t, c, rng, tries=rng.choice([10, 30, 60]))
        if i % 7 == 0:
            Fm.check_family(f, r, t, c)
        nf += test_family(f, n, r, t, stats, "rand")
    print("seed=%d generated=%d tested(F not in K_1)=%d checks=%d VIOLATIONS=%d" % (seed, i + 6, nf, stats["checks"], stats["fail"]))
    print("tight (|actual-bound|<1e-7):", stats["tight"])
    print("min slack B_tau - Br(F) by (r,t,mode): (slack, p, class, n)")
    for k in sorted(stats["slack"]):
        print("  ", k, stats["slack"][k])
    print("classes seen (tau: count):")
    for k in sorted(stats["classes"]):
        print("  ", k, stats["classes"][k])


if __name__ == '__main__':
    main()
