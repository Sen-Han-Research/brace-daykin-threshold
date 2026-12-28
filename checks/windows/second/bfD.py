#!/usr/bin/env python3
"""Independent brute-force test of Lemma X' and Corollary 1 (the lemma with windows and the options (LA'), (GA') of Section 6).
Families are represented by their sets of MISSING sets (bitmasks; element e <-> bit e-1).
F shifted+upward closed  <=>  missing-set family is a down-set of the order
     A <= B  iff  |A cap [k]| <= |B cap [k]| for all k          (Lemma dom).
usage: bfD.py mode seed timebudget [mut]
  mode = rand | exh ; mut in {none, exp1, ywin, acost}
"""
import sys, time, random, itertools, math
from fractions import Fraction as Fr
import numpy as np
from mpmath import mp, mpf
mp.dps = 50

mode = sys.argv[1]; seed = int(sys.argv[2]); budget = float(sys.argv[3]); MUT = sys.argv[4] if len(sys.argv) > 4 else "none"
rng = random.Random(seed)
PS = [Fr(1, 2), Fr(1, 3), Fr(2, 5), Fr(3, 5), Fr(7, 10), Fr(1, 4), Fr(4, 5)]

class Univ:
    def __init__(s, n):
        s.n = n; s.M = 1 << n
        bits = (np.arange(s.M)[:, None] >> np.arange(n)[None, :]) & 1
        s.cnt = np.cumsum(bits, axis=1)
        s.size = bits.sum(axis=1)
        s.down = np.zeros((s.M, s.M), dtype=bool)      # down[B] = {A : A <= B}
        for B in range(s.M):
            s.down[B] = np.all(s.cnt <= s.cnt[B], axis=1)
        s.idx = np.arange(s.M)
UN = {}
def univ(n):
    if n not in UN: UN[n] = Univ(n)
    return UN[n]

def covers(U, mem, r):
    """True iff some r members (missing sets) cover [n]."""
    n = U.n; full = U.M - 1
    mx = mem.copy()
    for e in range(n):
        woe = U.idx[(U.idx >> e) & 1 == 0]
        mx[woe] &= ~mem[woe | (1 << e)]
    gens = U.idx[mx]
    reach = np.zeros(U.M, dtype=bool); reach[0] = True
    for _ in range(r):
        cur = U.idx[reach]
        new = reach.copy()
        for b in gens: new[cur | b] = True
        if new[full]: return True
        if (new == reach).all(): break
        reach = new
    return False

def rand_family(n, r, style):
    U = univ(n); N = r + 1
    mem = U.down[1].copy()                 # all singletons + empty: non-trivial
    assert mem[1 << (n - 1)] and mem[0]
    rej = np.zeros(U.M, dtype=bool)
    cand = [m for m in range(U.M) if 2 <= U.size[m] <= n - r]
    if style == 0: rng.shuffle(cand)
    elif style == 1: cand.sort(key=lambda m: (-U.size[m] + rng.random() * 2))
    elif style == 2: cand.sort(key=lambda m: (bin(m & ((1 << N) - 1)).count("1") + rng.random() * 1.5))
    elif style == 3: cand.sort(key=lambda m: (-bin(m & ((1 << N) - 1)).count("1") + rng.random() * 1.5))
    else: cand.sort(key=lambda m: (U.size[m] + 3 * rng.random()))
    stop = rng.random() < 0.25             # sometimes non-maximal
    kmax = rng.randrange(5, 60)
    k = 0
    for m in cand:
        if mem[m] or rej[m]: continue
        new = mem | U.down[m]
        if covers(U, new, r): rej |= U.down[:, m]      # everything above m
        else:
            mem = new; k += 1
            if stop and k >= kmax: break
    return mem

def exh_families(n, r, limit):
    """all down-sets containing {1} that are r-wise intersecting (DFS), up to limit."""
    U = univ(n)
    order = sorted(range(U.M), key=lambda m: (int(U.down[m].sum()), m))    # linear extension
    base = U.down[1].copy()
    order = [m for m in order if not base[m]]
    out = []
    def rec(i, mem, banned):
        if len(out) >= limit: return
        while i < len(order) and (banned[order[i]] or mem[order[i]]): i += 1
        if i == len(order): out.append(mem.copy()); return
        m = order[i]
        lower = U.down[m].copy(); lower[m] = False
        if (lower & ~mem).any():            # not all predecessors present -> cannot include now
            rec(i + 1, mem, banned | U.down[:, m]); return
        new = mem.copy(); new[m] = True
        if not covers(U, new, r): rec(i + 1, new, banned)
        rec(i + 1, mem, banned | U.down[:, m])
    rec(0, base, np.zeros(U.M, dtype=bool))
    return out

AL = {}
def alpha(a, p):
    key = (a, p)
    if key in AL: return AL[key]
    q = 1 - p
    if a * q <= 1: v = mpf(1)
    else:
        P = mpf(p.numerator) / p.denominator; Q = 1 - P
        lo = mpf(0); hi = (1 / (a * Q)) ** (mpf(1) / (a - 1))      # minimiser of psi
        for _ in range(170):
            mid = (lo + hi) / 2
            if P + Q * mid ** a - mid > 0: lo = mid
            else: hi = mid
        v = hi
    AL[key] = v; return v

stats = dict(fam=0, inst=0, nontriv=0, viol=0, cor=0, cornon=0, corviol=0, ej=0, ejviol=0, minslack=mpf(10), maxratio=mpf(0), ties=0, win_inst=0, win_nontriv_gpos=0, win_viol=0, win_maxratio=mpf(0))
def test_family(n, r, mem):
    U = univ(n); N = r + 1; T = n - N
    stats["fam"] += 1
    lowmask = (1 << N) - 1
    def yk(k):
        for y in range(1, n - k + 2):
            if mem[((1 << k) - 1) << (y - 1)]: return y
        return 10 ** 9
    Y = {k: yk(k) for k in (2, 3, 4)}
    alive = [P for P in range(1, 1 << N) if mem[P]]
    for p in rng.sample(PS, 3):
        q = 1 - p; rho = q / p
        # exact g_S
        wt = [q ** k * p ** (T - k) for k in range(T + 1)]
        g = {}
        for S in range(1, 1 << N):
            tot = Fr(0)
            if mem[S]:
                for Tm in range(1 << T):
                    if mem[S | (Tm << N)]: tot += wt[bin(Tm).count("1")]
            g[S] = tot
        # ---------- Lemma X'
        confs = []
        for v in range(0, 4):
            for _ in range(40 if v else 1):
                Ps = []; Um = 0; ok = True
                for __ in range(v):
                    c = [P for P in alive if P & Um == 0]
                    if not c: ok = False; break
                    P = rng.choice(c); Ps.append(P); Um |= P
                if ok: confs.append((tuple(Ps), Um))
        confs = list(set(confs))
        wins_all = [()] + [((k, w),) for k in (2, 3, 4) for w in (1, 2, 3)] + \
                   [((k1, w1), (k2, w2)) for k1 in (2, 3, 4) for k2 in (2, 3, 4) for w1 in (1, 2) for w2 in (1, 2)]
        for Ps, Um in confs:
            v = len(Ps); sigma = bin(Um).count("1") - v
            X = [e for e in range(1, n + 1) if not (Um >> (e - 1)) & 1]
            freeN = [e for e in X if e <= N]
            Ss = [S for S in range(1, 1 << N) if S & Um == 0]
            if len(Ss) > 40: Ss = rng.sample(Ss, 40)
            for S in Ss:
                m = (S & -S).bit_length()
                t = X.index(m) + 1
                for wins in wins_all:
                    W = sum(w for k, w in wins); L = sum(k * w for k, w in wins)
                    a = N - v - W - t
                    if MUT == "acost": a += 1
                    if a < 2: continue
                    # window condition
                    rk = t + a; okw = True
                    for k, w in wins:
                        for rr in range(rk, rk + k * w):
                            if rr <= len(X):
                                yy = Y[k] - (1 if MUT == "ywin" else 0)
                                if X[rr - 1] < yy: okw = False
                        rk += k * w
                    if not okw: continue
                    h = sigma + (L - W) + a * (bin(S).count("1") - 1) + (1 if MUT == "exp1" else 0)
                    stats["inst"] += 1
                    if h == 0: continue
                    bound = alpha(a, p) ** h
                    if bound < 1: stats["nontriv"] += 1
                    gs = mpf(g[S].numerator) / g[S].denominator
                    sl = bound - gs
                    if sl < stats["minslack"]: stats["minslack"] = sl
                    if gs / bound > stats["maxratio"]: stats["maxratio"] = gs / bound
                    if abs(sl) < mpf(10) ** -40 and bound < 1: stats["ties"] += 1
                    if wins:
                        stats["win_inst"] += 1
                        if bound < 1 and gs > 0: stats["win_nontriv_gpos"] += 1
                        if gs / bound > stats["win_maxratio"]: stats["win_maxratio"] = gs / bound
                        if sl < -mpf(10) ** -40: stats["win_viol"] += 1
                    if sl < -mpf(10) ** -40:
                        stats["viol"] += 1
                        if stats["viol"] <= 5:
                            print("VIOLATION X'", dict(n=n, r=r, p=str(p), Ps=Ps, S=S, wins=wins, a=a, h=h, g=float(gs), bound=float(bound), Y=Y,
                                                       fam=[int(x) for x in U.idx[mem] if U.size[x] >= 2][:60]), flush=True)
        # ---------- Corollary 1 (needs F not inside BD_r)
        if Y[2] <= N - 1 and MUT in ("none", "corw", "cora"):
            D = N - Y[2]
            pairs = [P for P in alive if bin(P).count("1") == 2]
            def match(av, start):
                best = 0
                for i in range(start, len(pairs)):
                    if pairs[i] & av == 0: best = max(best, 1 + match(av | pairs[i], i + 1))
                return best
            E = match(0, 0)
            assert (D + 1) // 2 <= E <= D, (D, E)
            for j in range(1, r + 1):
                m = N - j
                ej = min(j, D) if j <= 2 * E else E
                # candidates claim
                cand = 0
                for S in alive:
                    if (S & -S).bit_length() == m and bin(S).count("1") >= 2: cand |= S & ~(1 << (m - 1))
                stats["ej"] += 1
                if bin(cand).count("1") > ej:
                    stats["ejviol"] += 1; print("VIOLATION e_j", n, r, j, D, E, bin(cand))
                gain = Fr(0)
                for R in range(1, 1 << j):
                    S = (1 << (m - 1)) | (R << m)
                    gain += rho ** bin(R).count("1") * g[S]
                delta = 1 - g[1 << (m - 1)]
                for w in range(1, D + 1 + (1 if MUT == "corw" else 0)):
                    a0 = j - w
                    if a0 < 2: continue
                    if MUT == "cora": a0 += 1
                    al = alpha(a0, p); ze = al ** a0
                    stats["cor"] += 1
                    lb = 1 - al ** w
                    ub = al ** w * ((1 + mpf(rho.numerator) / rho.denominator * ze) ** ej - 1)
                    if al < 1: stats["cornon"] += 1
                    dm = mpf(delta.numerator) / delta.denominator; gm = mpf(gain.numerator) / gain.denominator
                    if dm < lb - mpf(10) ** -40 or gm > ub + mpf(10) ** -40:
                        stats["corviol"] += 1
                        print("VIOLATION Cor1", dict(n=n, r=r, p=str(p), j=j, w=w, D=D, E=E, delta=float(dm), lb=float(lb), gain=float(gm), ub=float(ub)), flush=True)

t0 = time.time()
if mode == "exh":
    for (n, r, lim) in [(4, 3, 10**6), (5, 3, 10**6), (6, 3, 10**6), (5, 4, 10**6), (6, 4, 10**6), (7, 4, 4000), (7, 3, 4000), (6, 5, 10**6), (7, 5, 10**6), (8, 5, 3000)]:
        if time.time() - t0 > budget: print("budget reached before", n, r); break
        fams = exh_families(n, r, lim)
        print("exhaustive n=%d r=%d: %d families%s" % (n, r, len(fams), " (TRUNCATED at limit)" if len(fams) >= lim else ""), flush=True)
        k = 0
        for mem in fams:
            if time.time() - t0 > budget: print("  budget reached after %d families of this case" % k); break
            test_family(n, r, mem); k += 1
else:
    cases = [(n, r) for r in (3, 4, 5, 6, 7) for n in range(r + 2, 12)]
    while time.time() - t0 < budget:
        n, r = rng.choice(cases)
        if n >= 11 and rng.random() < 0.6: continue
        mem = rand_family(n, r, rng.randrange(5))
        test_family(n, r, mem)
print("DONE mode=%s seed=%d mut=%s time=%.0fs" % (mode, seed, MUT, time.time() - t0), {k: (float(v) if k in ("minslack", "maxratio", "win_maxratio") else v) for k, v in stats.items()})
