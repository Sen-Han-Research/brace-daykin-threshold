#!/usr/bin/env python3
"""Own brute force.  Families on [n], shifted on the WHOLE ground set, upward closed,
non-trivial, 4-wise t-intersecting.  Element x <-> bit x-1.  Written from scratch (numpy bit arrays).
Usage: bf_G.py SEED BUDGET_SECONDS
Tests (r=4):
 ID   identity  mu(F)-mu(K1) = p^{N-1} q Br - p^N (1-g_empty)            (=> (diff))
 BR1  Br <= rho g - sum_{i<=N-2} delta_i + C_4(rho) + Low                (Lemma brlemma, p<=1/2)
 BR2  sum_{i<=N-2} delta_i >= (N-2) max(g,1/2)
 SB   Low_m <= beta^{min(D,N-m)}-1 (Lemma S(b));  LA: Low <= (t-1)(beta^D-1);  LB: Low <= N phi(N eps)
 S1   D>=5  => F_{i} 2-wise 2-intersecting for all i<=N-2 (combinatorial), and g_i <= (p/q)^2
 S2   D>=3  => F_{N-1,N} 2-wise 3-intersecting (combinatorial), and g <= (p/q)^3
 (negative controls: how often S1 fails for D<=4 and S2 fails for D<=2)
 FIN  Lemma G itself: N>=6, 1/(N-1)<=p<=1/5  => mu(F) <= mu(K1), '<' unless F=K1
 E2E  N>=10, 2/(N+1)<p<=1/5: Br<0 and the crude bound of the proof (region A; region B needs N>=28)
"""
import sys, time, math, random
import numpy as np

R = 4
TOL = 1e-11


class Ctx:
    def __init__(s, n):
        s.n = n
        s.size = 1 << n
        idx = np.arange(s.size, dtype=np.int64)
        s.idx = idx
        s.pc = np.zeros(s.size, dtype=np.int16)
        s.M = np.zeros((s.size, n), dtype=np.int8)  # prefix numbers of missing elements
        c = np.zeros(s.size, dtype=np.int8)
        for x in range(n):
            bit = (idx >> x) & 1
            s.pc += bit.astype(np.int16)
            c = c + (1 - bit).astype(np.int8)
            s.M[:, x] = c

    def filt(s, g):
        """shift/up filter of g: all m whose prefix-missing counts are <= those of g (Lemma dom)"""
        return np.all(s.M <= s.M[g], axis=1)

    def upclose(s, arr):
        a = arr.copy()
        for x in range(s.n):
            b = 1 << x
            lo = s.idx[(s.idx & b) == 0]
            a[lo | b] |= a[lo]
        return a

    def mins(s, mem):
        mn = mem.copy()
        for x in range(s.n):
            b = 1 << x
            hi = s.idx[(s.idx & b) != 0]
            mn[hi] &= ~mem[hi ^ b]
        return s.idx[mn]

    def min_pair(s, mem):
        """min |A & B| over A,B in up-closed mem"""
        mn = s.mins(mem)
        if len(mn) == 0:
            return None
        best = 10 ** 9
        for i in range(0, len(mn), 2000):
            v = (mn[i:i + 2000, None] & mn[None, :])
            best = min(best, int(s.pc[v].min()))
        return best

    def two_fold(s, mem):
        """membership array of {A & B}: an up-closed family"""
        mn = s.mins(mem)
        arr = np.zeros(s.size, dtype=bool)
        for i in range(0, len(mn), 2000):
            v = (mn[i:i + 2000, None] & mn[None, :])
            arr[np.unique(v)] = True
        return s.upclose(arr)

    def min4(s, mem):
        return s.min_pair(s.two_fold(mem))


def is_shifted_up(ctx, mem):
    n = ctx.n
    idx = ctx.idx
    for x in range(n):
        b = 1 << x
        lo = idx[(idx & b) == 0]
        if not np.all(mem[lo | b] >= mem[lo]):
            return False
    for i in range(n):
        for j in range(i + 1, n):
            bi, bj = 1 << i, 1 << j
            sel = idx[((idx & bj) != 0) & ((idx & bi) == 0)]
            if not np.all(mem[(sel ^ bj) | bi] >= mem[sel]):
                return False
    return True


def alpha(a, p):
    x = 0.0
    for _ in range(100000):
        y = p + (1 - p) * x ** a
        if abs(y - x) < 1e-17:
            break
        x = y
    return y


def C4(p):
    q = 1 - p
    rho = q / p
    h = 2 * (rho - 1) * min(rho ** -2, .5) + min(rho ** -2, .5 * rho * rho)
    return h + sum((alpha(j, p) / p) ** j - 1 for j in (3, 4))


stats = {}


def cnt(k, v=1):
    stats[k] = stats.get(k, 0) + v


viol = []
worst = {'E2E_Br': -1e9, 'FIN': -1e9, 'BR1': -1e9, 'S1g': -1e9, 'S2g': -1e9, 'crudeA': -1e9}


def analyse(ctx, mem, t, tag):
    n = ctx.n
    N = t + R
    if n < N:
        return
    fullN = (1 << N) - 1
    m = n - N
    k1 = np.zeros(ctx.size, dtype=bool)
    k1[:] = (N - ctx.pc[ctx.idx & fullN]) <= 1
    inK1 = bool(np.all(k1 >= mem))
    isK1 = bool(np.all(k1 == mem))
    tab = mem.reshape(1 << m, 1 << N)  # rows Y, columns low pattern (present elements of [N])
    ypc = ctx.pc[:1 << m].astype(float)
    Sidx = np.arange(1 << N)
    comp = fullN ^ Sidx  # column of pattern S
    spc = ctx.pc[:1 << N][Sidx]
    alive = mem[((1 << n) - 1) ^ Sidx]
    # D
    y0 = None
    for y in range(1, N):
        if alive[(1 << (y - 1)) | (1 << y)]:
            y0 = y
            break
    D = N - y0 if y0 else 0
    assert (D >= 1) == (not inK1)
    lowbit = np.zeros(1 << N, dtype=int)
    for S in range(1, 1 << N):
        lowbit[S] = (S & -S).bit_length()  # min S, 1-indexed
    cnt('families')
    cnt('families_notin_K1', 0 if inK1 else 1)
    # combinatorial S1, S2 (independent of p)
    Yall = ctx.idx[:1 << m]
    sub = Ctx_cache(m)

    def fam_S(S):
        return tab[:, fullN ^ S].copy()

    if not inK1 and N >= 6:
        for i in range(1, N - 1):
            fi = fam_S(1 << (i - 1))
            if fi.any():
                mp = sub.min_pair(fi) if m > 0 else 0
                ok = mp >= 2
                if D >= 5:
                    cnt('S1_inst')
                    if mp == 2:
                        cnt('S1_equality')
                    if not ok:
                        viol.append(('S1', tag, n, t, i, D, mp))
                elif not ok:
                    cnt('S1_fails_when_D<=4(neg.control)')
        Q = (1 << (N - 2)) | (1 << (N - 1))
        fq = fam_S(Q)
        if fq.any():
            mp = sub.min_pair(fq) if m > 0 else 0
            if D >= 3:
                cnt('S2_inst')
                if mp == 3:
                    cnt('S2_equality')
                if mp < 3:
                    viol.append(('S2', tag, n, t, D, mp))
            elif mp < 3:
                cnt('S2_fails_when_D<=2(neg.control)')
    plist = [0.05, 0.1, 1 / 6, 0.185, 0.19, 0.2, 0.3, 0.4, 0.5]
    if N >= 6:
        plist += [1 / (N - 1), 2 / (N + 1), (2 / (N + 1) + 0.2) / 2]
    for p in sorted(set(plist)):
        q = 1 - p
        rho = q / p
        w = p ** ypc * q ** (m - ypc)
        G = w @ tab  # by column
        gS = G[comp]  # by pattern
        mu = float((p ** ctx.pc.astype(float) * q ** (n - ctx.pc.astype(float)))[mem].sum())
        muK1 = p ** (N - 1) * (N - (N - 1) * p)
        # FIN
        if N >= 6 and 1 / (N - 1) - 1e-15 <= p <= 0.2 + 1e-15 and p ** 3 * (N * q + p) <= 1:
            cnt('FIN_inst')
            rel = (mu - muK1) / muK1
            if not isK1:
                worst['FIN'] = max(worst['FIN'], rel)
            if rel > 1e-12 or (not isK1 and rel > -1e-9):
                viol.append(('FIN', tag, n, t, p, rel, isK1))
        if inK1:
            continue
        delta = np.array([1 - gS[1 << (i - 1)] for i in range(1, N + 1)])
        big = spc >= 2
        terms = np.where(big, rho ** (spc - 1.0) * gS, 0.0)
        Br = terms.sum() - delta.sum()
        # ID
        cnt('ID_inst')
        if abs((mu - muK1) - (p ** (N - 1) * q * Br - p ** N * (1 - gS[0]))) > 1e-12 * muK1 * max(1, abs(Br)):
            viol.append(('ID', tag, n, t, p))
        g = gS[(1 << (N - 2)) | (1 << (N - 1))]
        Low = terms[big & (lowbit < t)].sum()
        c4 = C4(p)
        beta = alpha(R, p) / p
        eps = beta - 1
        sdl = delta[:N - 2].sum()
        cnt('BR_inst')
        b1 = Br - (rho * g - sdl + c4 + Low)
        worst['BR1'] = max(worst['BR1'], b1)
        if b1 > TOL:
            viol.append(('BR1', tag, n, t, p, b1))
        if sdl < (N - 2) * max(g, .5) - TOL:
            viol.append(('BR2', tag, n, t, p))
        for mm in range(1, t):
            Lm = terms[big & (lowbit == mm)].sum()
            cnt('SB_inst')
            if Lm > beta ** min(D, N - mm) - 1 + TOL:
                viol.append(('SB', tag, n, t, p, mm))
        if Low > (t - 1) * (beta ** D - 1) + TOL:
            viol.append(('LA', tag, n, t, p))
        th = N * eps
        if Low > N * (math.exp(th) - 1 - th) / th + TOL:
            viol.append(('LB', tag, n, t, p))
        a2 = p / q
        if D >= 5:
            for i in range(1, N - 1):
                cnt('S1g_inst')
                d = gS[1 << (i - 1)] - a2 ** 2
                worst['S1g'] = max(worst['S1g'], d)
                if d > TOL:
                    viol.append(('S1g', tag, n, t, p, i, d))
        if D >= 3:
            cnt('S2g_inst')
            d = g - a2 ** 3
            worst['S2g'] = max(worst['S2g'], d)
            if d > TOL:
                viol.append(('S2g', tag, n, t, p, d))
        # E2E
        if N >= 10 and 2 / (N + 1) < p <= 0.2 + 1e-15:
            cnt('E2E_inst')
            worst['E2E_Br'] = max(worst['E2E_Br'], Br)
            if Br >= 0:
                viol.append(('E2E', tag, n, t, p, Br))
            gam = q * p ** 3
            if (N - 1) * gam <= 1 / 6:
                crude = -(N - 3) / 4 + 0.68 + 0.1867 * (N - 5)
                worst['crudeA'] = max(worst['crudeA'], Br - crude)
                if Br > crude:
                    viol.append(('crudeA', tag, n, t, p, Br, crude))
            else:
                cnt('regionB_inst')


_cc = {}


def Ctx_cache(m):
    if m not in _cc:
        _cc[m] = Ctx(m)
    return _cc[m]


def k1_family(ctx, t):
    N = t + R
    return (N - ctx.pc[ctx.idx & ((1 << N) - 1)]) <= 1


def frankl(ctx, t, d):
    L = t + R * d
    assert L <= ctx.n
    return (L - ctx.pc[ctx.idx & ((1 << L) - 1)]) <= d


def random_family(ctx, t, rng, mode, steps):
    n = ctx.n
    N = t + R
    full = ctx.size - 1
    if mode == 0:  # start from sets missing at most one element
        mem = ctx.filt(full ^ 1)
    elif mode == 1:  # start from K_1
        mem = k1_family(ctx, t).copy()
    else:  # start from a 'pair' generator: [n] minus {y,y+1} minus a tail
        mem = ctx.filt(full ^ 1)
    acc = 0
    for s in range(steps):
        r = rng.random()
        if mode == 2 and s < 6 or r < 0.3:
            # miss a pair inside [N] (to get large D) and possibly a few elements outside [N]
            y = rng.randint(1, N - 1)
            z = rng.randint(y + 1, N)
            g = full ^ (1 << (y - 1)) ^ (1 << (z - 1))
            for x in range(N + 1, n + 1):
                if rng.random() < 0.3:
                    g ^= 1 << (x - 1)
        elif r < 0.6:
            k = rng.randint(1, 3)
            g = full
            for x in rng.sample(range(1, N + 1), k):
                g ^= 1 << (x - 1)
            for x in range(N + 1, n + 1):
                if rng.random() < 0.5:
                    g ^= 1 << (x - 1)
        else:
            k = rng.randint(2, max(2, n // 3))
            g = full
            for x in rng.sample(range(1, n + 1), k):
                g ^= 1 << (x - 1)
        if mem[g]:
            continue
        new = mem | ctx.filt(g)
        if ctx.min4(new) >= t:
            mem = new
            acc += 1
    return mem


def main():
    seed = int(sys.argv[1])
    budget = float(sys.argv[2])
    rng = random.Random(seed)
    t0 = time.time()
    # deterministic families first
    det = []
    for t in range(1, 8):
        for d in (2, 3):
            n = t + R * d
            if n <= 14:
                det.append((n, t, d))
    for (n, t, d) in det:
        ctx = Ctx_cache(n)
        mem = frankl(ctx, t, d)
        assert ctx.min4(mem) >= t and is_shifted_up(ctx, mem)
        analyse(ctx, mem, t, 'K_%d(4,%d)' % (d, t))
        # K_d padded: n larger
        if n + 1 <= 14:
            ctx2 = Ctx_cache(n + 1)
            mem2 = frankl(ctx2, t, d)
            analyse(ctx2, mem2, t, 'K_%d(4,%d)+1' % (d, t))
        cnt('frankl')
    for t in range(2, 9):
        for n in range(t + R, min(14, t + R + 3) + 1):
            ctx = Ctx_cache(n)
            analyse(ctx, k1_family(ctx, t), t, 'K_1')
    print('deterministic done %.1fs' % (time.time() - t0), flush=True)
    configs = [(2, 9), (2, 10), (2, 11), (2, 12), (3, 10), (3, 11), (3, 12), (4, 11), (4, 12), (4, 13), (5, 12), (5, 13),
               (6, 11), (6, 12), (6, 13), (7, 12), (7, 13), (8, 13), (8, 14), (6, 14), (1, 8), (1, 9)]
    it = 0
    checked_shift = 0
    while time.time() - t0 < budget:
        t, n = configs[it % len(configs)]
        mode = rng.randint(0, 2)
        ctx = Ctx_cache(n)
        mem = random_family(ctx, t, rng, mode, steps=rng.randint(6, 30))
        it += 1
        if it % 7 == 0:  # audit the generator itself
            assert is_shifted_up(ctx, mem)
            assert ctx.min4(mem) >= t
            full = ctx.size - 1
            assert all(mem[full ^ (1 << x)] for x in range(n))  # non-trivial
            checked_shift += 1
        analyse(ctx, mem, t, 'rnd(seed=%d,it=%d,mode=%d)' % (seed, it, mode))
    print('seed', seed, 'random families', it, 'generator audits', checked_shift, 'time %.0fs' % (time.time() - t0))
    for k in sorted(stats):
        print('  %-40s %d' % (k, stats[k]))
    print('  worst values (must be <=0, resp. <0 for E2E_Br/FIN):', worst)
    print('VIOLATIONS:', len(viol))
    for v in viol[:40]:
        print('   ', v)


if __name__ == '__main__':
    main()
