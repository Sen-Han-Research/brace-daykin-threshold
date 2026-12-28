#!/usr/bin/env python3
r"""Brute-force test of the sharpened savings lemma (Lemma S of the paper) on random small families.
SANITY TEST ONLY, not a proof.

Family: F subset of 2^[n], shifted, upward closed, r-wise t-intersecting, containing [n]\{i} for all i>=t
and the set [n]\{N-1,N}, N=t+r (so F is not inside K_1(r,t)).  All of this is re-verified for each family.

Tested statement: Q subset of [N], |Q| in {1,2,3}; P_1..P_w pairwise disjoint alive patterns inside [N]\Q,
each of size >=2, c=sum|P_l| <= r+1-|Q|, sigma=c-w.  For every a with 1<=a<=sigma+|Q|-1, any a members of
F_Q have at least s=sigma+a(|Q|-1) common elements.
Also tested (floats): mu_p(F_Q) <= alpha_a^s for a>=2 at p=0.3, 0.5.
'tight' counts instances (with the maximal sigma) where the minimum a-wise intersection equals s, i.e. the
statement with s+1 would be false.
"""
import random, sys, itertools
import numpy as np

def generate(n, r, t, trials, seed, stats=None):
    if stats is None: stats = {}
    rnd = random.Random(seed)
    N = t + r
    M = 1 << n
    full = M - 1
    idx = np.arange(M, dtype=np.int64)
    pc = np.zeros(M, dtype=np.int8)
    for i in range(n): pc += ((idx >> i) & 1).astype(np.int8)
    has = [((idx >> i) & 1).astype(bool) for i in range(n)]
    def close(mem):
        while True:
            before = int(mem.sum())
            for i in range(n):
                src = idx[mem & ~has[i]]
                mem[src | (1 << i)] = True                       # upward closure
            for i in range(n):
                for j in range(i + 1, n):
                    src = idx[mem & has[j] & ~has[i]]
                    mem[(src & ~(1 << j)) | (1 << i)] = True     # shift j -> i, i<j
            if int(mem.sum()) == before: return mem
    def minimal(mem):
        mn = mem.copy()
        for i in range(n):
            src = idx[mem & has[i]]
            below = mem[src & ~(1 << i)]
            mn[src[below]] = False
        return idx[mn]
    def rwise_ok(mins):
        cur = np.zeros(M, dtype=bool); cur[mins] = True
        for _ in range(r - 1):
            c = idx[cur]
            nxt = np.zeros(M, dtype=bool)
            for m in mins:
                nxt[c & int(m)] = True
            if (pc[nxt] < t).any(): return False
            cur = nxt
        return True
    for trial in range(trials):
        mem = np.zeros(M, dtype=bool)
        for i in range(t, n + 1):
            mem[full & ~(1 << (i - 1))] = True
        mem[full & ~(1 << (N - 1)) & ~(1 << (N - 2))] = True
        close(mem)
        assert rwise_ok(minimal(mem))
        # rich seed: a weighted threshold family {F : sum of w_i over the holes i of F <= W}, w non-increasing
        # (then it is shifted and upward closed); W is taken as large as the r-wise t-intersecting property allows.
        if rnd.random() < 0.85:
            wmax = rnd.choice([1, 2, 3, 4])
            w = sorted([rnd.randint(0, wmax) for _ in range(n)], reverse=True)
            if rnd.random() < 0.5:
                z = rnd.randint(0, n - N)
                for i in range(n - z, n): w[i] = 0
            wsum = np.zeros(M, dtype=np.int64)
            for i in range(n): wsum += np.where(has[i], 0, w[i])
            for W in range(sum(w), -1, -1):
                mem2 = mem | (wsum <= W)
                # keep [1,t-1] never missed alone is not required; just test the property
                close(mem2)
                mins = minimal(mem2)
                if len(mins) <= 3000 and rwise_ok(mins):
                    mem = mem2; break
        # Frankl-type seed {F : |F cap [m]| >= m-d} (tried first with large d), if it fits
        if rnd.random() < 0.7:
            for d in sorted(rnd.sample([2, 3, 4, 5], 3), reverse=True):
                if t + r * d > n: continue
                m = rnd.randint(t + r * d, n)
                mem2 = mem | (sum((~has[i]).astype(np.int8) for i in range(m)) <= d)
                close(mem2)
                mins = minimal(mem2)
                if len(mins) <= 3000 and rwise_ok(mins):
                    mem = mem2; stats['frankl_seed'] = stats.get('frankl_seed', 0) + 1; break
        steps = rnd.randint(4, 30)
        for _ in range(steps):
            mode = rnd.random()
            if mode < 0.7:
                # Frankl-type generator: [m] minus d elements (nothing beyond m)
                d = rnd.choice([2, 2, 3, 3, 4, 5])
                m = rnd.randint(N, n)
                D = rnd.sample(range(m), min(d, m))
                A = (1 << m) - 1
                for h in D: A &= ~(1 << h)
            else:
                k = rnd.choice([2, 3, 4, 5, 6])
                A = full
                for h in rnd.sample(range(n), k): A &= ~(1 << h)
            if mem[A]: continue
            mem2 = mem.copy(); mem2[A] = True; close(mem2)
            mins = minimal(mem2)
            if len(mins) > 400: continue
            if rwise_ok(mins): mem = mem2
        # ---- independent re-verification of the hypotheses
        mins = minimal(mem)
        assert rwise_ok(mins)
        for i in range(n):
            assert mem[idx[mem] | (1 << i)].all()
            for j in range(i + 1, n):
                src = idx[mem & has[j] & ~has[i]]
                assert mem[(src & ~(1 << j)) | (1 << i)].all()
        for i in range(t, n + 1): assert mem[full & ~(1 << (i - 1))]
        yield mem

def run(n, r, t, trials, seed, stats):
    N = t + r
    M = 1 << n
    full = M - 1
    for mem in generate(n, r, t, trials, seed, stats):
        test(mem, n, r, t, stats)
    return stats

def test(mem, n, r, t, stats):
    N = t + r
    stats['families'] += 1
    X = n - N
    low = (1 << N) - 1
    fullY = (1 << X) - 1
    bc = lambda x: bin(x).count('1')
    alive_big = [S for S in range(1 << N) if bc(S) >= 2 and mem[(low & ~S) | (fullY << N)]]
    stats['maxalive'] = max(stats['maxalive'], max(bc(S) for S in alive_big))
    for qsize in (1, 2, 3):
        cap = r + 1 - qsize
        for Qt in itertools.combinations(range(N), qsize):
            Q = sum(1 << x for x in Qt)
            base = low & ~Q
            fam = [Y for Y in range(1 << X) if mem[base | (Y << N)]]
            if not fam: continue
            cand = [S for S in alive_big if not (S & Q) and bc(S) <= cap]
            best = 0
            def dfs(k0, used, c, w):
                nonlocal best
                if c - w > best: best = c - w
                for k in range(k0, len(cand)):
                    S = cand[k]
                    if not (S & used) and c + bc(S) <= cap:
                        dfs(k + 1, used | S, c + bc(S), w + 1)
            dfs(0, 0, 0, 0)
            sigma = best
            stats['maxsigma'] = max(stats['maxsigma'], sigma)
            fs = set(fam)
            minsQ = [Y for Y in fam if all(not ((Y >> b) & 1) or (Y & ~(1 << b)) not in fs for b in range(X))]
            cur = set(minsQ); m = {1: min(bc(y) for y in cur)}
            for a in range(2, sigma + qsize):
                cur = {x & y for x in cur for y in minsQ}
                m[a] = min(bc(y) for y in cur)
            for sg in range(0, sigma + 1):
                for a in range(1, sg + qsize):
                    s = sg + a * (qsize - 1)
                    stats['instances'] += 1
                    key = (qsize, sg, a)
                    st = stats['by'].setdefault(key, [0, 0])
                    st[0] += 1
                    if m[a] < s:
                        stats['FAIL'] += 1
                        print("FAIL", n, r, t, Qt, sg, a, s, m[a]); sys.stdout.flush()
                    elif m[a] == s and sg == sigma:
                        stats['tight'] += 1; st[1] += 1
                    if a >= 2 and sg == sigma and s >= 1:
                        for p in (0.3, 0.5):
                            q = 1 - p
                            mu = sum(p ** bc(Y) * q ** (X - bc(Y)) for Y in fam)
                            x = p
                            for _ in range(3000): x = p + q * x ** a
                            stats['measure'] += 1
                            if mu > x ** s + 1e-12:
                                stats['FAILmeasure'] += 1
                                print("FAIL measure", n, r, t, Qt, sg, a, s, mu, x ** s)


if __name__ == "__main__":
    stats = dict(families=0, instances=0, FAIL=0, tight=0, measure=0, FAILmeasure=0, maxsigma=0, maxalive=0, by={})
    configs = eval(sys.argv[1])
    for (n, r, t, trials) in configs:
        b = {k: v for k, v in stats.items() if k != 'by'}
        run(n, r, t, trials, 777 + n * 100 + r * 10 + t, stats)
        print("n=%d r=%d t=%d: families %d, instances %d, tight %d, failures %d, measure tests %d, measure failures %d" % (
            n, r, t, stats['families'] - b['families'], stats['instances'] - b['instances'],
            stats['tight'] - b['tight'], stats['FAIL'] - b['FAIL'],
            stats['measure'] - b['measure'], stats['FAILmeasure'] - b['FAILmeasure'])); sys.stdout.flush()
    print("TOTAL", {k: v for k, v in stats.items() if k != 'by'})
    print("by (|Q|, sigma, a): [instances, tight]")
    for k in sorted(stats['by']): print("  ", k, stats['by'][k])
