import sys, time
from itertools import combinations
from fractions import Fraction as Q

def parts(k, els):
    if not els:
        if k == 0: yield []
        return
    if k <= 0 or len(els) < k: return
    a, rest = els[0], els[1:]
    for m in range(len(rest) + 1):
        for c in combinations(rest, m):
            left = [e for e in rest if e not in c]
            for p in parts(k - 1, left):
                yield [sum(1 << e for e in (a,) + c)] + p

def complexes(n, d, shifted):
    F = [f for f in range(1 << n) if 2 <= f.bit_count() <= d + 1]
    F.sort(key=lambda f: (f.bit_count(), sum(i for i in range(n) if f >> i & 1), f))
    ix = {f: i for i, f in enumerate(F)}
    need, bad = [], [[] for _ in F]
    for f in F:
        z = 0
        for i in range(n):
            if f >> i & 1:
                if f.bit_count() > 2: z |= 1 << ix[f ^ 1 << i]
                if shifted and i and not f >> (i - 1) & 1:
                    z |= 1 << ix[f ^ 1 << i ^ 1 << (i - 1)]
        need.append(z)
    if n >= d + 2:
        for p in parts(n - d - 1, list(range(n))):
            b = [ix[f] for f in p if f.bit_count() > 1 and f in ix]
            if len(b) == sum(f.bit_count() > 1 for f in p):
                bad[max(b)].append(sum(1 << i for i in b))
    out, count = set(), 0
    stack = [(0, 0, (0,) * d)]
    while stack:
        s, K, v = stack.pop()
        count += 1
        out.add(v)
        for i in range(s, len(F)):
            if need[i] & ~K: continue
            L = K | 1 << i
            if any(m & ~L == 0 for m in bad[i]): continue
            t = F[i].bit_count() - 2
            stack.append((i + 1, L, v[:t] + (v[t] + 1,) + v[t + 1:]))
    return count, out

def pareto(S):
    top = []
    for v in sorted(S, reverse=True):
        if not any(all(a >= b for a, b in zip(w, v)) for w in top): top.append(v)
    return sorted(top)

def definition(n, r):
    N = 1 << n
    fam = [0, 1]
    for k in range(n):
        h = 1 << k
        fam = [a | b << h for a in fam for b in fam if a & ~b == 0]
    out = set()
    for U in fam:
        M = [a for a in range(N) if U >> a & 1]
        if not M: continue
        inter = N - 1
        for a in M: inter &= a
        if inter: continue
        mins = [a for a in M if all(not (a >> i & 1 and U >> (a ^ 1 << i) & 1) for i in range(n))]
        reach = {N - 1}
        for _ in range(r): reach = {a & b for a in reach for b in mins}
        if 0 in reach: continue
        d = n - r - 1
        c = [0] * (n + 1)
        for a in M: c[n - a.bit_count()] += 1
        assert c[0] == 1 and c[1] == n and not any(c[d + 2:])
        out.add(tuple(c[2:d + 2]))
    return out

if __name__ == "__main__":
    for n in range(3, 6):
        for r in range(2, n):
            d = n - r - 1
            A = definition(n, r); B = complexes(n, d, False)[1] if d else {()}
            C = complexes(n, d, True)[1] if d else {()}
            print(f"n={n} r={r} definition={len(A)} complex={len(B)} shifted={len(C)} equal={A == B == C}", flush=True)
            assert A == B == C
    a, b = complexes(6, 2, False), complexes(6, 2, True)
    print("n=6 r=3 unshifted", a[0], "shifted", b[0], "equal", a[1] == b[1], pareto(b[1]))
    assert pareto(b[1]) == [(9, 4), (10, 0)]
    from math import comb
    for n, d in ((6, 3), (7, 4)):
        S = pareto(complexes(n, d, True)[1])
        for k in range(1, 400):
            p = Q(k, 400); q = 1 - p; x = q / p
            got = p**n * (1 + n*x + max(sum(c*x**(t+2) for t, c in enumerate(v)) for v in S))
            if 2*p <= 1: want = p - p*q**(n-1) + q*p**(n-1)
            else: want = sum(comb(n,j)*p**j*q**(n-j) for j in range(n//2+1, n+1)) + (Q(comb(n,n//2),2)*(p*q)**(n//2) if n%2==0 else 0)
            assert got == want, (n, p)
        print(f"r=2 n={n} matches the known M_2 formula at 399 rationals", flush=True)
    for n, d in ((7, 3), (8, 3)):
        t = time.time(); c, S = complexes(n, d, True)
        print(f"n={n} d={d} shifted={c} frontier={pareto(S)} sec={time.time()-t:.2f}", flush=True)
