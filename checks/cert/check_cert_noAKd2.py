import sys, json
from fractions import Fraction as Q
from math import comb
SC = 10**12
def up(x): return -((-x.numerator * SC) // x.denominator)
def alpha_up(p, a):
    if p >= Q(a - 1, a): return SC
    x = float(p)
    for _ in range(200000):
        y = float(p) + (1 - float(p)) * x**a
        if y - x < 1e-16: break
        x = y
    for k in (4, 40, 400, 4000, 10**5, 10**7):
        A = Q(int(x * SC) + k, SC)
        if A >= 1: return SC
        if p + (1 - p) * A**a <= A: return A.numerator * (SC // A.denominator)
    return SC
def ak_up(p, t):
    if p == Q(1, 2): return SC // 2
    d = 0
    while Q(d + 1, t + 2*d + 1) < p: d += 1
    if d >= 2: return SC // 2
    m = t + 2*d
    return min(SC // 2, up(sum(comb(m, i) * (1 - p)**i * p**(m - i) for i in range(d + 1))))
class Ctx:
    def __init__(c, r, N):
        c.r, c.N, c.M = r, N, 1 << N
        c.size = [bin(s).count("1") for s in range(c.M)]
        c.easier = []
        for s in range(c.M):
            l = []
            for i in range(N):
                if s >> i & 1:
                    l.append(s ^ (1 << i))
                    if i + 1 < N and not s >> (i + 1) & 1: l.append(s ^ (1 << i) ^ (1 << (i + 1)))
            c.easier.append(l)
        c.harder = [[] for _ in range(c.M)]
        for s in range(c.M):
            for a in c.easier[s]: c.harder[a].append(s)
        c.walk = []
        for s in range(c.M):
            l = []
            for a in range(2, r + 1):
                t = r + 1 - a; sat = False; i = 0
                while t + a*i <= N:
                    if c.size[s & ((1 << (t + a*i)) - 1)] <= i: sat = True
                    i += 1
                h = a * c.size[s] - (N - t)
                if not sat and h > 0: l.append((a, h))
            c.walk.append(l)
    def closure(c, s, rel):
        out, st = {s}, [s]
        while st:
            for y in rel[st.pop()]:
                if y not in out: out.add(y); st.append(y)
        return out
    def root(c):
        L = c.closure(3 << (c.r - 1), c.easier)
        for i in range(c.N): L |= c.closure(1 << i, c.easier)
        return L
    def cover(c, live):
        top = [m for m in live if m and all(m >> i & 1 or (m | 1 << i) not in live for i in range(c.N))]
        by = [[m for m in top if m >> i & 1] for i in range(c.N)]
        cov = [0] * c.M
        for R in range(1, c.M):
            i = (R & -R).bit_length() - 1
            cov[R] = 1 + min(cov[R & ~m] for m in by[i])
        return cov
class Iv:
    def __init__(v, c, p1, p2):
        v.p1, v.p2 = p1, p2
        v.al = [None, None] + [alpha_up(p2, a) for a in range(2, c.r + 1)]
        v.pw = {}
        for a in range(2, c.r + 1):
            x = SC; v.pw[a, 0] = SC
            for h in range(1, a * c.N + 2):
                x = -((-x * v.al[a]) // SC); v.pw[a, h] = x
        v.ak = [None] + [ak_up(p2, t) for t in range(1, c.r + 1)]
        v.p2i = up(p2)
        N = c.N; f = lambda k, p: p**(N - k) * (1 - p)**k
        v.hi, v.lo = [], []
        for k in range(N + 1):
            e = [f(k, p1), f(k, p2)]; pk = Q(N - k, N)
            v.lo.append((min(e).numerator * SC) // min(e).denominator)
            v.hi.append(up(f(k, pk) if p1 < pk < p2 else max(e)))
        r = c.r
        v.basis = [v.bernmono(N, k) for k in range(N + 1)]
        v.target = v.bd(N, r)
    def bernmono(v, N, k):
        a, b = v.p1, v.p2
        fac = [(a, b)] * (N - k) + [(1 - a, 1 - b)] * k
        poly = [Q(1)]
        for x, y in fac:
            new = [Q(0)] * (len(poly) + 1)
            for i, u in enumerate(poly): new[i] += u * x; new[i + 1] += u * y
            poly = new
        return [u / comb(N, i) for i, u in enumerate(poly)]
    def bd(v, N, r):
        a, b = v.p1, v.p2
        fac = [(a, b)] * r + [(r + 1 - r*a, r + 1 - r*b)] + [(Q(1), Q(1))] * (N - r - 1)
        poly = [Q(1)]
        for x, y in fac:
            new = [Q(0)] * (len(poly) + 1)
            for i, u in enumerate(poly): new[i] += u * x; new[i + 1] += u * y
            poly = new
        return [u / comb(N, i) for i, u in enumerate(poly)]
def bounds(c, v, live, dead, cov):
    F = c.M - 1; r = c.r; ub = [0] * c.M
    for s in range(c.M):
        if s in dead: continue
        u = SC
        for a, h in c.walk[s]: u = min(u, v.pw[a, h])
        k = cov[F & ~s]
        for a in range(2, r + 1):
            t = r - a - k + 1
            if t >= 1:
                u = min(u, v.pw[a, t])
                if a == 2: u = min(u, v.ak[t], v.p2i)
        ub[s] = u
    return ub
def leaf_ok(c, v, live, dead, cert):
    cov = c.cover(live); F = c.M - 1
    ub = bounds(c, v, live, dead, cov)
    col = [0] * c.M; const = 0
    for row in cert:
        y = row[-1]
        assert type(y) is int and y >= 0 and all(type(z) is int and 0 <= z < c.M for z in row[1:-1])
        if row[0] == "m":
            _, s, a, y = row
            assert a in c.easier[s]
            col[s] += y; col[a] -= y
        else:
            _, s, t, y = row
            assert s != t and s not in dead and t not in dead and cov[F & ~(s | t)] <= c.r - 2
            col[s] += y; col[t] += y; const += y
    U = [0] * (c.N + 1); tot = const * SC
    for s in range(c.M):
        if ub[s] == 0: continue
        k = c.size[s]
        if v.hi[k] <= col[s]: continue
        U[k] += ub[s]
        tot += ub[s] * (-col[s] + max(0, col[s] - v.lo[k]))
    for i in range(c.N + 1):
        P = Q(tot, SC * SC) + sum(Q(U[k], SC) * v.basis[k][i] for k in range(c.N + 1))
        if not P < v.target[i]: return False
    return True
def verify(c, v, tree):
    n = 0; st = [(tree, c.root(), frozenset())]
    while st:
        T, live, dead = st.pop()
        if T[0] == "B":
            s = T[1]
            assert type(s) is int and 0 <= s < c.M and s not in live and s not in dead
            st.append((T[2], live, dead | c.closure(s, c.harder)))
            st.append((T[3], live | c.closure(s, c.easier), dead))
        else:
            assert T[0] == "L"
            if not leaf_ok(c, v, live, dead, T[1]): return False, n
            n += 1
    return True, n
if __name__ == "__main__":
    f = open(sys.argv[1]); H = json.loads(next(f)); r, N = H["r"], H["N"]; assert (r, N) in ((4, 9), (5, 8), (6, 7)); c = Ctx(r, N)
    pos = Q(2, r + 2); leaves = k = 0
    for line in f:
        J = json.loads(line); p1, p2 = Q(*J["p1"]), Q(*J["p2"])
        assert p1 == pos and p1 < p2 <= Q(1, 2)
        ok, n = verify(c, Iv(c, p1, p2), J["tree"])
        if not ok: print("FAIL at", p1, p2); sys.exit(1)
        pos = p2; leaves += n; k += 1
    print(f"r={r} N={N} intervals={k} leaves={leaves} covered up to {pos}", "COMPLETE" if pos == Q(1, 2) else "INCOMPLETE")
    sys.exit(0 if pos == Q(1, 2) else 2)
