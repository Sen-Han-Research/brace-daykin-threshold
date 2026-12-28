import sys, json, time, os, numpy as np
from fractions import Fraction as Q
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
import check_cert as C
def leaf_lp(c, v, live, dead, pm):
    N, M, r = c.N, c.M, c.r; F = M - 1
    cov = c.cover(live); ub = np.array(C.bounds(c, v, live, dead, cov)) / C.SC
    cv = np.array(cov); idx = np.arange(M); alive = np.ones(M, bool)
    if dead: alive[list(dead)] = False
    ok = np.zeros((M, M), bool)
    for s in range(M):
        if alive[s]: ok[s] = (cv[F & ~(s | idx)] <= r - 2) & alive
    red = np.zeros((M, M), bool)
    for s in range(1, M): red[s] = ok[c.easier[s]].any(axis=0)
    rows, I, J, V, b, k = [], [], [], [], [], 0
    for s in range(M):
        if not alive[s]: continue
        for a in c.easier[s]:
            I += [k, k]; J += [s, a]; V += [1, -1]; b.append(0); rows.append(("m", s, a)); k += 1
    for s, t in zip(*np.nonzero(np.triu(ok & ~red & ~red.T, 1))):
        I += [k, k]; J += [s, t]; V += [1, 1]; b.append(1); rows.append(("x", int(s), int(t))); k += 1
    w = np.array([pm**(N - z) * (1 - pm)**z for z in c.size])
    res = linprog(-w, A_ub=csr_matrix((V, (I, J)), shape=(k, M)), b_ub=b, bounds=list(zip([0]*M, ub)), method="highs")
    y = -res.ineqlin.marginals
    cert = [[*rows[i], int(round(y[i] * C.SC))] for i in np.nonzero(y > 1e-11)[0]]
    return -res.fun / (pm**r * (r + 1 - r*pm)) - 1, res.x, w, cert
def attempt(c, p1, p2, limit, tmax):
    v = C.Iv(c, p1, p2); pm = float(p1 + p2) / 2; t0 = time.time(); n = [0]
    def go(live, dead):
        n[0] += 1
        if n[0] > limit or time.time() - t0 > tmax: return None
        val, x, w, cert = leaf_lp(c, v, live, dead, pm)
        if val < 0 and C.leaf_ok(c, v, live, dead, cert): return ["L", cert]
        m = w * x; best = None
        for s in range(c.M):
            if s in live or x[s] < 1e-9: continue
            up = c.closure(s, c.harder); sc = min(m[list(up)].sum(), 20 * m[s])
            if best is None or sc > best[0]: best = (sc, s, up)
        if best is None: return None
        _, s, up = best
        R = go(live | c.closure(s, c.easier), dead)
        if R is None: return None
        L = go(live, dead | up)
        if L is None: return None
        return ["B", s, L, R]
    return go(c.root(), frozenset()), n[0], time.time() - t0
if __name__ == "__main__":
    r, N, out, h0, budget = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], Q(sys.argv[4]), float(sys.argv[5])
    c = C.Ctx(r, N); pos = Q(2, r + 2); h = h0; T = time.time()
    if os.path.exists(out):
        L = open(out).read().splitlines()
        if len(L) > 1: pos = Q(*json.loads(L[-1])["p2"])
    else: open(out, "w").write(json.dumps({"r": r, "N": N}) + "\n")
    while pos < Q(1, 2) and time.time() - T < budget:
        p2 = min(Q(1, 2), Q(int((pos + h) * 10**5), 10**5))
        if p2 <= pos: print("stuck", pos); sys.exit(1)
        tree, n, dt = attempt(c, pos, p2, 600, 90)
        print(f"{float(pos):.5f} {float(p2):.5f} {'ok' if tree else 'fail'} nodes={n} {dt:.1f}s", flush=True)
        if tree:
            with open(out, "a") as f: f.write(json.dumps({"p1": [pos.numerator, pos.denominator], "p2": [p2.numerator, p2.denominator], "tree": tree}) + "\n")
            pos = p2; h = h * 3 / 2 if n < 60 else h
        else: h = h / 2
    print("DONE" if pos == Q(1, 2) else "PAUSED", float(pos), flush=True)
