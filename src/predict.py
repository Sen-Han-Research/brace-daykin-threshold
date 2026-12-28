import sys
from math import comb
from fractions import Fraction as Q

def mul(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        for j, v in enumerate(b): c[i + j] += u * v
    return c

def candidates(n, d):
    out = {}
    for j in range(d + 1):
        e = d - j
        N = n - j
        for m in range(1, N + 1):
            for t in range(1, m + 1):
                if (m * (t - 1)) // t != e and not (t == 1 and e == 0): continue
                if t == 1 and m != N: continue
                if e != m - -(-m // t): continue
                g = [comb(m, i) for i in range(t + 1)]
                g[1] = N
                f = g
                for _ in range(j): f = mul(f, [1, 1])
                f = f[:d + 2] + [0] * (d + 2 - len(f))
                out.setdefault(tuple(f), []).append((j, t, m))
    return out

def ev(f, x): return sum(c * x**i for i, c in enumerate(f))

def envelope(F, K=20000):
    F = list(F); seq = []
    for k in range(1, K):
        p = Q(k, K); x = (1 - p) / p
        b = max(F, key=lambda f: ev(f, x))
        if not seq or seq[-1][0] != b: seq.append([b, float(p), float(p)])
        seq[-1][2] = float(p)
    return seq

if __name__ == "__main__":
    for s in range(3, 8):
        d = s - 1
        for r in range(3, -(-3 * s // 2) - 1):
            C = candidates(r + s, d)
            print(f"(r,s)=({r},{s}) n={r+s}")
            for f, a, b in envelope(C, 2000): print("  ", f[2:], C[f], f"p in [{a:.4f},{b:.4f}]")
