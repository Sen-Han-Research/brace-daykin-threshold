from math import comb
def K(a, t, d, p):
    n = t + a * d; q = 1 - p
    return sum(comb(n, i) * q**i * p**(n - i) for i in range(d + 1))
def covered(r, p, a_min=3):
    bd = p**r * (r + 1 - r * p)
    for a in range(a_min, r + 1):
        t = r + 1 - a
        if max(K(a, t, d, p) for d in range(0, 80)) <= bd * (1 + 1e-12): return a
    return 0
for r in range(4, 21):
    lo = 2 / (r + 2); pts = []
    Kn = 2000
    for k in range(1, Kn + 1):
        p = lo + (0.5 - lo) * k / Kn
        if covered(r, p): pts.append(p)
    runs = []
    for p in pts:
        if runs and p - runs[-1][1] < 1.5 * (0.5 - lo) / Kn: runs[-1][1] = p
        else: runs.append([p, p])
    x = 0.3
    for _ in range(200):
        x = x - (x * x * (r + 1 - r * x) - 1) / (2 * x * (r + 1) - 3 * r * x * x)
    print(r, round(lo, 4), [(round(a, 4), round(b, 4)) for a, b in runs], "root a=3:", round(x, 4), flush=True)
