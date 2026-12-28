from fractions import Fraction as Q
import sys
def root_up(c, j, cap):
    x = 1.0
    for _ in range(100000):
        y = 1 + float(c) * x**j
        if y - x < 1e-15 or y > float(cap): break
        x = y
    for k in (10, 10**3, 10**5, 10**7, 10**9):
        A = Q(int(x * 10**12) + k, 10**12)
        if A >= cap: return cap
        if 1 + c * A**j <= A: return A
    return cap
def W_up(p1, p2, J=60):
    s = 1 / p1 - 1
    for j in range(2, J):
        f = lambda p: (1 - p) * p**(j - 1)
        m = Q(j - 1, j)
        c = f(p2) if p2 <= m else f(p1) if p1 >= m else f(m)
        s += root_up(c, j, 1 / p1)**j - 1
    x = Q(2, 3); cJ = Q(1, 3) * x**(J - 1)
    assert p2 <= x and J >= 4 and (1 + 2 * cJ)**J <= 2 and 2 * J * cJ <= 1 and (J + 1) * x <= J
    return s + Q(4, 3) * x**(J - 1) * (3 * J + 6)
u, r, K = 3, int(sys.argv[1]), int(sys.argv[2])
worst = None
for i in range(K):
    p1, p2 = Q(1, 2) + Q(i, 6 * K), Q(1, 2) + Q(i + 1, 6 * K)
    m = Q(r - 1, u) - W_up(p1, p2)
    assert m > 0, (float(p1), float(m))
    if worst is None or m < worst[0]: worst = (m, p1)
print(f"r>={r}, p in [1/2,2/3], u=3: (r-1)/3 > W(p) certified on {K} subintervals; min margin {float(worst[0]):.4f} near p={float(worst[1]):.4f}")
