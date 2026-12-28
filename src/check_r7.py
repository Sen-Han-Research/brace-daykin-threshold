from fractions import Fraction as Q
SC = 10**15
def beta_up(p, j):
    q = 1 - p; c = q * p**(j - 1); x = 1.0
    for _ in range(100000):
        y = 1 + float(c) * x**j
        if y - x < 1e-15: break
        x = y
    for k in (10, 100, 1000, 10**5, 10**7, 10**9, 10**11):
        A = Q(int(x * SC) + k, SC)
        if 1 + c * A**j <= A and A * p < 1: return A
    raise SystemExit("no certified root")
def T(p, J=20):
    s = Q(0)
    for j in range(3, J): s += beta_up(p, j)**j - 1
    return s + Q(4 * (J + 1), 2**(J - 1))
def h_up(a, b):
    f = 2 * (b - 1) * min(1 / a**2, Q(1, 2))
    return f + min(1 / a**2, b**2 / 2)
worst = None; K = 500
for i in range(K):
    a, b = 1 + Q(5 * i, 2 * K), 1 + Q(5 * (i + 1), 2 * K)
    m = (6 - b) / 2 - h_up(a, b) - T(1 / (1 + a))
    assert m > 0, (float(a), float(m))
    if worst is None or m < worst[0]: worst = (m, a)
print("r>=7, rho in [1,7/2]: certified, min margin", float(worst[0]), "near rho", float(worst[1]))
t = T(Q(2, 9)); g = 2 * Q(5, 2) / Q(49, 4) + Q(4, 49)
print("rho>=7/2: need (rho-1)/2>=5/4 >", float(g + t)); assert g + t < Q(68, 100)
