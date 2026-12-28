# Exact rational verification of every numerical constant and final inequality used in the hand proofs of
# (Theorem A: r >= 8; Theorem B: r = 7, p <= 2/5), and of the binomial facts behind (H2), (H3).
from fractions import Fraction as Q
from math import comb
def exp_up(x, K=30):
    assert 0 <= x <= 2
    s = Q(0); term = Q(1)
    for k in range(K):
        s += term; term = term * x / (k + 1)
    return s + 2 * term            # remainder <= term*(1 + x/(K+1) + ...) <= 2*term
def phi_up(lam):                    # (e^lam - 1 - lam)/lam, increasing in lam
    return (exp_up(lam) - 1 - lam) / lam
def root_ok(x, p, a):               # p + q x^a <= x  ==> alpha_a(p) <= x
    return p + (1 - p) * x**a <= x
D = lambda s: Q(s)
print("== constants for Theorem A (r >= 8) ==")
A3 = D("0.61804"); assert root_ok(A3, Q(1, 2), 3)
k4, k5, k6 = D("0.38198"), D("0.23608"), D("0.14591")
assert A3**2 <= k4 and A3**3 <= k5 and A3**4 <= k6
# beta <= 1 + 1.04 gamma when r*gamma <= 1/32
c = D("1.04"); assert exp_up(c / 32) <= c
g8 = Q(1, 256)
assert Q(8, 256) == Q(1, 32)
b9 = exp_up(9 * c * g8); b8 = exp_up(8 * c * g8)
assert b9 <= D("1.0373") and b8 <= D("1.0331")
# N - 1 > (1+rho)^8/(6 rho) >= (128/3) rho  for rho >= 1
assert Q(2**8, 6) == Q(128, 3)
rc = Q(3, 128)                       # rho < rc * N
C0 = Q(5, 2)
# Case 1 (D <= 8): bracket <= rho/2 + 1 + C0 + 8.6 - N/2 < 0 for N >= 44
low1 = 8 * c * b8                    # N(e^{8 eps}-1) <= 8 eps e^{8 eps} N <= 8*1.04*b8 * (N gamma)
assert low1 <= D("8.6")
for N in (44,): assert rc * N / 2 + 1 + C0 + D("8.6") - Q(N, 2) < 0
assert rc / 2 - Q(1, 2) < 0
# N <= 160: lambda <= 0.65
lam1 = c * 160 * g8; assert lam1 == D("0.65")
f1 = phi_up(lam1); assert f1 <= D("0.4086")
slope = rc + f1 - (1 - k4); const = C0 + 2 * (1 - k4)
assert slope < 0 and const + slope * 44 < 0
print("  N<=160 sub-case: bracket <= %.3f %+.4f N" % (float(const), float(slope)))
# N >= 161
lam = c
G2 = lam * b9 / 2
s2 = rc + G2 - (1 - k4); c2 = C0 + 2 * (1 - k4); assert s2 < 0 and c2 + s2 * 161 < 0
G3 = lam / 2 + lam**2 * b8 / 6
s3 = rc + G3 - (1 - k5); c3 = C0 + 2 * (1 - k5); assert s3 < 0 and c3 + s3 * 161 < 0
G4 = phi_up(lam)
s4 = rc + G4 - (1 - k6); c4 = C0 + 2 * (1 - k6); assert s4 < 0 and c4 + s4 * 161 < 0
for nm, cc, ss in (("2", c2, s2), ("3", c3, s3), ("4", c4, s4)):
    print("  Case %s (N>=161): bracket <= %.3f %+.4f N ; value at N=161: %.3f" % (nm, float(cc), float(ss), float(cc + 161 * ss)))
print("== constants for Theorem B (r = 7, p <= 2/5) ==")
p0 = Q(2, 5); g7 = (1 - p0) * p0**6
c = D("1.018"); assert exp_up(7 * c * g7) <= c
Nmin = int(1 / (6 * g7)) + 2        # N - 1 > 1/(6 gamma)
assert Nmin - 1 > 1 / (6 * g7) >= Nmin - 2 and Nmin == 69
rho0 = Q(3, 2); rc = 1 / ((1 + rho0)**7 / (6 * rho0**2)); assert rc <= Q(1, 45)
rc = Q(1, 45)
B3 = D("0.4575"); assert root_ok(B3, p0, 3)
k3 = Q(4, 9); k4 = B3**2; k5 = B3**3
b6 = exp_up(6 * c * g7); b8 = exp_up(8 * c * g7)
low1 = 6 * c * b6; assert low1 <= D("6.3")
assert rc / 2 - Q(1, 2) < 0 and rc * 69 / 2 + 1 + C0 + D("6.3") - Q(69, 2) < 0
lam1 = c * 250 * g7; f1 = phi_up(lam1)
slope = rc * k3 + f1 - (1 - k3); const = C0 + 2 * (1 - k3)
assert slope < 0 and const + slope * 69 < 0
print("  N<=250 sub-case: lambda <= %.4f, bracket <= %.3f %+.4f N" % (float(lam1), float(const), float(slope)))
lam = c
for nm, G, k in (("2", lam * b6 / 2, k3), ("3", lam / 2 + lam**2 * b8 / 6, k4), ("4", phi_up(lam), k5)):
    ss = rc * k3 + G - (1 - k); cc = C0 + 2 * (1 - k)
    assert ss < 0 and cc + ss * 251 < 0
    print("  Case %s (N>=251): bracket <= %.3f %+.4f N ; value at N=251: %.3f" % (nm, float(cc), float(ss), float(cc + 251 * ss)))
print("== binomial facts for (H2),(H3):  sum_{i<=d} C(s+3d,i) <= 2^{3d} ==")
for s, dmax in ((2, 5), (3, 9)):
    for d in range(1, dmax + 1):
        assert sum(comb(s + 3 * d, i) for i in range(d + 1)) <= 2**(3 * d), (s, d)
    # Hoeffding for d > dmax: exp(-(s+d)^2/(2(s+3d))) <= 2^-s  <==  (s+d)^2 >= 2 s ln2 (s+3d); ln 2 < 0.6932
    d = dmax + 1
    assert Q((s + d)**2) >= 2 * s * D("0.6932") * (s + 3 * d)
    # (s+d)^2/(s+3d) is increasing in d for d >= 1:
    assert all(Q((s + e + 1)**2, s + 3 * e + 3) >= Q((s + e)**2, s + 3 * e) for e in range(1, 2000))
print("  verified (direct for small d, Hoeffding from d = dmax+1 on)")
print("== independent recheck of (phi): h(rho) + sum_{j>=3} T_j < (6-rho)/2 on [1,7/2], and < 0.68 at rho>=7/2 ==")
SC = 10**16
def beta_up(cg, j):
    x = 1.0
    for _ in range(20000):
        y = 1 + float(cg) * x**j
        if y == x: break
        x = y
    for k in (10, 100, 1000, 10**5, 10**7, 10**9):
        A = Q(int(x * SC) + k, SC)
        if 1 + cg * A**j <= A: return A
    raise SystemExit("root")
def Tsum(p, J=24):
    s = sum(beta_up((1 - p) * p**(j - 1), j)**j - 1 for j in range(3, J))
    return s + Q(4 * (J + 1), 2**(J - 1))      # sum_{j>=J} j 2^{2-j} = (J+1) 2^{3-J}
worst = None; K = 400
for i in range(K):
    a, b = 1 + Q(5 * i, 2 * K), 1 + Q(5 * (i + 1), 2 * K)
    h = 2 * (b - 1) * min(1 / a**2, Q(1, 2)) + min(1 / a**2, b**2 / 2)
    m = (6 - b) / 2 - h - Tsum(1 / (1 + a))
    assert m > 0
    worst = m if worst is None else min(worst, m)
print("  min margin on [1,7/2]: %.4f" % float(worst))
t = Tsum(Q(2, 9)); hh = Q(6) / Q(49, 4)
assert hh + t < D("0.68"); print("  rho>=7/2: h + sum T <= %.4f" % float(hh + t))
print("ALL CHECKS PASSED")
