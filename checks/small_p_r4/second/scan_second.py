#!/usr/bin/env python3
"""Independent numeric scan (floating point; not a proof) of the bounds *as used* in the
proof of Lemma G, r=4, over N = 10..10^6 and 2/(N+1) < p <= min(1/5, pmax(N)), pmax: p^3(Nq+p)=1.
For each (N,p):
  region A ((N-1)gamma<=1/6):  A  = (rho-(N-2))/2 + C_4 + (N-5)(beta^{N-1}-1)
  region B:                    B1 = (rho-(N-2))/2 + C_4 + (N-5)(beta^4-1)                  [D<=4]
                               B2 = rho a2^3 + C_4 + sum_{j=5}^{N-1}(beta^j-1) - (N-2)(1-a2^2)   [D>=5]
(true constants), and the same with the crude constants of the proof; also every intermediate
numeric claim: eps<=1.027 gamma, C_4<=C_0<0.68, rho<0.1536(N-1) in B, N>=28 in B, Low bounds.
Also: C_0(7/2) recomputed with mpmath-free high precision (fractions), and the r=4 failure of the
variant 'g<=1' (why savings(ii) is needed)."""
import numpy as np, math, sys
from fractions import Fraction as Fr


def alpha_vec(a, p):
    x = np.zeros_like(p)
    for _ in range(400):
        x = p + (1 - p) * x ** a
    return x


def eps_vec(gam):  # beta-1, beta least root of y=1+gam y^4 ; iterate on eps (no cancellation)
    e = np.zeros_like(gam)
    for _ in range(60):
        e = gam * (1 + e) ** 4
    return e


def pmax(N):
    lo, hi = 0.0, 0.5
    for _ in range(200):
        mid = (lo + hi) / 2
        if mid ** 3 * (N * (1 - mid) + mid) <= 1:
            lo = mid
        else:
            hi = mid
    return lo


def C0_tail(p, jmax=80):
    q = 1 - p
    rho = q / p
    h = 2 * (rho - 1) * np.minimum(rho ** -2, .5) + np.minimum(rho ** -2, .5 * rho ** 2)
    T = np.zeros_like(p)
    Ts = {}
    for j in range(3, jmax):
        g = q * p ** (j - 1)
        e = np.zeros_like(p)
        for _ in range(50):
            e = g * (1 + e) ** j
        Tj = np.expm1(j * np.log1p(e))
        Ts[j] = Tj
        T = T + Tj
    return h, T, Ts


worst = dict(A=(-1e18,), B1=(-1e18,), B2=(-1e18,), cA=(-1e18,), cB1=(-1e18,), cB2=(-1e18,), eps=(0,), C0=(0,), rhoB=(0,),
             lowA=(-1e18,), lowB1=(-1e18,), lowB2=(-1e18,), g1=(-1e18,))
minNB = 10 ** 9
npts = 0
nA = nB = 0
bad = []


def upd(k, vals, N, p):
    i = int(np.argmax(vals))
    if vals[i] > worst[k][0]:
        worst[k] = (float(vals[i]), N, float(p[i]))


def scan(N, K):
    global minNB, npts, nA, nB
    plo = 2 / (N + 1)
    phi_ = min(0.2, pmax(N))
    if phi_ <= plo:
        return
    # grid: uniform, geometric, both ends, and points around the A/B boundary
    u = np.linspace(0, 1, K)
    P = [plo + (phi_ - plo) * u, plo * (phi_ / plo) ** u, plo * (1 + 1e-9) * np.ones(1), phi_ * np.ones(1)]
    # boundary (N-1) q p^3 = 1/6
    lo, hi = 0.0, 0.5
    for _ in range(100):
        mid = (lo + hi) / 2
        if (N - 1) * (1 - mid) * mid ** 3 <= 1 / 6:
            lo = mid
        else:
            hi = mid
    pb = lo
    P.append(pb * np.array([1 - 1e-3, 1 - 1e-6, 1 - 1e-12, 1 + 1e-12, 1 + 1e-6, 1 + 1e-3]))
    p = np.unique(np.concatenate(P))
    p = p[(p > plo) & (p <= phi_)]
    if len(p) == 0:
        return
    q = 1 - p
    rho = q / p
    gam = q * p ** 3
    assert np.all(N * gam <= 1 - p ** 4 + 1e-13)
    eps = eps_vec(gam)
    L = np.log1p(eps)
    a2 = p / q
    h, T, Ts = C0_tail(p, 30)
    C4 = h + Ts[3] + Ts[4]
    C0 = h + T
    upd('eps', eps / gam, N, p)
    upd('C0', C0, N, p)
    if np.any(eps > 1.027 * gam) or np.any(C0 >= 0.68) or np.any(C4 > C0 + 1e-15):
        bad.append(('const', N))
    regA = (N - 1) * gam <= 1 / 6
    npts += len(p)
    half = (rho - (N - 2)) / 2
    lowA = (N - 5) * np.expm1((N - 1) * L)
    low4 = (N - 5) * np.expm1(4 * L)
    m = N - 5  # sum_{j=5}^{N-1} (beta^j-1) = beta^5 (beta^m-1)/eps - m
    lowB = np.exp(5 * L) * np.expm1(m * L) / eps - m
    A = half + C4 + lowA
    B1 = half + C4 + low4
    B2 = rho * a2 ** 3 + C4 + lowB - (N - 2) * (1 - a2 ** 2)
    G1 = rho * 1.0 + C4 + lowB - (N - 2) * (1 - a2 ** 2)  # variant with g<=1 (smallp as written): fails for r=4
    cA = -(N - 3) / 4 + 0.68 + 0.1867 * (N - 5)
    cB1 = 5.90 - 0.4232 * N
    cB2 = 2.555 - 0.1895 * N
    if regA.any():
        nA += int(regA.sum())
        pa = p[regA]
        upd('A', A[regA], N, pa)
        upd('lowA', lowA[regA] - 0.1867 * (N - 5), N, pa)
        upd('cA', np.full(len(pa), cA), N, pa)
        if np.any(A[regA] >= 0) or cA >= 0 or np.any(A[regA] > cA) or np.any(lowA[regA] > 0.1867 * (N - 5)):
            bad.append(('A', N))
    rb = ~regA
    if rb.any():
        nB += int(rb.sum())
        minNB = min(minNB, N)
        pb_ = p[rb]
        upd('B1', B1[rb], N, pb_)
        upd('B2', B2[rb], N, pb_)
        upd('g1', G1[rb], N, pb_)
        upd('rhoB', rho[rb] / (N - 1), N, pb_)
        upd('lowB1', low4[rb] - 4.22, N, pb_)
        upd('lowB2', lowB[rb] - 0.7456 * N, N, pb_)
        upd('cB1', np.full(len(pb_), cB1), N, pb_)
        upd('cB2', np.full(len(pb_), cB2), N, pb_)
        if (np.any(B1[rb] >= 0) or np.any(B2[rb] >= 0) or cB1 >= 0 or cB2 >= 0 or np.any(B1[rb] > cB1) or np.any(B2[rb] > cB2)
                or np.any(rho[rb] >= 0.1536 * (N - 1)) or np.any(low4[rb] > 4.22) or np.any(lowB[rb] > 0.7456 * N) or N < 28):
            bad.append(('B', N))


def main():
    # closed form of the geometric sum against the direct sum
    for N, p in [(28, 0.199), (156, 0.2), (1000, 0.1), (5000, 0.058), (200000, 0.0171)]:
        q = 1 - p
        gam = q * p ** 3
        e = 0.0
        for _ in range(500):
            e = gam * (1 + e) ** 4
        direct = math.fsum((1 + e) ** j - 1 for j in range(5, N))
        closed = (1 + e) ** 5 * math.expm1((N - 5) * math.log1p(e)) / e - (N - 5)
        print('geometric sum check N=%d p=%g: direct %.12g closed %.12g  (N gamma=%.4f)' % (N, p, direct, closed, N * gam))
        assert abs(direct - closed) <= 1e-9 * max(1, abs(direct))
    Ns = list(range(10, 4001)) + sorted(set(int(round(4000 * (10 ** 6 / 4000) ** (k / 1500))) for k in range(1, 1501)))
    for N in Ns:
        scan(N, 60 if N <= 4000 else 150)
    print('N values', len(Ns), 'max N', Ns[-1], 'points', npts, 'region A', nA, 'region B', nB)
    print('smallest N with a region-B point:', minNB, '(proof: N>=28)')
    for k, v in worst.items():
        print('  max %-6s' % k, v)
    print('  [eps = max eps/gamma (proof: <=1.027); C0 = max C_0 (proof: <0.68); rhoB = max rho/(N-1) in B (proof: <0.1536);')
    print('   A,B1,B2 = bounds with true constants (must be <0); cA,cB1,cB2 = crude bounds of the proof (must be <0);')
    print('   lowA,lowB1,lowB2 = Low bound minus its crude bound (must be <=0); g1 = B2 with g<=1 instead of g<=a2^3 (may be >0)]')
    print('BAD:', len(bad), bad[:20])
    # exact: C_0(7/2) upper bound (fractions), rho=7/2 <=> p=2/9
    p = Fr(2, 9)
    q = 1 - p
    rho = q / p
    tot = (2 * rho - 1) / rho ** 2
    for j in range(3, 20):
        g = q * p ** (j - 1)
        y = Fr(1)
        for _ in range(60):
            y = 1 + g * y ** j
            y = Fr(math.ceil(y * 10 ** 30), 10 ** 30)
        y = y + Fr(1, 10 ** 25)
        assert 1 + g * y ** j <= y
        tot += y ** j - 1
    tot += Fr(21, 2 ** 17)
    print('exact upper bound for C_0(7/2): %.6f  (<0.68: %s)' % (float(tot), tot < Fr(68, 100)))
    # the junction and the constants in exact arithmetic
    th = Fr(27, 1000)
    assert (1 + th) * 4 * Fr(4, 625) == Fr(262912, 10 ** 7) and (1 + th) * 4 * Fr(4, 625) < th - th * th / 2
    assert Fr(96, 625) == Fr(1536, 10000)
    assert -Fr(1, 4) + Fr(1867, 10000) == -Fr(633, 10000) and Fr(3, 4) + Fr(68, 100) - 5 * Fr(1867, 10000) == Fr(4965, 10000)
    assert Fr(1536, 20000) - Fr(1, 2) == -Fr(4232, 10000) and 1 + Fr(68, 100) + Fr(422, 100) == Fr(590, 100)
    assert Fr(1536, 640000) == Fr(24, 10000) and Fr(24, 10000) + Fr(7456, 10000) - Fr(15, 16) == -Fr(1895, 10000)
    assert Fr(68, 100) + Fr(15, 8) == Fr(2555, 1000)
    print('exact identities of the constants: OK')
    # N ranges
    for N in (9, 10, 27, 28, 156, 157):
        print('N=%d: 2/(N+1)=%.6f pmax=%.6f  (N-1)*4/625=%.4f' % (N, 2 / (N + 1), pmax(N), (N - 1) * 4 / 625))


main()
