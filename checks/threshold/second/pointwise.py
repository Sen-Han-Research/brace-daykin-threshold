#!/usr/bin/env python3
"""Pointwise (exact q, r, D, E) evaluation of (*) with ALL admissible parameters of
(LA),(LB),(G0),(GA),(GB),(LA'),(GA') of Lemma options, in pure-python scalar floats (code path separate from
indep.py and from mycheckF.py; alpha by bisection). For each r and each q on a grid of [C/r, qhi) (all q for which
this r is admissible), and ALL 1<=D<=r, ceil(D/2)<=E<=D:  need  val<0  or hypothesis (TWhyp) of Lemma TW.
usage: pointwise.py C qhi rmin rmax npts"""
import sys, math
def alpha(a, q):
    p = 1 - q
    if a * q <= 1: return 1.0
    lo, hi = p, (1.0 / (q * a)) ** (1.0 / (a - 1))      # psi(lo)>0>psi(hi)
    for _ in range(200):
        mid = (lo + hi) / 2
        if p + q * mid ** a - mid > 0: lo = mid
        else: hi = mid
    return hi
def tables(q, r):
    al = [1.0, 1.0] + [alpha(a, q) for a in range(2, 2 * r + 3)]
    ze = [1.0, 1.0] + [al[a] ** a for a in range(2, 2 * r + 3)]
    return al, ze
def value(q, r, D, E, al, ze, prime=True):
    rho = q / (1 - q); tot = 0.0
    for j in range(0, r + 1):
        e = min(j, D) if j <= 2 * E else E
        L = 0.0; G = (1 + rho * ze[j]) ** e - 1 if j >= 1 else 0.0
        for v in range(1, (E if j >= 2 * E else E - 1) + 1):           # (LA)
            if j - v >= 2: L = max(L, 1 - al[j - v] ** v)
        if j >= 1:
            for v in range(1, E):                                      # (GA)
                if j - v >= 2: G = min(G, al[j - v] ** v * ((1 + rho * ze[j - v] / al[j - v]) ** e - 1))
        if j <= D:                                                     # (LB),(GB)
            for v1 in range(0, j // 2 + 1):
                for v2 in range(0, (D - j) // 2 + 1):
                    a = j - v1 + v2
                    if a < 2: continue
                    L = max(L, 1 - al[a] ** (v1 + v2))
                    if j >= 1:
                        G = min(G, al[a] ** (v1 + v2) * ((1 + rho * ze[a] / al[a]) ** e - 1))
                        if v1 == 0: G = min(G, al[a] ** v2 * ((1 + rho * ze[a]) ** e - 1))
        if prime and j >= 1:                                           # (LA'),(GA')
            for v in range(1, D + 1):
                if j - v >= 2:
                    L = max(L, 1 - al[j - v] ** v); G = min(G, al[j - v] ** v * ((1 + rho * ze[j - v]) ** e - 1))
        tot += G - L
    return tot
def tw(q, D, al, ze):
    if D < 4: return False
    a = D // 2; rho = q / (1 - q)
    return al[a] < 1 and (0.5 - 1.0 / D) * math.log(1 / al[a]) > math.log(1 + rho * ze[a] / al[a])
if __name__ == "__main__":
    C = float(sys.argv[1]); qhi = float(sys.argv[2]); rmin = int(sys.argv[3]); rmax = int(sys.argv[4]); npts = int(sys.argv[5])
    allok = True
    for r in range(rmin, rmax + 1):
        qlo = C / r
        if qlo >= qhi:
            print("r=%d: no admissible q in [C/r,%g)" % (r, qhi)); continue
        qs = [qlo + (qhi - qlo) * i / npts for i in range(npts)] + [qhi - 1e-12]
        worst = (-1e9, None); ntw = 0; nfail = 0; n = 0
        for q in qs:
            al, ze = tables(q, r)
            for D in range(1, r + 1):
                for E in range((D + 1) // 2, D + 1):
                    n += 1
                    val = value(q, r, D, E, al, ze)
                    if val < 0:
                        if val > worst[0]: worst = (val, (q, D, E))
                    elif tw(q, D, al, ze): ntw += 1
                    else:
                        nfail += 1; allok = False
                        if nfail <= 5: print("   FAIL r=%d q=%.6f D=%d E=%d val=%+.4f" % (r, q, D, E, val))
        print("r=%d q in [%.5f,%.5f): %d (q,D,E) triples; (*) fails but TW holds: %d; neither: %d; largest val among (*)-passes: %+.5f at (q,D,E)=%s" % (
            r, qlo, qhi, n, ntw, nfail, worst[0], worst[1]), flush=True)
    print("SUMMARY C=%g: %s" % (C, "ALL OK" if allok else "FAILURES"))
