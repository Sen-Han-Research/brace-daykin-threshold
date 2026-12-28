"""Regime II (Proposition regII of the paper), independent second implementation.

usage: python3 reg2.py C q0 eta0 xiT ratio logfile [invDelta=128] [sub=4]

All trusted arithmetic is mpmath.iv (interval arithmetic, 100 bits) on exact
rational data (fractions.Fraction); doubles given on the command line are taken
as exact rationals.  An untrusted float search proposes one loss option and one
gain option per cell; the trusted part re-checks admissibility with exact
rational comparisons and evaluates the right side of (cells) in mpmath.iv.

Boxes: one box per xi-interval [xm, xp]:  eta in [max(eta0, xm/2), xp], xi in [xm, xp].
(The options depend on the box only through xi^- = xm, xi^+ = xp, eta^+ = xp.)
"""
import sys, time, math, os
from fractions import Fraction as Fr
import numpy as np
from mpmath import iv, mpf
iv.prec = 100

def I(x):
    """interval enclosure of a rational / int / float(exact)"""
    x = Fr(x)
    # both integers are represented exactly at 100 bits (asserted), so the quotient is a true enclosure
    assert abs(x.numerator).bit_length() <= 100 and x.denominator.bit_length() <= 100
    return iv.mpf(x.numerator) / iv.mpf(x.denominator)

def is_le(a, b): return a.b <= b.a        # certified a <= b for intervals
def is_lt(a, b): return a.b < b.a

# ---------------------------------------------------------------- z(c)
_z = {}
def zup(c):
    """float (exact rational) upper bound of z(c), c a Fraction; z(c)=1 for c<=1.
    Certificate: x<1 and exp(-c(1-x)) - x <= 0  ==>  z(c) <= x  (Lemma z(a): psi_c<0 exactly on (z(c),1), psi_c(0)>0)."""
    if c in _z: return _z[c]
    r = 1.0
    if c > 1:
        cf = float(c); x = 0.0
        for _ in range(200000):
            xn = math.exp(-cf * (1.0 - x))
            if abs(xn - x) <= 1e-16 * xn: x = xn; break
            x = xn
        ci = I(c)
        for eta in (1e-12, 1e-9, 1e-6, 1e-3, 3e-2):
            xc = x + eta * (1.0 - x)
            if 0.0 < xc < 1.0:
                xi_ = I(xc)
                if is_le(iv.exp(-ci * (1 - xi_)), xi_):
                    r = xc; break
    _z[c] = r
    return r

# ---------------------------------------------------------------- trusted evaluation
class Par:
    def __init__(s, C, q0, eta0, xiT, invD):
        s.C = Fr(C); s.q0 = Fr(q0); s.eta0 = Fr(eta0); s.xiT = Fr(xiT)
        s.Delta = Fr(1, invD); s.ncell = s.C / s.Delta
        assert s.ncell.denominator == 1, "C/Delta must be an integer"
        s.ncell = int(s.ncell)
        assert s.Delta > s.q0 > 0
        s.omega = 1 / (1 - I(s.q0)) ** 2      # interval

def cond1(P):
    """(1/2 - q0/xiT)(1-z*) > omega z*, z* = z((xiT-q0)/2), and xiT/q0 >= 4"""
    zs = zup((P.xiT - P.q0) / 2); z = I(zs)
    lhs = (I(Fr(1, 2)) - I(P.q0 / P.xiT)) * (1 - z); rhs = P.omega * z
    return is_lt(rhs, lhs) and P.xiT / P.q0 >= 4, zs, lhs, rhs

def cond2(P):
    """(SNhyp) at (eta,q,lambda) = (eta0,q0,C);  eta0 < 2"""
    eta = I(P.eta0); q = I(P.q0); lam = I(P.C); p6 = iv.pi ** 2 / 6
    x = 2 * eta / (1 - q)
    lhs = (1 - eta / 2) * (lam - 2 * eta - p6)
    rhs = (iv.exp(x) - 1) / x * (4 * eta + p6) / (1 - q)
    return is_lt(rhs, lhs) and P.eta0 < 2, lhs, rhs

def expo(P, cm, cp, xm, opt):
    """For an option of the list after Prop. regI, return (Yeff, zbar): the bounds are
    loss >= 1-exp(-Yeff(1-zbar)), gain <= exp(-Yeff(1-zbar)) (exp(omega eps zbar)-1).
    Admissibility is checked in exact rational arithmetic."""
    q0 = P.q0
    if opt[0] == "A":
        y = opt[1]
        assert q0 <= y <= xm - q0 and cm - y >= 2 * q0, "(A',y) inadmissible"
        return y - q0, zup(cm - y)
    if opt[0] == "B":
        y1, y2 = opt[1], opt[2]
        arg = cm - y1 + y2 - q0
        assert cp <= xm and 0 <= y1 <= cm / 2 and 0 <= y2 <= (xm - cp) / 2 and arg >= 2 * q0, "(B) inadmissible"
        return max(Fr(0), y1 + y2 - 2 * q0), zup(arg)
    raise ValueError

def eps_plus(cm, cp, etap, xp):
    return etap if cm >= 2 * etap else min(cp, xp)

def verify_box(P, xm, xp, etap, lossopt, gainopt, tail_y):
    """returns (ok, upper bound of the right side of (cells), tail slack lower bound)"""
    assert P.C >= xp and xm <= xp and etap >= xp     # etap >= every eta of the box
    tot = iv.mpf(0)
    wG = I(P.Delta + P.q0); wL = I(P.Delta - P.q0)
    for i in range(P.ncell):
        cm = i * P.Delta; cp = cm + P.Delta
        eps = I(eps_plus(cm, cp, etap, xp))
        g = gainopt[i]
        if g[0] == "0":
            G = iv.exp(P.omega * eps * I(zup(cm))) - 1
        else:
            Y, zb = expo(P, cm, cp, xm, g); zb = I(zb)
            G = iv.exp(-I(Y) * (1 - zb)) * (iv.exp(P.omega * eps * zb) - 1)
        l = lossopt[i]
        if l is None:
            Lm = iv.mpf(0)
        else:
            Y, zb = expo(P, cm, cp, xm, l)
            Lm = 1 - iv.exp(-I(Y) * (1 - I(zb)))
        assert G.a >= 0 and Lm.a >= 0
        tot += wG * G - wL * Lm
    # tail (tailII): (A',y) admissible at c^- = C
    Y, zb = expo(P, P.C, P.C + P.Delta, xm, ("A", tail_y)); zb = I(zb)
    epsT = I(etap if P.C >= 2 * etap else xp)
    slack = I(Y) * (1 - zb) - P.omega * epsT * zb
    return (tot.b < 0 and slack.a >= 0), float(mpf(tot.b)), float(mpf(slack.a))

# ---------------------------------------------------------------- untrusted search
def search(P, xm, xp, etap, sub, ZA, ZB):
    """grid: y multiples of delta = Delta/sub.  ZA[m] = zup(m delta), ZB[m] = zup(m delta - q0)."""
    d = P.Delta / sub; q0 = P.q0; fq0 = float(q0); fd = float(d); om = float(1 / (1 - q0) ** 2)
    kmin = math.ceil(q0 / d); kmax = math.floor((xm - q0) / d)
    mmin = math.ceil(2 * q0 / d)              # c^- - y >= 2 q0
    mminB = math.ceil(3 * q0 / d)             # arg >= 2 q0, arg = m d - q0
    lossopt = []; gainopt = []
    def bestA(i_sub):                         # c^- = i_sub * d
        k = np.arange(kmin, min(kmax, i_sub - mmin) + 1)
        if len(k) == 0: return None
        z = ZA[i_sub - k]
        return k, (k * fd - fq0) * (1 - z), z
    for i in range(P.ncell):
        cm = i * P.Delta; cp = cm + P.Delta
        eps = float(eps_plus(cm, cp, etap, xp))
        cand_f = [0.0]; cand_g = [math.expm1(om * eps * ZA[i * sub])]; cand_lo = [None]; cand_go = [("0",)]
        A = bestA(i * sub)
        if A is not None:
            k, f, z = A
            b = int(f.argmax()); cand_f.append(float(f[b])); cand_lo.append(("A", int(k[b]) * d))
            g = np.exp(-f) * np.expm1(om * eps * z); b = int(g.argmin())
            cand_g.append(float(g[b])); cand_go.append(("A", int(k[b]) * d))
        if cp <= xm:
            k2 = math.floor((xm - cp) / (2 * d))
            k1 = np.arange(0, (i * sub) // 2 + 1)
            m = i * sub - k1 + k2
            k1 = k1[m >= mminB]; m = m[m >= mminB]
            if len(k1):
                z = ZB[m]
                f = np.maximum(0.0, (k1 + k2) * fd - 2 * fq0) * (1 - z)
                b = int(f.argmax()); cand_f.append(float(f[b])); cand_lo.append(("B", int(k1[b]) * d, k2 * d))
                g = np.exp(-f) * np.expm1(om * eps * z); b = int(g.argmin())
                cand_g.append(float(g[b])); cand_go.append(("B", int(k1[b]) * d, k2 * d))
        b = int(np.argmax(cand_f)); lossopt.append(cand_lo[b] if cand_f[b] > 0 else None)
        gainopt.append(cand_go[int(np.argmin(cand_g))])
    # tail
    A = bestA(P.ncell * sub)
    epsT = float(etap if P.C >= 2 * etap else xp)
    k, f, z = A
    s = f - om * epsT * z
    tail_y = int(k[int(s.argmax())]) * d
    return lossopt, gainopt, tail_y

def main():
    C = Fr(sys.argv[1]); q0 = Fr(float(sys.argv[2])); eta0 = Fr(float(sys.argv[3])); xiT = Fr(float(sys.argv[4]))
    ratio = float(sys.argv[5]); log = sys.argv[6]
    invD = int(sys.argv[7]) if len(sys.argv) > 7 else 128
    sub = int(sys.argv[8]) if len(sys.argv) > 8 else 4
    P = Par(C, q0, eta0, xiT, invD)
    t0 = time.time()
    f = open(log, "a")
    c1 = cond1(P); c2 = cond2(P)
    f.write("PARAM C=%s q0=%r eta0=%r xiT=%r Delta=1/%d ratio=%g sub=%d\n" % (C, float(q0), float(eta0), float(xiT), invD, ratio, sub))
    f.write("COND1 %s : z*<=%.9f ; lhs>=%s rhs<=%s ; xiT/q0=%.1f\n" % (c1[0], c1[1], mpf(c1[2].a), mpf(c1[3].b), float(xiT / q0)))
    f.write("COND2 %s : lhs>=%s rhs<=%s\n" % (c2[0], mpf(c2[1].a), mpf(c2[2].b)))
    d = P.Delta / sub; nm = P.ncell * sub + sub * 4
    ZA = np.array([zup(m * d) for m in range(nm + 1)])
    ZB = np.array([zup(m * d - q0) if m * d - q0 > 0 else 1.0 for m in range(2 * nm + 1)])
    # xi grid: doubles (exact rationals), consecutive boxes share end points
    g = [float(eta0)]
    while g[-1] < float(xiT):
        nx = g[-1] * ratio; assert nx > g[-1]
        g.append(min(float(xiT), nx))
    assert Fr(g[0]) == eta0 and Fr(g[-1]) == xiT
    allok = c1[0] and c2[0]; worst = (-1e9, None); wt = (1e9, None); nb = 0
    for i in range(len(g) - 1):
        xm = Fr(g[i]); xp = Fr(g[i + 1]); etap = xp
        lo, go, ty = search(P, xm, xp, etap, sub, ZA, ZB)
        ok, tot, slack = verify_box(P, xm, xp, etap, lo, go, ty)
        nb += 1
        f.write("%s xi in [%r,%r] eta in [%r,%r] cells<=%.9f tail_slack>=%.6f tail_y=%s t=%.0fs\n" % (
            "ok" if ok else "FAIL", g[i], g[i + 1], float(max(eta0, xm / 2)), g[i + 1], tot, slack, float(ty), time.time() - t0)); f.flush()
        allok &= ok
        if tot > worst[0]: worst = (tot, (g[i], g[i + 1]))
        if slack < wt[0]: wt = (slack, (g[i], g[i + 1]))
    res = "RESULT C=%s q0=%r eta0=%r xiT=%r Delta=1/%d ratio=%g: %s ; cond1=%s cond2=%s ; boxes=%d ; largest rhs of (cells)=%r ; least tail slack=%r ; time %.0fs\n" % (
        C, float(q0), float(eta0), float(xiT), invD, ratio, "ALL VERIFIED" if allok else "FAILURES", c1[0], c2[0], nb, worst, wt, time.time() - t0)
    f.write(res); f.close(); print(res)

if __name__ == "__main__":
    main()
