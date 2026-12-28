"""Regime I (Proposition regI of the paper), independent second implementation.

usage: python3 reg1.py C qlo qhi ratio logfile [dratio]
Covers [qlo,qhi) by intervals [q1,q2), q2 = min(qhi, fl(q1*ratio)); resumable
(intervals already logged 'ok' in logfile are skipped; a final RESULT line is
written when every interval of the grid is ok).

Structure: an UNTRUSTED float search proposes, for every depth j, one loss
option and one gain option; the TRUSTED kernel (verify_box / verify_tail /
tw_first) re-checks admissibility in integer arithmetic and evaluates the
bounds with outward rounding (rig.py).
"""
import sys, time, math, os
from fractions import Fraction
import numpy as np
from rig import up, dn, exp_up, exp_lo, exp_up_pos, ln_up, log1p_up, sum_up, sum_dn, INF

# ---------------------------------------------------------------- tables
def tables(q1, q2, amax):
    """Bounds valid for every q in [q1,q2] (p=1-q), a = 0..amax:
    L[a] >= ln alpha_a (a>=2), Z[a] >= zeta_a (a>=1), M[a] >= ln(1+rho zeta_a),
    Mp[a] >= ln(1+rho zeta_a/alpha_a) (a>=2)."""
    a = np.arange(amax + 1, dtype=np.float64)
    p1 = 1.0 - q1
    # untrusted Newton iteration for the least root of p1 + q1 x^a - x (from the left)
    x = np.full(amax + 1, p1)
    with np.errstate(all="ignore"):
        for _ in range(100):
            xa1 = np.power(x, a - 1)
            f = p1 + q1 * xa1 * x - x
            fp = q1 * a * xa1 - 1.0
            step = np.where(fp < -1e-300, -f / fp, 0.0)
            xn = np.minimum(np.maximum(x + step, x), 1.0)
            if np.array_equal(xn, x): break
            x = xn
    x[:2] = 1.0
    x = np.where(a * q1 <= 1.0, 1.0, x)
    # trusted certification: A in (0,1] with (1-q1) + q1*A^a - A <= 0  ==> alpha_a(1-q1) <= A
    p1u = up(1.0 - q1)
    A = np.ones(amax + 1); L = np.zeros(amax + 1); Z = np.ones(amax + 1)
    todo = (x < 1.0) & (a >= 2)
    for eta in (1e-9, 1e-6, 1e-3, 3e-2):
        if not todo.any(): break
        xc = np.minimum(x + eta * (1.0 - x), 1.0)
        xc = np.where(todo, xc, 1.0)
        Lc = ln_up(xc)                              # >= ln xc
        Zc = exp_up(np.minimum(up(a * Lc), 0.0))    # >= xc^a
        ok = todo & (up(up(q1 * Zc) + p1u) <= xc) & (xc < 1.0)
        A = np.where(ok, xc, A); L = np.where(ok, Lc, L); Z = np.where(ok, Zc, Z)
        todo &= ~ok
    Z[:2] = 1.0; L[:2] = 0.0
    assert np.all(L <= 0) and np.all((Z > 0) & (Z <= 1.0))
    rho = up(q2 / dn(1.0 - q2))                     # >= q/(1-q) on the interval
    M = log1p_up(up(rho * Z))
    den = dn(dn(dn(1.0 - q2) * dn(1.0 - Z)) + Z)    # <= (1-q)(1-zeta)+zeta = alpha, at zeta=Z
    assert np.all(den > 0)
    Y = np.minimum(up(Z / den), 1.0)                # >= zeta_a/alpha_a  (which is <= 1)
    Mp = log1p_up(up(rho * Y))
    return dict(L=L, Z=Z, M=M, Mp=Mp, A=A)

# ---------------------------------------------------------------- trusted kernel
def tw_first(T, r0):
    """least D in [4, r0+1] for which (TWhyp) is certified on the q-interval, or None"""
    D = np.arange(4, r0 + 2)
    a = D // 2                                      # = ceil((D-1)/2) for integer D
    assert np.all(2 * a >= D - 1) and np.all(2 * a <= D) and np.all(a >= 2)
    lhs = dn(dn(0.5 - up(1.0 / D)) * (-T["L"][a]))
    ok = lhs > T["Mp"][a]
    i = np.flatnonzero(ok)
    return int(D[i[0]]) if len(i) else None

def _loss(T, j, typ, v1, v2, D1):
    """lower bounds of delta_{N-j}; typ 0: none (0), 1: (LA') with v=v1, 2: (LB) with v1,v2"""
    a0 = np.where(typ == 1, j - v1, j - v1 + v2)
    ok1 = (typ == 1) & (j >= 1) & (v1 >= 1) & (v1 <= D1) & (a0 >= 2) & (v2 == 0)
    ok2 = (typ == 2) & (j >= 0) & (j <= D1) & (v1 >= 0) & (2 * v1 <= j) & (v2 >= 0) & (2 * v2 <= D1 - j) & (a0 >= 2)
    assert np.all((typ == 0) | ok1 | ok2), "inadmissible loss option"
    a0 = np.where(typ == 0, 2, a0)
    vt = np.where(typ == 0, 0, v1 + v2).astype(np.float64)
    x = np.minimum(up(vt * T["L"][a0]), 0.0)
    return np.maximum(dn(1.0 - exp_up(x)), 0.0)

def _gain(T, j, e, typ, v1, v2, D1):
    """upper bounds of gain_j; typ 0: (G0), 1: (GA') with v=v1, 2: (GB) with v1,v2
    (factor without 1/alpha if v1=0)."""
    assert np.all(j >= 1) and np.all(e >= 1)
    a0 = np.where(typ == 0, j, np.where(typ == 1, j - v1, j - v1 + v2))
    ok0 = (typ == 0)
    ok1 = (typ == 1) & (v1 >= 1) & (v1 <= D1) & (a0 >= 2) & (v2 == 0)
    ok2 = (typ == 2) & (j <= D1) & (v1 >= 0) & (2 * v1 <= j) & (v2 >= 0) & (2 * v2 <= D1 - j) & (a0 >= 2)
    assert np.all(ok0 | ok1 | ok2), "inadmissible gain option"
    vt = np.where(typ == 0, 0, v1 + v2).astype(np.float64)
    usep = (typ == 2) & (v1 >= 1)
    Mx = np.where(usep, T["Mp"][a0], T["M"][a0])
    pref = exp_up(np.minimum(up(vt * T["L"][a0]), 0.0))
    br = up(exp_up_pos(up(e.astype(np.float64) * Mx)) - 1.0)
    assert np.all(br >= 0)
    return up(pref * br)

def verify_box(T, r0, D1, D2, lo, go):
    """certified margin of  sum_{j=0}^{r0} loss - sum_{j=1}^{r0} gain  for all D in [D1,D2],
    E in [ceil(D1/2), D2] (e_j <= min(j,D2)); lo/go = (typ,v1,v2) arrays for j=0..r0 / j=1..r0."""
    assert 1 <= D1 <= D2 <= r0
    j0 = np.arange(0, r0 + 1); j1 = np.arange(1, r0 + 1)
    assert all(len(x) == r0 + 1 for x in lo) and all(len(x) == r0 for x in go)
    l = _loss(T, j0, lo[0], lo[1], lo[2], D1)
    g = _gain(T, j1, np.minimum(j1, D2), go[0], go[1], go[2], D1)
    return sum_dn(l) - sum_up(g)          # > 0 certifies (float difference of the two bounds; sign is exact)

def verify_tail(T, r0, D1, D2, vl, tg, vg):
    """Lemma tail(b) at depth r0+1 > D2: B_g (G0 if tg==0 else GA' with vg) <= B_l (LA' with vl)"""
    assert D2 <= r0
    j = np.array([r0 + 1]); z = np.array([0])
    l = _loss(T, j, np.array([1]), np.array([vl]), z, D1)
    g = _gain(T, j, np.array([D2]), np.array([tg]), np.array([vg]), z, D1)
    return float(l[0]) - float(g[0])      # >= 0 certifies

# ---------------------------------------------------------------- untrusted search
F20 = np.arange(1, 21) / 20.0
def search(T, r0, D1, D2):
    L, M, Mp = T["L"], T["M"], T["Mp"]
    j = np.arange(0, r0 + 2)                        # depths 0..r0+1 (the last one for the tail)
    e = np.minimum(j, D2).astype(np.float64)
    nj = len(j)
    # primed options
    vmax = np.minimum(D1, j - 2)
    if D1 <= 40:
        V = np.arange(1, D1 + 1)[:, None] + 0 * j[None, :]
    else:
        V = np.floor(F20[:, None] * vmax[None, :] + 1e-9).astype(np.int64)
    val = (V >= 1) & (V <= vmax[None, :])
    Vc = np.where(val, V, 0)
    a0 = np.where(val, j[None, :] - Vc, 2)
    pre = np.exp(Vc * L[a0])
    lossP = np.where(val, 1.0 - pre, -1.0)
    gainP = np.where(val, pre * np.expm1(e[None, :] * M[a0]), INF)
    bl = lossP.argmax(0); bg = gainP.argmin(0); cols = np.arange(nj)
    ltyp = np.where(lossP[bl, cols] > 0, 1, 0); lv1 = np.where(ltyp == 1, Vc[bl, cols], 0); lv2 = np.zeros(nj, dtype=np.int64)
    lbest = np.maximum(lossP[bl, cols], 0.0)
    g0 = np.expm1(e * M[np.maximum(j, 1)])
    gbest = gainP[bg, cols]
    gtyp = np.where(gbest < g0, 1, 0); gv1 = np.where(gtyp == 1, Vc[bg, cols], 0); gv2 = np.zeros(nj, dtype=np.int64)
    gbest = np.minimum(gbest, g0)
    tail = (int(lv1[-1]), int(gtyp[-1]), int(gv1[-1]))
    # block options for j <= D1
    jb = np.arange(0, min(D1, r0) + 1)
    eb = e[jb]
    for f1 in (0.0, 0.5, 1.0):
        for f2 in (0.0, 0.25, 0.5, 0.75, 1.0):
            v1 = np.floor(f1 * (jb // 2) + 1e-9).astype(np.int64)
            v2 = np.floor(f2 * ((D1 - jb) // 2) + 1e-9).astype(np.int64)
            a = jb - v1 + v2
            ok = (a >= 2) & (v1 + v2 >= 1)
            ac = np.where(ok, a, 2)
            pre = np.exp((v1 + v2) * L[ac])
            ls = np.where(ok, 1.0 - pre, -1.0)
            gn = np.where(ok, pre * np.expm1(eb * np.where(v1 >= 1, Mp[ac], M[ac])), INF)
            b = ls > lbest[jb]
            ltyp[jb] = np.where(b, 2, ltyp[jb]); lv1[jb] = np.where(b, v1, lv1[jb]); lv2[jb] = np.where(b, v2, lv2[jb])
            lbest[jb] = np.where(b, ls, lbest[jb])
            b = gn < gbest[jb]
            gtyp[jb] = np.where(b, 2, gtyp[jb]); gv1[jb] = np.where(b, v1, gv1[jb]); gv2[jb] = np.where(b, v2, gv2[jb])
            gbest[jb] = np.where(b, gn, gbest[jb])
    lo = (ltyp[:r0 + 1], lv1[:r0 + 1], lv2[:r0 + 1])
    go = (gtyp[1:r0 + 1], gv1[1:r0 + 1], gv2[1:r0 + 1])
    return lo, go, tail

# ---------------------------------------------------------------- driver
def dboxes(DT, dratio):
    out = []; D = 1
    while D <= DT - 1:
        D2 = D if D <= 40 else min(DT - 1, max(D, int(math.floor(D * dratio))))
        out.append((D, D2)); D = D2 + 1
    return out

def check_interval(C, q1, q2, dratio):
    """returns (ok, r0, DT, nboxes, worst_abs, worst_rel, box, msg)"""
    r0 = math.floor(Fraction(C) / Fraction(q2)) + 1      # exact: r >= C/q > C/q2  ==> r >= r0
    T = tables(q1, q2, r0 + 1)
    DT = tw_first(T, r0)
    if DT is None:
        return (False, r0, None, 0, None, None, None, "no D_T <= r0+1")
    wa = (INF, None); wr = (INF, None); nb = 0
    for (D1, D2) in dboxes(DT, dratio):
        lo, go, tail = search(T, r0, D1, D2)
        m = verify_box(T, r0, D1, D2, lo, go)
        if tail[0] < 1:
            return (False, r0, DT, nb, None, None, (D1, D2), "no tail loss option")
        mt = verify_tail(T, r0, D1, D2, *tail)
        if not (m > 0 and mt >= 0):
            return (False, r0, DT, nb, m, mt, (D1, D2), "box fails: margin=%r tail=%r" % (m, mt))
        nb += 1
        E1 = (D1 + 1) // 2
        if m < wa[0]: wa = (m, (D1, D2))
        if m / E1 < wr[0]: wr = (m / E1, (D1, D2))
    return (True, r0, DT, nb, wa, wr, None, "")

def grid(qlo, qhi, ratio):
    g = [qlo]
    while g[-1] < qhi:
        nx = g[-1] * ratio
        assert nx > g[-1]
        g.append(min(qhi, nx))
    return g

def main():
    C = Fraction(sys.argv[1]); qlo = float(sys.argv[2]); qhi = float(sys.argv[3]); ratio = float(sys.argv[4])
    log = sys.argv[5]; dratio = float(sys.argv[6]) if len(sys.argv) > 6 else 1.03
    g = grid(qlo, qhi, ratio)
    done = {}
    if os.path.exists(log):
        for line in open(log):
            w = line.split()
            if w and w[0] == "ok": done[(w[1], w[2])] = line
    t0 = time.time(); allok = True; nbox = 0; wabs = (INF, None); wrel = (INF, None); rmin = 10**9; rmax = 0
    f = open(log, "a")
    for i in range(len(g) - 1, 0, -1):
        q1, q2 = g[i - 1], g[i]
        key = (repr(q1), repr(q2))
        if key in done:
            w = done[key].split()
            r0 = int(w[3][3:]); nb = int(w[5][6:]); ma = float(w[6][5:]); mr = float(w[8][5:])
            bx = w[7]; bxr = w[9]
        else:
            ok, r0, DT, nb, wa, wr, box, msg = check_interval(C, q1, q2, dratio)
            if not ok:
                f.write("FAIL %r %r r0=%d DT=%r box=%r %s\n" % (q1, q2, r0, DT, box, msg)); f.flush(); allok = False
                continue
            ma, bx = wa[0], "D=%d..%d" % wa[1]; mr, bxr = wr[0], "D=%d..%d" % wr[1]
            f.write("ok %r %r r0=%d DT=%d boxes=%d wabs=%.6f %s wrel=%.6f %s t=%.0fs\n" % (q1, q2, r0, DT, nb, ma, bx, mr, bxr, time.time() - t0)); f.flush()
        nbox += nb; rmin = min(rmin, r0); rmax = max(rmax, r0)
        if ma < wabs[0]: wabs = (ma, (q1, q2), r0, bx)
        if mr < wrel[0]: wrel = (mr, (q1, q2), r0, bxr)
    res = "RESULT C=%s q in [%r,%r) ratio=%g dratio=%g: %s ; intervals=%d ; boxes=%d ; r0 in [%d,%d] ; worst abs=%r ; worst rel(E1)=%r ; time %.0fs\n" % (
        C, qlo, qhi, ratio, dratio, "ALL VERIFIED" if allok else "FAILURES", len(g) - 1, nbox, rmin, rmax, wabs, wrel, time.time() - t0)
    f.write(res); f.close(); print(res)

if __name__ == "__main__":
    main()
