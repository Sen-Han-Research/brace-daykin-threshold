#!/usr/bin/env python3
"""Independent verifier of (*) in Regime I, written from the mathematical statement.

For each half-open q-interval [q1,q2) and each (D,E)-box it proves, for all q in the interval,
all r >= C/q and all integers (D,E) in the box:   sum_{j=1}^r gainUB_j < sum_{j=0}^r lossLB_j.

Rigour model:
 * q-interval end points are binary floats, used as exact rationals; R = floor(C/q2)+1 is exact (Fraction).
 * upper bounds x_a >= alpha_a(1-q1) are certified by interval arithmetic (mpmath.iv, 100 bits): p+q x^a-x < 0.
 * the three tables  T1[a] >= ln alpha_a,  T2[a] >= ln(1+rho zeta_a),  T3[a] >= ln(1+rho zeta_a/alpha_a)
   (valid on the whole q-interval) are upper end points of mpmath.iv enclosures, rounded up to doubles.
 * exp is NOT taken from libm: exp_up(x) = TABLE[floor(64x)] * P(x - floor(64x)/64) * (1+1e-11), where TABLE is an
   mpmath.iv-certified table of upper bounds of exp(k/64), P is the degree-5 Taylor upper bound; the factor 1+1e-11
   dominates all rounding errors of the <= 20 IEEE operations involved (each relative error <= 2^-53) including the
   rounding of the product v*T (|x|<=700, so exp(|x| 2^-52) < 1+2e-13).
 * sums: float sums of <= 6002 terms; padded by 1e-9*(sum of absolute values)+1e-9.
So the only things trusted are: IEEE-754 double +,-,*,/ in numpy, mpmath.iv, python Fractions, and this code.

usage: mycheck.py C qlo qhi ratio_q ratio_box [exact_upto] [compat]

--- extension (mycheckF.py) -------------------------------------------------------------------------------
usage: mycheckF.py C qlo qhi ratio_q ratio_box [exact_upto] [mode]
mode is a string of flags separated by '+':
   compat : as in the original program
   A      : add the options (LA'),(GA') of Lemma options (windows): for 1<=j<=r, 1<=v<=D, a0=j-v>=2:
            delta_{N-j} >= 1-alpha_{a0}^v ,  gain_j <= alpha_{a0}^v [(1+rho zeta_{a0})^{e_j}-1].
            In a box [D1,D2]x[Elo,Ehi] v ranges over v<=D1 (admissible for every D in the box), e_j is taken at (D2,Ehi).
   E1     : use, for each D-box [D1,D2], the single E-box [ceil(D1/2), D2] instead of a partition of the E-range
            (still a covering of all admissible E; the old options (LA),(GA) are then used with v<=ceil(D1/2)-1 resp. ceil(D1/2)).
Without the flags A and E1 the program performs exactly the computations of the original (all changes are guarded by AP / E1).
All changes are marked "# F:".
"""
import sys, math, time
from fractions import Fraction
import numpy as np
from mpmath import iv
iv.prec = 100

def fup(x):
    """double >= upper end point of the iv number x"""
    f = float(x.b)
    return float(np.nextafter(np.nextafter(f, np.inf), np.inf))

# ---------------- certified exp -----------------
KLO, KHI = -700 * 64, 50 * 64
EXPT = np.array([fup(iv.exp(iv.mpf(k) / 64)) for k in range(KLO, KHI + 2)])
def exp_up(x):
    """elementwise upper bound of exp(x) (x float array); +inf for x>49.9; x<-700 is treated as -700."""
    x = np.asarray(x, dtype=float)
    big = x > 49.9
    xx = np.where(big, 0.0, np.maximum(x, -700.0))
    k = np.floor(xx * 64.0)
    r = xx - k / 64.0                     # in [0,1/64]
    poly = 1.0 + r * (1.0 + r * (0.5 + r * (0.16666666666666669 + r * (0.041666666666666671 + r * 0.011))))
    out = EXPT[k.astype(np.int64) - KLO] * poly * (1.0 + 1e-11)
    return np.where(big, np.inf, out)

# ---------------- tables for a q-interval -----------------
def tables(q1, q2, A):
    """T1,T2,T3 (index a=0..A; index 0 unused) valid for all q in [q1,q2]."""
    p = 1.0 - q1
    a = np.arange(2, A + 1, dtype=float)
    x = np.ones(A + 1)
    sel = a * q1 > 1.0 + 1e-9
    aa = a[sel]
    if len(aa):
        xm = (1.0 / (q1 * aa)) ** (1.0 / (aa - 1.0))
        lo = np.full(len(aa), p); hi = xm.copy()
        for _ in range(64):                       # plain float bisection: only a proposal
            mid = 0.5 * (lo + hi)
            neg = (p + q1 * mid ** aa - mid) < 0
            hi = np.where(neg, mid, hi); lo = np.where(neg, lo, mid)
        cand = np.minimum(hi * (1 + 1e-13) + 1e-15, 1.0)
        x[2:][sel] = cand
    Q1 = iv.mpf(q1); P = 1 - Q1; Q2 = iv.mpf(q2); rho = Q2 / (1 - Q2); pm = 1 - Q2
    T1 = np.zeros(A + 1); T2 = np.zeros(A + 1); T3 = np.zeros(A + 1)
    t23 = fup(iv.log(1 + rho))
    T2[:] = t23; T3[:] = t23
    ncert = 0
    for ai in range(2, A + 1):
        xa = x[ai]
        if xa >= 1.0: continue
        X = iv.mpf(float(xa)); Z = X ** ai
        if not ((P + Q1 * Z - X).b < 0):          # certification of alpha_a(1-q1) < xa  (h(0)=p>0 > h(xa))
            continue                              # not certified: keep the trivial bound 1
        ncert += 1
        T1[ai] = fup(iv.log(X))
        T2[ai] = fup(iv.log(1 + rho * Z))
        T3[ai] = fup(iv.log(1 + rho * Z / (pm * (1 - Z) + Z)))
    # the true quantities are non-increasing in a, so running minima are still upper bounds
    T1[1:] = np.minimum.accumulate(T1[1:]); T2[1:] = np.minimum.accumulate(T2[1:]); T3[1:] = np.minimum.accumulate(T3[1:])
    return T1, T2, T3, ncert

def edges(maxv, exact, rb):
    ed = [(i, i) for i in range(1, min(exact, maxv) + 1)]
    lo = exact + 1
    while lo <= maxv:
        hi = min(maxv, max(lo, int(math.floor(lo * rb))))
        ed.append((lo, hi)); lo = hi + 1
    return ed

FRA = (0.2, 0.4, 0.6, 0.8, 1.0)
FRP = tuple(i / 20.0 for i in range(1, 21))       # F: fractions of the maximal v for the options (LA'),(GA')

def vlist_prime(D1, jarr, exact):
    """F: list of integer arrays v (one entry per element of jarr) for options (LA'),(GA');
    every returned (v, ok) has, where ok:  1 <= v <= D1  and  j - v >= 2  (hence j >= 3 >= 1)."""
    out = []
    vm = np.minimum(D1, jarr - 2)
    if D1 <= exact:
        for v0 in range(1, D1 + 1):
            v = np.full(jarr.shape, v0, dtype=np.int64)
            out.append((v, (v >= 1) & (v <= D1) & (jarr - v >= 2)))
    else:
        for f in FRP:
            v = np.floor(f * vm).astype(np.int64)
            out.append((v, (v >= 1) & (v <= D1) & (jarr - v >= 2)))
    return out

F1 = (0.0, 0.5, 1.0)
F2 = (0.0, 0.25, 0.5, 0.75, 1.0)

def check_interval(C, q1, q2, rb, exact, compat=False, Rforce=None, AP=False, E1=False):
    Cf = Fraction(C)
    R = int(Cf / Fraction(q2)) + 1                 # r >= C/q > C/q2  =>  r >= floor(C/q2)+1   (exact)
    if Rforce: R = Rforce
    A = R + 2
    T1, T2, T3, ncert = tables(q1, q2, A)
    # --- Lemma TW threshold
    DT = None
    for D in range(4, R + 2):
        a = D // 2                                  # = ceil((D-1)/2)
        if (0.5 - 1.0 / D) * (-T1[a]) * (1 - 1e-9) > T3[a] * (1 + 1e-9) + 1e-300 and T1[a] < 0:
            DT = D; break
    if DT is None: return dict(ok=False, why="no D_T <= R+1", R=R)
    Dmax = DT - 1
    j = np.arange(0, R + 2)
    worst = (1e18, None, None); nb = 0
    ed = edges(Dmax, exact, rb)
    for (D1, D2) in ed:
        nB = min(D1, R + 1) + 1                     # indices j=0..min(D1,R+1): inside the block for every D in the box
        jb = j[:nB]
        for (Ea, Eb) in ([((D1 + 1) // 2, D2)] if E1 else ed):      # F: flag E1 -> one E-box [ceil(D1/2), D2]
            Elo = max(Ea, (D1 + 1) // 2); Ehi = min(Eb, D2)
            if Elo > Ehi: continue
            nb += 1
            e = np.where(j > 2 * Ehi, Ehi, np.minimum(j, D2)).astype(float)
            # ---------- loss: X = log of an upper bound for g_i
            X = np.zeros(R + 2)
            vmax = np.where(j >= 2 * Ehi, Elo, Elo - 1)
            for f in FRA:
                if compat: v = np.minimum(np.floor(f * vmax).astype(np.int64), np.maximum(j - 2, 0))
                else:      v = np.floor(f * np.minimum(vmax, j - 2)).astype(np.int64)
                ok = v >= 1; a = np.where(ok, j - v, 1)
                X = np.minimum(X, np.where(ok & (a >= 2), v * T1[a], 0.0))
            Xb = X[:nB]
            opts = []
            for f2 in (FRA if compat else F2):
                if compat: v2 = (np.floor(f2 * (D1 - jb)) // 2).astype(np.int64)
                else:      v2 = np.floor(f2 * ((D1 - jb) // 2)).astype(np.int64)
                for f1 in F1:
                    v1 = np.floor(f1 * (jb // 2)).astype(np.int64)
                    a = jb - v1 + v2; v = v1 + v2
                    ok = (v >= 1) & (a >= 2); a = np.where(ok, a, 1)
                    Xb = np.minimum(Xb, np.where(ok, v * T1[a], 0.0))
                    opts.append((v1, v2, a, ok, f1))
            X[:nB] = Xb
            if AP:                                                          # F: (LA')  [needs 1<=j<=r: j<=R<=r here]
                VP = vlist_prime(D1, j, exact)
                for (v, ok) in VP:
                    a = np.where(ok, j - v, 1)
                    X = np.minimum(X, np.where(ok, v * T1[a], 0.0))
            loss = 1.0 - exp_up(X)
            # ---------- gain
            G = exp_up(e * T2[np.maximum(j, 1)]) - 1.0                      # (G0)
            for f in FRA:
                if compat: v = np.minimum(int(math.floor(f * (Elo - 1))), np.maximum(j - 2, 0))
                else:      v = np.floor(f * np.minimum(Elo - 1, j - 2)).astype(np.int64)
                ok = (v >= 1) & (j - v >= 2); a = np.where(ok, j - v, 1)
                val = exp_up(v * T1[a]) * (exp_up(e * T3[a]) - 1.0)        # (GA)
                G = np.minimum(G, np.where(ok, val, np.inf))
            Gb = G[:nB]; eb = e[:nB]
            for (v1, v2, a, ok, f1) in opts:                               # (GB)
                if compat:
                    if f1 == 0.0: TT = T2[a]; ok2 = ok & (v2 >= 1)
                    else:         TT = T3[a]; ok2 = ok
                else:
                    TT = np.where(v1 == 0, T2[a], T3[a]); ok2 = ok
                val = exp_up((v1 + v2) * T1[a]) * (exp_up(eb * TT) - 1.0)
                Gb = np.minimum(Gb, np.where(ok2, val, np.inf))
            G[:nB] = Gb
            if AP:                                                          # F: (GA')
                for (v, ok) in VP:
                    a = np.where(ok, j - v, 1)
                    val = exp_up(v * T1[a]) * (exp_up(e * T2[a]) - 1.0)
                    G = np.minimum(G, np.where(ok, val, np.inf))
            G[0] = 0.0
            sg = float(G[1:R + 1].sum()); sl = float(loss[0:R + 1].sum())
            tot_raw = sg - sl
            tot = tot_raw + 1e-9 * (sg + float(np.abs(loss[0:R + 1]).sum())) + 1e-9
            # ---------- tail j >= R+1 (needs R+1 > D for all D in the box)
            jt = R + 1
            if not jt > D2: return dict(ok=False, why="R+1<=D2", box=(D1, D2, Elo, Ehi), R=R)
            et = float(Ehi if jt > 2 * Ehi else D2)
            fr = np.array(FRA)
            vg = np.floor(fr * min(Elo - 1, jt - 2)).astype(np.int64)
            okg = vg >= 1; ag = np.where(okg, jt - vg, 1)
            gts = np.where(okg, exp_up(vg * T1[ag]) * (exp_up(et * T3[ag]) - 1.0), np.inf)
            gt = min(float(gts.min()), float(exp_up(np.array([et * T2[jt]]))[0] - 1.0))
            vl = np.floor(fr * min(Elo if jt >= 2 * Ehi else Elo - 1, jt - 2)).astype(np.int64)
            okl = vl >= 1; al_ = np.where(okl, jt - vl, 1)
            lt = float(np.where(okl, 1.0 - exp_up(vl * T1[al_]), 0.0).max())
            if AP:                                                          # F: tail with (GA'),(LA') at j=R+1 (Lemma tail')
                for (v, ok) in vlist_prime(D1, np.array([jt]), exact):
                    if not ok[0]: continue
                    v0 = int(v[0]); a0 = jt - v0
                    assert 1 <= v0 <= D1 and a0 >= 2
                    pw = float(exp_up(np.array([v0 * T1[a0]]))[0])
                    gt = min(gt, pw * (float(exp_up(np.array([et * T2[a0]]))[0]) - 1.0))
                    lt = max(lt, 1.0 - pw)
            if not (tot < -1e-3 and gt * (1 + 1e-9) + 1e-9 <= lt):
                return dict(ok=False, why="fail", box=(D1, D2, Elo, Ehi), tot=tot, gt=gt, lt=lt, R=R, DT=DT)
            rel = -tot / Elo
            if rel < worst[0]: worst = (rel, (D1, D2, Elo, Ehi), -tot, -tot_raw)
    return dict(ok=True, R=R, DT=DT, nb=nb, worst=worst, ncert=ncert)

if __name__ == "__main__":
    C = sys.argv[1]; QLO = float(sys.argv[2]); QHI = float(sys.argv[3]); RQ = float(sys.argv[4]); RB = float(sys.argv[5])
    EX = int(sys.argv[6]) if len(sys.argv) > 6 else 30
    flags = sys.argv[7].split('+') if len(sys.argv) > 7 else []
    compat = "compat" in flags; AP = "A" in flags; E1 = "E1" in flags         # F
    t0 = time.time(); q2 = QHI; ok = True; cnt = 0; gw = (1e18, None); gabs = (1e18, None)
    while q2 > QLO:
        q1 = max(QLO, q2 / RQ)
        if q1 < QLO * (1 + 1e-9): q1 = QLO
        res = check_interval(C, q1, q2, RB, EX, compat, None, AP, E1)
        cnt += 1
        if not res['ok']:
            ok = False; print("FAIL q in [%r,%r)" % (q1, q2), res, flush=True); break
        w = res['worst']
        if w[0] < gw[0]: gw = (w[0], (q1, q2), res['R'], res['DT'], w)
        if w[2] < gabs[0]: gabs = (w[2], (q1, q2), res['R'], res['DT'], w)
        print("ok [%.17g,%.17g) R=%d DT=%d boxes=%d cert=%d worst rel=%.6f box=%s abs=%.6f raw=%.9f t=%.0fs" % (
            q1, q2, res['R'], res['DT'], res['nb'], res['ncert'], w[0], w[1], w[2], w[3], time.time() - t0), flush=True)
        q2 = q1
    print("RESULT C=%s q in [%.17g,%.17g) mode=%s: %s ; intervals=%d ; worst rel=%s ; worst abs=%s ; time %.0fs" % (
        C, QLO, QHI, '+'.join(flags), "ALL VERIFIED" if ok else "FAILED", cnt, gw, gabs, time.time() - t0))
