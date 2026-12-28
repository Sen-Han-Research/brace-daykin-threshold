#!/usr/bin/env python3
"""Independent float evaluation of the Regime-I box functional, written from the paper
(Lemma options, Proposition regI 'Verification'). Shares no code with mycheckF.py.
NOT a certificate: plain doubles, libm exp/log.  alpha_a by Newton iteration from x=p (monotone from below).

box functional for q-interval [q1,q2), R=floor(C/q2)+1, box [D1,D2]x[Elo,Ehi]:
   alpha_a at p=1-q1, rho=q2/(1-q2), zeta/alpha <= z/((1-q2)(1-z)+z); e_j at (D2,Ehi); parameters at (D1,Elo).
   value = sum_{j=1}^R gain^+_j - sum_{j=0}^R loss^-_j ;   tail test at j=R+1.
mode 'sel' : the finite selection of options described in the paper
mode 'full': ALL admissible parameters (LB/GB all (v1,v2) only if D1<=FULLB, else the selection)
"""
import sys, math
from fractions import Fraction
import numpy as np
FULLB = 90

def alphas(q, A):
    """al[a], a=0..A (al[0]=al[1]=1): least root of x=p+q x^a, Newton from p."""
    p = 1.0 - q
    a = np.arange(0, A + 1, dtype=float)
    x = np.full(A + 1, p)
    act = a * q > 1.0
    for _ in range(400):
        xa1 = x ** (a - 1)
        f = p + q * xa1 * x - x
        fp = q * a * xa1 - 1.0
        step = np.where(act & (fp < 0), -f / np.where(fp < 0, fp, -1.0), 0.0)
        xn = x + step
        if np.max(np.abs(step)) < 1e-17: break
        x = np.where(act, np.minimum(xn, 1.0), x)
    x = np.where(act, x, 1.0); x[0] = 1.0; x[1] = 1.0
    return x

def box_value(C, q1, q2, D1, D2, Elo, Ehi, mode="sel", exact=40, R=None):
    if R is None: R = int(Fraction(C) / Fraction(q2)) + 1
    A = R + 2
    al = alphas(q1, A)
    idx = np.arange(A + 1)
    la = np.log(al)
    ze = al ** idx; ze[0] = 1.0; ze[1] = 1.0
    rho = q2 / (1.0 - q2)
    l2 = np.log1p(rho * ze)
    l3 = np.log1p(rho * ze / ((1 - q2) * (1 - ze) + ze))
    j = np.arange(0, R + 2)
    e = np.where(j > 2 * Ehi, Ehi, np.minimum(j, D2)).astype(float)
    L = np.zeros(R + 2)                       # loss lower bound (>=0)
    G = np.expm1(e * l2[np.maximum(j, 1)])    # (G0)
    def use(v, a, ok, kind):
        """v, a, ok arrays over j. kind: 'L' loss only, 'G2' gain with l2, 'G3' gain with l3"""
        nonlocal L, G
        a_ = np.where(ok, a, 1); pw = np.exp(v * la[a_])
        if kind == 'L':
            L = np.maximum(L, np.where(ok, 1 - pw, 0.0))
        elif kind == 'G2':
            G = np.minimum(G, np.where(ok, pw * np.expm1(e * l2[a_]), np.inf))
        else:
            G = np.minimum(G, np.where(ok, pw * np.expm1(e * l3[a_]), np.inf))
    # ---- (LA): v<=Elo-1, or v<=Elo if j>=2Ehi ; a0=j-v>=2
    vmaxL = np.where(j >= 2 * Ehi, Elo, Elo - 1)
    vmaxG = np.full(R + 2, Elo - 1)
    if mode == "full":
        for v0 in range(1, Elo + 1):
            v = np.full(R + 2, v0)
            use(v, j - v, (v <= vmaxL) & (j - v >= 2), 'L')
            use(v, j - v, (v <= vmaxG) & (j - v >= 2), 'G3')
    else:
        for f in (0.2, 0.4, 0.6, 0.8, 1.0):
            v = np.floor(f * np.minimum(vmaxL, j - 2)).astype(int)
            use(v, j - v, (v >= 1) & (j - v >= 2), 'L')
            v = np.floor(f * np.minimum(vmaxG, j - 2)).astype(int)
            use(v, j - v, (v >= 1) & (j - v >= 2), 'G3')
    # ---- (LB),(GB): j<=D1, v1<=floor(j/2), v2<=floor((D1-j)/2), a0=j-v1+v2>=2
    inb = j <= D1
    if mode == "full" and D1 <= FULLB:
        for v1_ in range(0, D1 // 2 + 1):
            for v2_ in range(0, D1 // 2 + 1):
                if v1_ + v2_ == 0: continue
                v1 = np.full(R + 2, v1_); v2 = np.full(R + 2, v2_)
                ok = inb & (v1 <= j // 2) & (v2 <= (D1 - j) // 2) & (j - v1 + v2 >= 2)
                use(v1 + v2, j - v1 + v2, ok, 'L')
                use(v1 + v2, j - v1 + v2, ok & (j >= 1), 'G3')
                if v1_ == 0: use(v2, j + v2, ok & (j >= 1), 'G2')
    else:
        for f2 in (0.0, 0.25, 0.5, 0.75, 1.0):
            v2 = np.floor(f2 * (np.maximum(D1 - j, 0) // 2)).astype(int)
            for f1 in (0.0, 0.5, 1.0):
                v1 = np.floor(f1 * (j // 2)).astype(int)
                ok = inb & (v1 + v2 >= 1) & (j - v1 + v2 >= 2)
                use(v1 + v2, j - v1 + v2, ok, 'L')
                use(v1 + v2, j - v1 + v2, ok & (j >= 1) & (v1 > 0), 'G3')
                use(v2, j + v2, ok & (j >= 1) & (v1 == 0), 'G2')
    # ---- (LA'),(GA'): 1<=j<=r, 1<=v<=D1, a0=j-v>=2
    if mode == "full" or D1 <= exact:
        vs = [np.full(R + 2, v0) for v0 in range(1, D1 + 1)]
    else:
        vs = [np.floor((i / 20.0) * np.minimum(D1, j - 2)).astype(int) for i in range(1, 21)]
    tailg = [math.expm1(e[R + 1] * l2[R + 1])]; taill = [0.0]
    for v in vs:
        ok = (v >= 1) & (v <= D1) & (j - v >= 2) & (j >= 1)
        use(v, j - v, ok, 'L'); use(v, j - v, ok, 'G2')
        if ok[R + 1]:
            a0 = R + 1 - v[R + 1]; pw = math.exp(v[R + 1] * la[a0])
            tailg.append(pw * math.expm1(e[R + 1] * l2[a0])); taill.append(1 - pw)
    G[0] = 0.0
    val = float(G[1:R + 1].sum() - L[0:R + 1].sum())
    return dict(R=R, val=val, sg=float(G[1:R + 1].sum()), sl=float(L[0:R + 1].sum()),
                tail_g=min(tailg), tail_l=max(taill), tail_ok=(min(tailg) <= max(taill)) and (R + 1 > D2))

if __name__ == "__main__":
    C = sys.argv[1]; q1 = float(sys.argv[2]); q2 = float(sys.argv[3]); D1 = int(sys.argv[4]); D2 = int(sys.argv[5])
    for m in ("sel", "full"):
        print(m, box_value(C, q1, q2, D1, D2, (D1 + 1) // 2, D2, m))
