#!/usr/bin/env python3
"""Sanity check (float, NOT rigorous): for concrete (q,D,E,r) evaluate the true option bounds of
Lemma options (LB,GB,G0) + Corollary 1 (A') with exact alpha_a, and compare q*(sum gain+ - sum delta-)
with the box value certified by reg2D.py.  The true value must be <= the certified upper bound."""
import sys, numpy as np
def run(q, D, E, C):
    p = 1 - q; rho = q / p
    r = int(np.ceil(C / q)); N = r + 1
    A = np.arange(0, r + 2, dtype=float)
    # alpha_a: least root of x = p+q x^a ; fixed-point iteration from 0 is monotone increasing to least root; use bisection on [0,xm]
    al = np.ones(r + 2)
    a = A[2:]
    big = a * q > 1
    lo = np.zeros(a.size); hi = np.where(big, (1 / np.maximum(a * q, 1.0000001)) ** (1 / (a - 1)), 1.0)
    for _ in range(200):
        mid = (lo + hi) / 2
        f = p + q * mid ** a - mid
        lo = np.where(f > 0, mid, lo); hi = np.where(f > 0, hi, mid)
    al[2:] = np.where(big, hi, 1.0)
    ze = al ** A; ze[0] = 1; ze[1] = 1
    j = np.arange(1, r + 1)
    ej = np.where(j <= 2 * E, np.minimum(j, D), E).astype(float)
    gain = (1 + rho * ze[j]) ** ej - 1          # G0
    loss = np.zeros(r)
    for w in sorted(set([max(1, int(D * f / 40)) for f in range(1, 41)])):     # A'
        a0 = j - w; ok = a0 >= 2; a0c = np.clip(a0, 2, None)
        aw = al[a0c] ** w
        gain = np.where(ok, np.minimum(gain, aw * ((1 + rho * ze[a0c]) ** ej - 1)), gain)
        loss = np.where(ok, np.maximum(loss, 1 - aw), loss)
    for f1 in np.linspace(0, 1, 9):                                           # B
        for f2 in np.linspace(0, 1, 9):
            v1 = np.floor(f1 * (j // 2)).astype(int); v2 = np.floor(f2 * (np.clip(D - j, 0, None) // 2)).astype(int)
            a0 = j - v1 + v2; ok = (j <= D) & (a0 >= 2); a0c = np.clip(a0, 2, None)
            aw = al[a0c] ** (v1 + v2)
            gain = np.where(ok, np.minimum(gain, aw * ((1 + rho * ze[a0c] / al[a0c]) ** ej - 1)), gain)
            loss = np.where(ok, np.maximum(loss, 1 - aw), loss)
    tot = q * (gain.sum() - loss.sum())
    return r, tot, q * gain.sum(), q * loss.sum()
for (q, d, n, C) in [(1e-4, 1.082, 1.082, 4.8125), (1e-4, 1.03, 0.9, 4.8125), (1e-4, 1.05, 0.55, 4.8125), (1e-4, 2.0, 1.0, 4.8125), (1e-4, 0.5, 0.5, 4.8125), (1e-4, 3.0, 3.0, 4.8125),
                     (2e-5, 1.082, 1.082, 4.8125), (1e-4, 1.082, 1.082, 4.75), (1e-4, 1.03, 0.9, 4.75), (1e-4, 1.0, 1.0, 4.5)]:
    D = int(round(d / q)); E = int(round(n / q))
    print("q=%g D=%d E=%d C=%g: r=%d  q*(gain-loss)=%.5f  (gain %.4f loss %.4f)" % ((q, D, E, C) + run(q, D, E, C)), flush=True)
