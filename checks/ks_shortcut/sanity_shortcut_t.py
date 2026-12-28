# How much of the range of Theorem 1.6 (general t, p<=1/2, K_0>=K_1)
# is already implied by the "shortcut"  non-trivial r-wise t-int.  =>  a-wise (N-a)-intersecting  + AK (a=2) / [KS] (3<=a<=r-1).
# Floating point (log domain), N sampled on a linear grid; NOT a proof.  Output: sanity_shortcut_t.log
import numpy as np
from scipy.special import gammaln, logsumexp
def logK(a, s, d, p, T=90):
    """log mu_p(K_d(a,s)) = log P(Bin(s+a d, q) <= d); top T terms (for a>=3, p<=1/2 consecutive terms shrink by >=2)"""
    d = np.atleast_1d(d).astype(float); m = s + a*d; q = 1 - p
    i = d[:, None] - np.arange(T)[None, :]
    ok = i >= 0; ii = np.where(ok, i, 0)
    lt = gammaln(m[:, None]+1) - gammaln(ii+1) - gammaln(m[:, None]-ii+1) + ii*np.log(q) + (m[:, None]-ii)*np.log(p)
    return logsumexp(np.where(ok, lt, -np.inf), axis=1)
dg = np.unique(np.concatenate([np.arange(0, 300), np.round(np.geomspace(300, 20000, 120)).astype(int)]))
L = []
for r in (5, 6, 7, 8, 10):
    for p in (0.25, 0.3, 0.35, 0.385, 0.4, 0.45, 0.5):
        if r == 5 and p > 0.385: continue
        q = 1 - p
        Nmax = int(np.floor((p**(1-r) - p)/q + 1e-9)); Nmin = max(r+1, int(np.ceil(1/p + 1 - 1e-9)))
        Ns = np.unique(np.round(np.linspace(Nmin, Nmax, min(150, Nmax-Nmin+1))).astype(int))
        worst = -np.inf; cov = 0; covAK = 0; unc = []
        for N in Ns:
            t = N - r; lk1 = logK(r, t, 1, p)[0]
            worst = max(worst, logK(r, t, dg[2:], p).max() - lk1)
            ak = p <= 2/(N+1) + 1e-12                     # a=2: K_1(2,N-2) is the AK maximum iff p<=2/(N+1)
            ok3 = any(logK(a, N-a, dg, p).max() <= lk1 + 1e-9 for a in range(3, r))
            covAK += ak
            if ak or ok3: cov += 1
            else: unc.append(int(N))
        L.append(f"r={r} p={p}: N in [{Nmin},{Nmax}], {len(Ns)} sampled; max_(d>=2) K_d(r,t)/K_1 = {np.exp(worst):.4f}; "
                 f"K_1-bound implied by AK (a=2): {covAK}, by AK or KS-shortcut (3<=a<=r-1): {cov} of {len(Ns)} "
                 f"({100*cov/len(Ns):.0f}%); first/last uncovered N: {unc[:4]} .. {unc[-2:]}")
print("\n".join(L)); open(__file__.replace('.py', '.log'), 'w').write("\n".join(L) + "\n")
