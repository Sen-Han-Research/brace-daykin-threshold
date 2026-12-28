#!/usr/bin/env python3
"""How much of the range of Theorem 1.6 (general t, p <= 1/2, mu(K_0) >= mu(K_1)) is implied by the "shortcut":

    non-trivial r-wise t-intersecting  =>  a-wise (N-a)-intersecting for 2 <= a <= r   (N = t + r),
    K_1(a, N-a) = K_1(r, t),  and  AK (a = 2) / [KS] (a >= 3, p <= 1/2)  bound the measure by
    sup_d mu_p(K_d(a, N-a)),   K_d(a, s) = { F : |F cap [s + a d]| >= s + (a-1) d }.

The shortcut gives mu_p <= mu_p(K_1) at (N, p) iff for some a in [2, r] every K_d(a, N-a), d != 1, has measure
<= mu_p(K_1).  NUMERICAL (floating point, log domain) -- not a proof.

What is computed, for given r and p (p a decimal, treated as an exact rational where exactness matters):
  * admissible N:  max(r+1, ceil(1/p + 1)) <= N <= floor((p^(1-r) - p)/q)   [exact rational arithmetic];
  * d = 0:  p^(N-a) <= mu_p(K_1)  iff  p^(a-1) (N q + p) >= 1               [exact rational arithmetic];
  * d >= 2: all integers 2 <= d <= DMULT*N (DMULT = 3) [floating point; log mu via lgamma and the tail sum of the
    binomial distribution, summed downwards from j = d until the terms are below 1e-18 of the sum];
    a family counts as "not larger" if log mu(K_d) - log mu(K_1) <= TOL (TOL = 1e-9); the smallest |difference|
    met is reported, so that one can see that no decision is close to the tolerance;
  * a = 2 is decided by the theorem of Ahlswede-Khachatrian/Filmus (K_1(2,N-2) is the largest Frankl family iff
    1/(N-1) <= p <= 2/(N+1)); for N <= NFULL this is cross-checked by the same floating point evaluation.
  * N: every admissible integer N <= NFULL (= 400); beyond NFULL a geometric sample (ratio 1.03), and between two
    consecutive evaluated points with different status (= set of a that work) the change points are located by
    bisection.  The covered ranges and the covered fraction beyond NFULL therefore assume that between two
    consecutive sample points each a works on an interval of N (as it does for all N <= NFULL).
  * a cross-check in exact integer arithmetic for N <= NEXACT (= 22), all 2 <= a <= r, d <= 3N.

Usage:  python3 src/ks_shortcut_t.py R [R ...]      (appends to results/raw/ks_shortcut_t.log; use --new to truncate)
"""
import sys, os, math
from fractions import Fraction as Fr
import numpy as np
from scipy.special import gammaln

DMULT, NFULL, NEXACT, TOL, RATIO = 3, 400, 22, 1e-9, 1.03
PS = ["0.25", "0.3", "0.35", "0.385", "0.45", "0.5"]
LOG = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "raw", "ks_shortcut_t.log")
out_lines = []
def out(s=""):
    print(s, flush=True); out_lines.append(s)

def k0_ok(a, N, P):
    """exact: mu(K_0(a,N-a)) = p^(N-a) <= mu(K_1) = p^(N-1)(Nq+p)"""
    return P ** (a - 1) * (N * (1 - P) + P) >= 1

def logdiff(a, N, p, dmax=None):
    """array over d = 2..dmax of log mu_p(K_d(a,N-a)) - log mu_p(K_1(r,t)); floating point"""
    q = 1.0 - p
    if dmax is None: dmax = DMULT * N
    d = np.arange(2, dmax + 1, dtype=np.float64)
    M = (N - a) + a * d
    lt = gammaln(M + 1) - gammaln(d + 1) - gammaln(M - d + 1) + d * math.log(q) + (M - d - (N - 1)) * math.log(p)
    # sum_{j<=d} C(M,j) q^j p^(M-j) = top term * (1 + r_d + r_d r_{d-1} + ...),  r_j = j p / ((M-j+1) q)
    corr = np.ones_like(d); prod = np.ones_like(d); j = d.copy()
    for _ in range(100000):
        rj = np.where(j > 0, j * p / ((M - j + 1) * q), 0.0)
        prod = prod * rj; corr += prod; j -= 1
        if prod.max() < 1e-18: break
    else:
        raise RuntimeError("tail sum did not converge")
    return lt + np.log(corr) - math.log(N * q + p)

stats = {"minabs": math.inf, "argmax_over_N": 0.0, "evals": 0}
def dge2_ok(a, N, p):
    """floating point: all K_d(a,N-a), 2 <= d <= DMULT*N, have measure <= mu(K_1) (up to TOL)"""
    q = 1.0 - p
    # quick test with d = 2..50 first
    x = logdiff(a, N, p, min(50, DMULT * N))
    if x.max() > TOL:
        stats["minabs"] = min(stats["minabs"], abs(x.max())); return False
    x = logdiff(a, N, p)
    stats["evals"] += 1
    m = x.max(); stats["minabs"] = min(stats["minabs"], abs(m))
    stats["argmax_over_N"] = max(stats["argmax_over_N"], (2 + int(x.argmax())) / N)
    return m <= TOL

def which_a(r, N, p, P):
    """list of a in [2,r] for which the shortcut gives mu(K_1) at (N,p)"""
    res = []
    if Fr(1, N - 1) <= P <= Fr(2, N + 1): res.append(2)
    for a in range(3, r + 1):
        if k0_ok(a, N, P) and dge2_ok(a, N, p): res.append(a)
    return res

def exact_ok(a, N, P, dmax):
    """exact integer arithmetic: K_d(a,N-a) <= K_1 for all d != 1, d <= dmax"""
    u, v = P.numerator, P.denominator; w = v - u
    k1 = Fr(u, v) ** (N - 1) * (N * Fr(w, v) + Fr(u, v))
    for d in [0] + list(range(2, dmax + 1)):
        M = N - a + a * d
        s = sum(math.comb(M, j) * w ** j * u ** (M - j) for j in range(d + 1))
        if Fr(s, v ** M) > k1: return False
    return True

def ranges(L):
    L = sorted(L); res = []
    for x in L:
        if res and x == res[-1][1] + 1: res[-1][1] = x
        else: res.append([x, x])
    return ", ".join(f"{a}" if a == b else f"{a}-{b}" for a, b in res) if res else "none"

def run(r, ps):
    P = Fr(ps); p = float(P); q = 1 - p
    if P > Fr(1, 2): return None
    if r == 5 and P > Fr(385, 1000):
        out(f"r={r} p={ps}: not in the range of Theorem 1.6(c) for t>=2; skipped"); return None
    Nmin = max(r + 1, math.ceil(1 / P + 1)); Nmax = math.floor((P ** (1 - r) - P) / (1 - P))
    if Nmax < Nmin:
        out(f"r={r} p={ps}: no admissible N"); return None
    for k in stats: stats[k] = math.inf if k == "minabs" else 0
    # exact cross-check for small N
    mism = 0; nex = 0
    for N in range(Nmin, min(Nmax, NEXACT) + 1):
        for a in range(2, r + 1):
            if a == 2:
                fl = Fr(1, N - 1) <= P <= Fr(2, N + 1)
                if P == Fr(1, 2): continue       # sup over d is the limit 1/2 > mu(K_1); not attained for bounded d
            else:
                fl = k0_ok(a, N, P) and dge2_ok(a, N, p)
            nex += 1; mism += (fl != exact_ok(a, N, P, 3 * N))
    # a = 2: floating cross-check of the AK criterion for N <= NFULL (p < 1/2 only)
    mism2 = 0
    if P < Fr(1, 2):
        for N in range(Nmin, min(Nmax, NFULL) + 1):
            fl = k0_ok(2, N, P) and bool(logdiff(2, N, p).max() <= TOL)
            mism2 += (fl != (Fr(1, N - 1) <= P <= Fr(2, N + 1)))
    status = {}
    def st(N):
        if N not in status: status[N] = tuple(which_a(r, N, p, P))
        return status[N]
    full_hi = min(Nmax, NFULL)
    for N in range(Nmin, full_hi + 1): st(N)
    sample = []
    if Nmax > NFULL:
        x = float(NFULL)
        while True:
            x *= RATIO; N = int(round(x))
            if N >= Nmax: break
            if N > NFULL and (not sample or N > sample[-1]): sample.append(N)
        sample.append(Nmax)
        for N in sample: st(N)
        # locate the change points of the status (= set of working a) between consecutive evaluated points
        pts = [full_hi] + sample
        def refine(lo, hi):
            while st(lo) != st(hi) and hi - lo > 1:
                l, h = lo, hi
                while h - l > 1:
                    mid = (l + h) // 2
                    if st(mid) == st(lo): l = mid
                    else: h = mid
                lo = h                      # first point whose status differs from st(lo); continue from there
        for lo, hi in zip(pts, pts[1:]): refine(lo, hi)
    ev = sorted(status)
    # covered ranges: consecutive evaluated points with the same non-empty status are joined
    cov_ranges = []; covered = 0
    i = 0
    while i < len(ev):
        if status[ev[i]]:
            j = i
            while j + 1 < len(ev) and status[ev[j + 1]] and (ev[j + 1] == ev[j] + 1 or status[ev[j + 1]] == status[ev[j]]): j += 1
            if cov_ranges and cov_ranges[-1][1] + 1 == ev[i]: cov_ranges[-1] = (cov_ranges[-1][0], ev[j])
            else: cov_ranges.append((ev[i], ev[j]))
            covered += ev[j] - ev[i] + 1; i = j + 1
        else: i += 1
    total = Nmax - Nmin + 1
    cov_noties = sum(b - a + 1 for a, b in cov_ranges) - sum(1 for N in ev if status[N] == (r,))
    by_a = {}
    for N in ev:
        for a in status[N]: by_a.setdefault(a, []).append(N)
    out(f"r={r} p={ps}: admissible N in [{Nmin},{Nmax}] ({total} values); all N<={full_hi} evaluated"
        + (f", then {len(sample)} sample points (ratio {RATIO}) and bisection" if sample else ""))
    out(f"   covered N: " + (", ".join(f"{a}" if a == b else f"{a}-{b}" for a, b in cov_ranges) or "none"))
    out(f"   covered: {covered} of {total} = {100 * covered / total:.1f}%   (with a<=r-1 only: {cov_noties} = "
        f"{100 * cov_noties / total:.1f}%);  first uncovered N: {next((N for N in ev if not status[N]), None)}; "
        f"N={Nmax} covered: {bool(status[Nmax])}")
    out("   evaluated N at which a works:  " + ";  ".join(
        f"a={a}: [{min(v)},{max(v)}]" + ("" if len(v) > 1 else "") for a, v in sorted(by_a.items())))
    # Proposition 1.14: (A) 2/p-1 < N < (1+p+p^2)/p^2;  (B_b), 2<=b<=r-1: 2 p^(1-b)/q - 2 <= N < (p^(-b)-p)/q
    A = math.floor(Fr(2) / P - 1) + 1; B = math.ceil((1 + P + P * P) / (P * P)) - 1
    prov = set(range(max(A, Nmin), min(B, Nmax) + 1)); desc = ["(A) " + ranges(prov)]
    provint = []
    for b in range(2, r):
        lo = max(math.ceil(2 * P ** (1 - b) / (1 - P) - 2), Nmin); hi = min(math.ceil((P ** (-b) - P) / (1 - P)) - 1, Nmax)
        if lo <= hi: provint.append((lo, hi)); desc.append(f"(B_{b}) {lo}-{hi}")
    inprov = lambda N: N in prov or any(lo <= N <= hi for lo, hi in provint)
    nprov = len(prov | {N for lo, hi in provint if hi <= 10**5 for N in range(lo, hi + 1)}) if Nmax <= 10**5 else None
    if nprov is None:      # union of intervals, large range
        iv = sorted(([min(prov), max(prov)] if prov else []) and [(min(prov), max(prov))] + provint or provint); nprov = 0; cur = None
        for lo, hi in iv:
            if cur is None or lo > cur[1] + 1:
                if cur: nprov += cur[1] - cur[0] + 1
                cur = [lo, hi]
            else: cur[1] = max(cur[1], hi)
        if cur: nprov += cur[1] - cur[0] + 1
    viol = [N for N in ev if status[N] and inprov(N)]
    out(f"   provably uncovered (Proposition 1.14): " + "; ".join(desc)
        + f";  in total {nprov} of {total} = {100 * nprov / total:.1f}%;  contradictions with the computation: {len(viol)}")
    out(f"   checks: exact vs float for N<={NEXACT}: {mism} mismatches in {nex} cases; a=2 AK criterion vs float, "
        f"N<={full_hi}: {mism2} mismatches; smallest |log mu(K_d)-log mu(K_1)| at a decision: {stats['minabs']:.3g}; "
        f"largest (maximising d)/N in a full scan: {stats['argmax_over_N']:.3f} (scan bound {DMULT}); full scans: {stats['evals']}")
    return covered, total

if __name__ == "__main__":
    args = [x for x in sys.argv[1:] if not x.startswith("--")]
    new = "--new" in sys.argv
    rs = [int(x) for x in args] or [5, 6, 7, 8, 9, 10]
    if new:
        out(__doc__.split("Usage")[0].strip()); out()
    tab = {}
    for r in rs:
        for ps in PS:
            res = run(r, ps)
            if res: tab[(r, ps)] = res
    out()
    out("SUMMARY (covered share of the admissible N, per cent; '-' = not in the range of Theorem 1.6)")
    out("  r   " + "  ".join(f"p={ps:>5}" for ps in PS))
    for r in rs:
        out(f"  {r:<3} " + "  ".join(f"{100 * tab[(r, ps)][0] / tab[(r, ps)][1]:7.1f}" if (r, ps) in tab else "      -" for ps in PS))
    out()
    open(LOG, "w" if new else "a").write("\n".join(out_lines) + "\n")
