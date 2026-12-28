#!/usr/bin/env python3
"""Table 3 (fixed small n) by direct exhaustive enumeration, with logs.

For each row (r,s): n = r+s, d = s-1; src/enum7.cpp enumerates all shifted complexes of missing sets on [n]
(equivalently: all shifted, upward closed, non-trivial r-wise intersecting families on [n]; every member of such a
family misses at most s elements, because a missing set with s+1 elements and r-1 singletons would cover [n]) and prints the Pareto-maximal profiles
(f_2,...,f_s), f_k = number of members missing exactly k elements.  Then
    p^{-n} M_r(n,p) = 1 + n x + x^2 * max over the frontier of sum_k f_k x^{k-2},   x = q/p,
and the upper envelope with its exact switch points is computed with sympy (src/env.py).

Usage:  python3 src/table3.py            rows (3,3),(3,4),(4,4),(5,4),(6,4),(3,5),(4,5),(5,5),(6,5) -> results/raw/table3_enum.log
        python3 src/table3.py 3,6        row (3,6) (about two minutes)                               -> results/raw/table3_enum_36.log
"""
import sys, os, subprocess, tempfile, time
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
from env import exact_envelope
from sympy import N as NN
rows = [(3, 3), (3, 4), (4, 4), (5, 4), (6, 4), (3, 5), (4, 5), (5, 5), (6, 5)]
log = "table3_enum.log"
if len(sys.argv) > 1:
    rows = [tuple(map(int, a.split(","))) for a in sys.argv[1:]]; log = "table3_enum_" + "_".join(f"{r}{s}" for r, s in rows) + ".log"
tmp = tempfile.mkdtemp(); exe = os.path.join(tmp, "enum7")
subprocess.check_call(["g++", "-O2", "-o", exe, os.path.join(here, "enum7.cpp")])
L = []
def out(s=""):
    print(s, flush=True); L.append(s)
def poly(v):
    t = []
    for i, c in enumerate(v):
        if c: t.append(str(c) if i == 0 else (f"{c}x" if i == 1 else f"{c}x^{i}"))
    return "+".join(t) if t else "0"
for r, s in rows:
    n, d = r + s, s - 1; t0 = time.time()
    res = subprocess.run([exe, str(n), str(d), "280"], capture_output=True, text=True).stdout.splitlines()
    out(f"(r,s)=({r},{s}): enum7 {n} {d}: {res[0]}   [{time.time() - t0:.1f}s]")
    if res[0].startswith("TIMEOUT"): continue
    P = [tuple(map(int, l.split())) for l in res[1:] if l.strip()]
    out("   Pareto-maximal profiles (f_2..f_%d): " % s + (" ".join(str(v) for v in P) if len(P) <= 20 else f"{len(P)} profiles (not listed)"))
    seq = exact_envelope([(1, n) + v for v in P])          # from small x (large p) to large x (small p)
    pieces = [poly(f[2:]) for f, lo in seq][::-1]
    sw = [NN(1 / (1 + lo), 12) for f, lo in seq if lo is not None][::-1]
    out("   (P-1-nx)/x^2 from small to large p:  " + ";  ".join(pieces))
    out("   switches in p:  " + (", ".join(str(z) for z in sw) or "none") + "   exact x: " + (", ".join(str(lo) for f, lo in seq if lo is not None) or "-"))
open(os.path.join(here, "..", "results", "raw", log), "w").write("\n".join(L) + "\n")
