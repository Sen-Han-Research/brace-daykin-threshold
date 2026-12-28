#!/usr/bin/env python3
"""Runs the independent certificate checker checks/cert/indep_check.py (imported as a module) on the
certificates results/cert/r{4,5,6}.jsonl and appends one line per r to results/raw/indep_check.log.
Usage: python3 src/run_indep_check.py R [R ...]"""
import sys, os, time, importlib.util
from fractions import Fraction as Fr
here = os.path.dirname(os.path.abspath(__file__)); root = os.path.join(here, "..")
spec = importlib.util.spec_from_file_location("indep_check", os.path.join(root, "checks", "cert", "indep_check.py"))
ic = importlib.util.module_from_spec(spec); spec.loader.exec_module(ic)
N0 = {4: 9, 5: 8, 6: 7}
for r in map(int, sys.argv[1:]):
    N = N0[r]; t0 = time.time(); h, O = ic.load(os.path.join(root, "results", "cert", f"r{r}.jsonl"))
    try:
        if h != {'r': r, 'N': N}: raise ic.Bad('header')
        ic.cover(r, [(Fr(*o['p1']), Fr(*o['p2'])) for o in O]); ctx = ic.Ctx(r, N); ms = []
        for j, o in enumerate(O):
            try: ms.append(ic.one(ctx, o))
            except ic.Bad as e: raise ic.Bad(f'interval {j}: {e}')
        line = (f"r={r} N0={N} ACCEPT intervals {len(O)} leaves {sum(map(len, ms))} min rel margin "
                f"{float(min(map(min, ms))):.4g} at interval {min(range(len(ms)), key=lambda j: min(ms[j]))} {time.time() - t0:.0f}s")
    except ic.Bad as e:
        line = f"r={r} REJECT {e}"
    print(line, flush=True)
    open(os.path.join(root, "results", "raw", "indep_check.log"), "a").write(line + "\n")
