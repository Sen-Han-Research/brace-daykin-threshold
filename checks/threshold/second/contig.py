#!/usr/bin/env python3
"""check that the q-intervals of the 'ok' lines of a list of logs (given from smallest q to largest) tile [qlo,qhi) without gaps,
that every interval is 'ok', and recompute R=floor(C/q2)+1 exactly; print min margins."""
import re, sys
from fractions import Fraction
C = sys.argv[1]; files = sys.argv[2:]
pat = re.compile(r"ok \[([0-9.e-]+),([0-9.e-]+)\) R=(\d+) DT=(\d+) boxes=(\d+) .*abs=([0-9.]+) raw")
iv = []; nb = 0; res = []
for f in files:
    for line in open(f):
        m = pat.match(line)
        if m:
            q1, q2 = float(m.group(1)), float(m.group(2)); R = int(m.group(3)); DT = int(m.group(4))
            assert repr(q1) == repr(float("%.17g" % q1))
            assert R == int(Fraction(C) / Fraction(q2)) + 1, (q1, q2, R)
            assert DT <= R + 1 and q1 < q2
            iv.append((q1, q2, R, float(m.group(6)))); nb += int(m.group(5))
        if line.startswith("RESULT"): res.append(line[:90])
        if line.startswith("FAIL"): print("FAIL LINE in", f)
iv.sort()
gaps = [(iv[i][1], iv[i + 1][0]) for i in range(len(iv) - 1) if iv[i][1] != iv[i + 1][0]]
print("C=%s: %d intervals, %d boxes, union [%r, %r), gaps/overlaps: %s, min R=%d max R=%d, min abs margin %.6f, max ratio q2/q1 %.6f" % (
    C, len(iv), nb, iv[0][0], iv[-1][1], gaps, min(x[2] for x in iv), max(x[2] for x in iv), min(x[3] for x in iv), max(x[1] / x[0] for x in iv)))
for r in res: print("  ", r)
