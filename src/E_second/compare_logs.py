#!/usr/bin/env python3
"""compare the logs of the first program (first argument) and of the second program (second argument) line by line (interval, N range, max value to 5 decimals, argmax, status)"""
import re, sys
def parse(fn, ref):
    d = {}
    for line in open(fn):
        m = re.search(r"\[(\S+),(\S+)\] N=(\d+)\.\.(\d+) .*max=(-?[\d.]+) at N=(\d+) class=(\([^)]*\))\s+(\S+)", line)
        if m:
            d[(m.group(1), m.group(2))] = (int(m.group(3)), int(m.group(4)), float(m.group(5)), int(m.group(6)), m.group(7), m.group(8) in ("OK",))
    return d
a = parse(sys.argv[1], False); b = parse(sys.argv[2], True)
common = sorted(set(a) & set(b), key=lambda k: eval(k[0]))
nd = 0; maxdiff = 0
for k in common:
    x, y = a[k], b[k]
    maxdiff = max(maxdiff, abs(x[2] - y[2]))
    if x[:2] != y[:2] or abs(x[2] - y[2]) > 2e-5 or x[3:] != y[3:]:
        nd += 1; print("DIFF", k, x, y)
oka = [k for k in common if a[k][5]]; okb = [k for k in common if b[k][5]]
print("%s vs %s: common intervals %d (first %d, second %d), differing %d, max |value diff| %.6f; OK: first %d second %d" % (
    sys.argv[1].split('/')[-1], sys.argv[2].split('/')[-1], len(common), len(a), len(b), nd, maxdiff, len(oka), len(okb)))
fails = [k for k in sorted(b, key=lambda k: eval(k[0])) if not b[k][5]]
print("  second program: first non-verified interval:", fails[0] if fails else None, "; largest OK value:", max((b[k][2], k) for k in b if b[k][5]))
