#!/usr/bin/env python3
"""Compare the documented program values (logs of mycheckF.py in results/raw: worst box per q-interval, 'raw' = -(sum gain - sum loss) before pads)
with the independent evaluation indep.py ('sel' = same selection of options, 'full' = all admissible parameters).
Required: program_raw_margin <= my_sel_margin (program is the more pessimistic one), tiny difference; full margin >= sel margin."""
import re, sys, random, time
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from indep import box_value
LOGD = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', 'results', 'raw') + os.sep
pat = re.compile(r"ok \[([0-9.e-]+),([0-9.e-]+)\) R=(\d+) DT=(\d+) boxes=(\d+) cert=(\d+) worst rel=([0-9.]+) box=\((\d+), (\d+), (\d+), (\d+)\) abs=([0-9.]+) raw=([0-9.]+)")
random.seed(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
which = sys.argv[1].split(',')
bad = 0
for name in which:
    C = '5' if name.startswith('F5_') else '4.875'
    rows = []
    for line in open(LOGD + name + '.log'):
        m = pat.match(line)
        if m:
            g = m.groups()
            rows.append((float(g[0]), float(g[1]), int(g[2]), int(g[3]), tuple(int(x) for x in g[7:11]), float(g[11]), float(g[12]), float(g[6])))
    pick = {0, len(rows) - 1, min(range(len(rows)), key=lambda i: rows[i][5]), min(range(len(rows)), key=lambda i: rows[i][7]),
            random.randrange(len(rows))}
    if name.endswith('_c'):
        seen = set()
        for i, r in enumerate(rows):          # first interval of each small r0
            if r[2] <= 17 and r[2] not in seen: seen.add(r[2]); pick.add(i)
    for i in sorted(pick):
        q1, q2, R, DT, (D1, D2, Elo, Ehi), ab, raw, rel = rows[i]
        t = time.time()
        s = box_value(C, q1, q2, D1, D2, Elo, Ehi, "sel")
        f = box_value(C, q1, q2, D1, D2, Elo, Ehi, "full")
        assert s['R'] == R
        d = (-s['val']) - raw                 # my margin minus program margin: must be >= -tiny
        ok = (d >= -1e-9 * (s['sg'] + s['sl'])) and (d <= 2e-8 * (s['sg'] + s['sl']) + 1e-8) and (-f['val'] >= -s['val'] - 1e-9) and s['tail_ok']
        bad += (not ok)
        print("%s C=%s q=[%.8g,%.8g) R=%d box=(%d,%d,%d,%d) prog_raw=%.9f mine_sel=%.9f diff=%.2e mine_full=%.6f tail g=%.3e l=%.4f %s (%.0fs)" % (
            name, C, q1, q2, R, D1, D2, Elo, Ehi, raw, -s['val'], d, -f['val'], s['tail_g'], s['tail_l'], "OK" if ok else "MISMATCH", time.time() - t), flush=True)
print("SUMMARY", which, "mismatches:", bad)
