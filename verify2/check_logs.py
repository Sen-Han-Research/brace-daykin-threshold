"""Parse the Regime I logs: every line ok, intervals tile [qlo,qhi) without gap (shared exact
doubles), r0 = floor(C/q2)+1 recomputed in rationals, D_T <= r0+1, one RESULT ... ALL VERIFIED."""
import sys, math
from fractions import Fraction as Fr
runs = {"5": [("R1_5_a3", 0.0003, 0.00055), ("R1_5_a2", 0.00055, 0.001), ("R1_5_a", 0.001, 0.005), ("R1_5_b", 0.005, 0.05), ("R1_5_c", 0.05, 0.5)],
        "4.875": [("R1_4875_a2", 0.00055, 0.001), ("R1_4875_a", 0.001, 0.005), ("R1_4875_b", 0.005, 0.05), ("R1_4875_c", 0.05, 0.4875)]}
for C, rs in runs.items():
    nint = nbox = 0; wa = wr = 1e9; rmin = 10**9; rmax = 0; prev = None
    for name, qlo, qhi in rs:
        iv = []; res = []
        for line in open("logs/%s.log" % name):
            w = line.split()
            if w[0] == "ok":
                q1, q2 = float(w[1]), float(w[2]); r0 = int(w[3][3:]); DT = int(w[4][3:])
                assert q1 < q2 and r0 == math.floor(Fr(C) / Fr(q2)) + 1 and 4 <= DT <= r0 + 1
                assert float(w[6][5:]) > 0
                iv.append((q1, q2)); nbox += int(w[5][6:]); wa = min(wa, float(w[6][5:])); wr = min(wr, float(w[8][5:]))
                rmin = min(rmin, r0); rmax = max(rmax, r0)
            elif w[0] == "RESULT": res.append(line)
            else: raise SystemExit("bad line in %s: %s" % (name, line))
        iv.sort()
        assert iv[0][0] == qlo and iv[-1][1] == qhi and all(iv[i][1] == iv[i + 1][0] for i in range(len(iv) - 1))
        assert len(res) == 1 and "ALL VERIFIED" in res[0]
        assert prev is None or prev == qlo
        prev = qhi; nint += len(iv)
    print("C=%s: tiles [%r,%r) ; q-intervals=%d ; boxes=%d ; r0 in [%d,%d] ; least margin=%.6f ; least margin/E1=%.6f : CONTIGUOUS, ALL VERIFIED" % (C, rs[0][1], prev, nint, nbox, rmin, rmax, wa, wr))
