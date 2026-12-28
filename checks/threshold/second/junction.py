#!/usr/bin/env python3
"""(1) non-worst boxes: program value via check_interval with edges() monkeypatched to one D-box, vs indep.py.
(2) junction sanity at q=fl(0.0003), r=16667: float value of q*(sum gain+ - sum loss-), all (A') parameters, D=E near the Regime II worst box."""
import sys, random
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', 'src'))
sys.argv = [sys.argv[0]]
import mycheckF as M
from indep import box_value
random.seed(7); bad = 0
cases = [('5', 0.49751243781094534, 0.5, 1, 1), ('5', 0.49751243781094534, 0.5, 2, 2), ('5', 0.49751243781094534, 0.5, 7, 7),
         ('5', 0.33216428953513720, 0.33382511098281287, 2, 2), ('5', 0.33216428953513720, 0.33382511098281287, 11, 11),
         ('5', 0.099, 0.1, 5, 5), ('5', 0.099, 0.1, 17, 17), ('5', 0.0099, 0.01, 41, 42), ('5', 0.0099, 0.01, 150, 154), ('5', 0.0099, 0.01, 300, 309),
         ('5', 0.00099, 0.001, 40, 40), ('5', 0.00099, 0.001, 1000, 1030), ('5', 0.00099, 0.001, 3000, 3090),
         ('5', 0.0003, 0.000303, 3550, 3656), ('5', 0.0003, 0.000303, 9000, 9270), ('4.875', 0.3238601822967589, 0.32547948320824266, 3, 3),
         ('4.875', 0.485, 0.4875, 2, 2), ('4.875', 0.00055, 0.000555, 2000, 2060)]
for (C, q1, q2, D1, D2) in cases:
    old = M.edges
    M.edges = lambda maxv, exact, rb, D1=D1, D2=D2: [(D1, D2)] if D2 <= maxv else []
    res = M.check_interval(C, q1, q2, 1.03, 40, False, None, True, True)
    M.edges = old
    if res.get('nb', 0) == 0 and res['ok']:
        print("C=%s q=[%g,%g) box D=[%d,%d]: D>=D_T=%d (Lemma TW), skipped" % (C, q1, q2, D1, D2, res['DT'])); continue
    Elo = (D1 + 1) // 2
    s = box_value(C, q1, q2, D1, D2, Elo, D2, "sel"); f = box_value(C, q1, q2, D1, D2, Elo, D2, "full")
    if not res['ok']:
        print("C=%s q=[%g,%g) box D=[%d,%d]: program FAIL tot=%s ; mine sel val=%.6f full val=%.6f" % (C, q1, q2, D1, D2, res.get('tot'), s['val'], f['val'])); continue
    raw = res['worst'][3]; d = -s['val'] - raw
    ok = -1e-9 * (s['sg'] + s['sl']) <= d <= 2e-8 * (s['sg'] + s['sl']) + 1e-8 and -f['val'] >= -s['val'] - 1e-9
    bad += not ok
    print("C=%s q=[%g,%g) R=%d box=(%d,%d,%d,%d) prog_raw=%.9f mine_sel=%.9f diff=%.2e mine_full=%.6f %s" % (C, q1, q2, res['R'], D1, D2, Elo, D2, raw, -s['val'], d, -f['val'], "OK" if ok else "MISMATCH"))
print("mismatches:", bad)
q = float("0.0003")
for D in (3000, 3595, 3613, 3631, 4500, 6000):
    f = box_value('5', q, q, D, D, D, D, "full", R=16667)
    print("junction q=fl(0.0003) r=16667 D=E=%d (qD=%.4f): q*(sum gain+ - sum loss-) = %.5f  tail_ok=%s" % (D, q * D, q * f['val'], f['tail_ok']))
