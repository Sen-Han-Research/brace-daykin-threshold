import sys
from ortools.sat.python import cp_model
from pilot_check import parts
def run(n, d, S, T, drop=None):
    F = [f for f in range(1 << n) if 2 <= f.bit_count() <= d + 1]; m = cp_model.CpModel()
    v = {f: m.NewBoolVar(str(f)) for f in F}
    for f in F:
        if f.bit_count() > 2:
            for i in range(n):
                if f >> i & 1: m.AddImplication(v[f], v[f ^ 1 << i])
    for p in parts(n - d - 1, list(range(n))):
        b = [f for f in p if f.bit_count() > 1]
        if all(f in v for f in b): m.AddBoolOr([v[f].Not() for f in b])
    size = [sum(v[f] for f in F if f.bit_count() == t) for t in range(2, d + 2)]
    for s in S:
        if s == drop: continue
        z = [m.NewBoolVar("") for _ in s]
        for t, b in enumerate(z): m.Add(size[t] >= s[t] + 1).OnlyEnforceIf(b)
        m.AddBoolOr(z)
    s = cp_model.CpSolver(); s.parameters.num_workers = 1; s.parameters.max_time_in_seconds = T; s.parameters.random_seed = 1
    r = s.Solve(m)
    got = tuple(sum(s.Value(v[f]) for f in F if f.bit_count() == t) for t in range(2, d + 2)) if r in (cp_model.OPTIMAL, cp_model.FEASIBLE) else None
    print(f"n={n} d={d} drop={drop} {s.StatusName(r)} witness={got} {s.WallTime():.1f}s", flush=True)
S6 = [(9,4),(10,0)]
S7 = [(10,10,5),(15,13,4),(16,7,2),(16,10,0),(18,4,1),(21,0,0)]
S8 = [(18,16,5),(21,0,0)]
T = float(sys.argv[1])
run(6, 2, S6, T); run(6, 2, S6, T, (10,0))
run(7, 3, S7, T); run(7, 3, S7, T, (16,7,2))
run(8, 3, S8, T); run(8, 3, S8, T, (21,0,0))
