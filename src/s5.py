import sys
sys.path.insert(0, "src")
from pilot_check import complexes, pareto
from env import exact_envelope
from predict import candidates, mul
from sympy import N
def show(name, n, d, F):
    C = candidates(n, d)
    print(name, "frontier", [f[2:] for f in F] if len(F) < 30 else len(F))
    ok = True
    for f, lo in exact_envelope(F):
        ok &= f in C
        print("   ", f[2:], C.get(f, "NOT IN H"), "" if lo is None else f"x>{N(lo,10)} p<{N(1/(1+lo),10)}")
    print("   H", ok, flush=True)
    return ok
if __name__ == "__main__":
    c, S = complexes(8, 4, True); P = pareto(S)
    print("count", c); show("(3,5)", 8, 4, [(1, 8) + v for v in P])
    T9 = [(15,20,15,6),(21,35,0,0),(26,34,21,5),(27,16,9,2),(29,21,0,0),(30,10,5,1),(31,1,0,0),(36,0,0,0)]
    show("(4,5)", 9, 4, [(1, 9) + v for v in T9])
    for r, n, bd3 in ((5, 10, (1, 9, 3+18, 1+18, 6)), (6, 11, (1, 10, 3+21, 1+21, 7))):
        show(f"({r},5)", n, 4, [(1, n) + v for v in T9] + [tuple(mul(bd3, (1, 1)))])
