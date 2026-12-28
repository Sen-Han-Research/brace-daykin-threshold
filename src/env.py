from sympy import symbols, Poly, real_roots, Rational, N
x = symbols("x")
def pol(f): return Poly(sum(c * x**i for i, c in enumerate(f)), x)
def exact_envelope(F):
    F = [tuple(f) for f in set(F)]
    cur = max(F); lo = None; seq = []
    while True:
        best = None
        for g in F:
            if g == cur: continue
            D = pol(g) - pol(cur)
            for z in real_roots(D):
                if z <= 0 or (lo is not None and z <= lo): continue
                k = 1
                E = D
                while True:
                    E = E.diff(x)
                    s = E.eval(z)
                    if s != 0 and abs(N(s, 40)) > 1e-30: break
                    k += 1
                if k % 2 == 0 : continue
                if best is None or z < best[0] : best = (z, [g])
                elif z == best[0]: best[1].append(g)
                break
        seq.append((cur, lo))
        if best is None: return seq
        lo = best[0]
        eps = lo + Rational(1, 10**9)
        cur = max(best[1], key=lambda g: N(pol(g).eval(eps), 40))
