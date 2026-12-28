from env import exact_envelope
from predict import candidates
from sympy import N
F=[(1,9)+tuple(map(int,l.split())) for l in open("results/raw/enum_9_5.log").read().splitlines()[1:]]
C=candidates(9,5); assert len(F)==79
for f,lo in exact_envelope(F): print("(3,6)",f[2:],C.get(f,"NOT IN H"),"" if lo is None else f"p<{N(1/(1+lo),12)}")
