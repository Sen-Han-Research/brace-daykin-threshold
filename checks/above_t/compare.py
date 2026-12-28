# (conjectured sup evaluated in double precision; candidates HM_n, K_d exact)
# Compare brute-force maxima (logs/brute_r_t_n.log) with candidate families, in exact rational arithmetic for the candidates.
import glob, re, math
from fractions import Fraction as Q
from math import comb
def K(r,t,d,p):
    m=t+r*d; q=1-p
    return sum(comb(m,i)*q**i*p**(m-i) for i in range(d+1))
def HM(r,t,n,p):   # the Remark's family: {[N-2]<=F, F meets Y} u {Y<=F, |[N-2]-F|<=1}, Y=[N-1,n]
    N=t+r; y=n-(N-2); q=1-p
    if y<2: return Q(0)
    return p**(N-2)*(1-q**y)+(N-2)*p**(N-3)*q*p**y
def conj(r,t,p):
    q=1-p
    if p>=Q(r-1,r): return Q(1) if p>Q(r-1,r) else None
    v=math.ceil(1/q)-1
    best=float(p**(t+r-1-v))
    from scipy.stats import binom
    for d in range(1,300): best=max(best,float(binom.cdf(d,t+r*d,float(q))))   # double precision is enough for this comparison
    return best
viol=0; tot=0; unexplained=0
for f in sorted(glob.glob('logs/brute_*.log')):
    L=open(f).read().strip().split('\n')
    if len(L)<2: continue
    r,t,n=map(int,re.findall(r'\d+',L[0])[:3]); N=t+r
    print(L[0])
    for line in L[1:]:
        ps=line.split()[0][2:]; a,b=map(int,ps.split('/')); p=Q(a,b)
        mx=float(line.split('max=')[1].split()[0])
        cands={'HM':HM(r,t,n,p)}
        for d in range(1,(n-t)//r+1): cands[f'K{d}']=K(r,t,d,p)
        name=max(cands,key=lambda k:cands[k]); val=cands[name]
        c=conj(r,t,p); tot+=1
        flag=''
        if c is not None and mx>float(c)+1e-11: viol+=1; flag+=' **EXCEEDS CONJECTURED SUP**'
        if abs(mx-float(val))>1e-11: unexplained+=1; flag+=f' (brute max exceeds best of HM/K_d = {name} {float(val):.10f})'
        regime = 'p<1/(N-1)' if p<Q(1,N-1) else ('p=1/(N-1)' if p==Q(1,N-1) else '')
        bnd = f" p^(N-2)={float(p**(N-2)):.10f}" if p<=Q(1,N-1) else ''
        print(f"  p={ps:6s} brute={mx:.10f} best candidate={name}{bnd} conj_sup={'-' if c is None else f'{float(c):.10f}'} {regime}{flag}")
print(f"TOTAL lines {tot}; brute max > conjectured sup: {viol}; brute max not equal to max(HM_n, K_d with t+rd<=n): {unexplained}")
