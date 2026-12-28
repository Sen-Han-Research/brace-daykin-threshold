# Exact analysis of enumerated profiles (own enumerator enum.cpp).
import glob,re
from fractions import Fraction as Q
from math import comb,ceil
def load(f):
    L=open(f).read().split('\n')
    if L[0].startswith('TIMEOUT'): return None
    r,t,n=map(int,re.findall(r'\d+',L[0])[:3])
    return r,t,n,[tuple(map(int,l.split()[1:])) for l in L if l.startswith('P')]
def mu(prof,n,p): q=1-p; return sum(c*p**k*q**(n-k) for k,c in enumerate(prof))
def K(r,t,d,p):
    m=t+r*d; q=1-p; return sum(comb(m,i)*q**i*p**(m-i) for i in range(d+1))
def Kprof(r,t,d,n):
    m=t+r*d; pr=[0]*(n+1)
    for i in range(d+1):
        for j in range(n-m+1): pr[m-i+j]+=comb(m,i)*comb(n-m,j)
    return tuple(pr)
def H(r,t,n,p):
    N=t+r; y=n-N+2; q=1-p; return p**(N-2)*(1-q**y)+(N-2)*p**(N-3)*q*p**y
data={}
for f in sorted(glob.glob('out/e_*.txt')):
    d=load(f)
    if d: data.setdefault(d[:3],set()).update(d[3])
print("triples:",len(data))
# ---------- Theorem F
bad=0; tests=0; obs_fail=0; eqcases=0
for (r,t,n),profs in sorted(data.items()):
    N=t+r
    if n<N: continue
    grid=[Q(1,N-1)*Q(a,12) for a in range(1,13)]+[Q(1,100),Q(1,1000)]
    for p in grid:
        vals=[(mu(pr,n,p),pr) for pr in profs]; M,arg=max(vals); tests+=1
        ub=p**(N-2); lb=ub*(1-(1-p)**(n-N+2))
        if M>ub or not (lb<M): bad+=1; print("F VIOLATION",r,t,n,p,float(M),float(ub))
        if p<Q(1,N-1) and M==ub: bad+=1; print("F attain violation",r,t,n,p)
        if p==Q(1,N-1):
            eq=[pr for v,pr in vals if v==ub]; eqcases+=1
            if M!=ub: bad+=1; print("F(d) fails",r,t,n)
            if N>=4 and eq!=[Kprof(r,t,1,n)]: bad+=1; print("F(d) uniqueness (profile) fails",r,t,n,eq)
            if N==3: print("  N=3 (r,t,n)=",(r,t,n),"number of optimal profiles at p=1/2:",len(eq))
        if M!=max(H(r,t,n,p),K(r,t,1,p)): obs_fail+=1
print(f"Theorem F: {tests} (triple,p) tests, violations {bad}; endpoint cases {eqcases}; 'M=max(H,K1)' observation fails in {obs_fail}")
# ---------- p>=1/2: where does K1 fail, versus (N1),(N2),theta
print("--- p>=1/2: brute max vs K1 (exact).  columns: r t n p | max>K1? | N1 N2 theta | maxK_d(d>=1,t+rd<=n)")
rows=0; exc=0
for (r,t,n),profs in sorted(data.items()):
    N=t+r
    if n<N: continue
    for p in [Q(a,20) for a in range(10,20)]+[Q(2,3)]:
        q=1-p
        if r*q<=1: continue
        M=max(mu(pr,n,p) for pr in profs); k1=K(r,t,1,p)
        vs=ceil(1/q)-1; N1 = (1+(N-1)*q)>=p**(-vs) if vs<=r-1 else False
        N2 = all(k1>=K(r,t,d,p) for d in range(2,60)); th=N*q*p**(r-1)
        rows+=1
        if M>k1:
            kd=max(K(r,t,d,p) for d in range(1,(n-t)//r+1))
            tag = "explained by K_d" if kd==M else "OTHER FAMILY"
            if N1 and N2 and th<=Q(6,5): exc+=1; tag+="  <<< K1 beaten although (N1),(N2),theta<=6/5 hold"
            print(f"  r={r} t={t} n={n} p={p}: max={float(M):.6f} > K1={float(k1):.6f}; N1={N1} N2={N2} theta={float(th):.3f}; {tag}")
print(f"rows {rows}; cases with K1 beaten while (N1),(N2),theta<=6/5 all hold: {exc}")
