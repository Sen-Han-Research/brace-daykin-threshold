import sys
from itertools import combinations
sys.setrecursionlimit(10000)
n=7; r=3; FULL=(1<<n)-1
sets=[s for s in range(1,1<<n) if bin(s).count("1")<=n-r]   # complements; members have >= r elements (N-1=r)
def preds(s):
    out=[]
    for i in range(n):
        if s>>i&1:
            if s^(1<<i): out.append(s^(1<<i))
            if i+1<n and not s>>(i+1)&1: out.append(s^(1<<i)^(1<<(i+1)))
    return out
# order: by size, then by "height" descending in domination (larger elements first)
sets.sort(key=lambda s:(bin(s).count("1"),-sum(i for i in range(n) if s>>i&1)))
P=[preds(s) for s in sets]
res=set(); cnt=0
def ok(c,fam,unions):
    # no 3 complements cover [n] (r=3): c with any pair union, c twice etc.
    for u in unions:
        if u|c==FULL: return False
    return True
def dfs(i,fam,famset,unions,f):
    global cnt
    if i==len(sets):
        cnt+=1
        if f[1]==n: res.add(tuple(f))
        return
    s=sets[i]
    # exclude
    dfs(i+1,fam,famset,unions,f)
    if all(p in famset for p in P[i]) and ok(s,fam,unions):
        nu=unions|{s|a for a in fam}|{s}
        famset.add(s); fam.append(s); f[bin(s).count("1")]+=1
        dfs(i+1,fam,famset,nu,f)
        f[bin(s).count("1")]-=1; fam.pop(); famset.discard(s)
dfs(0,[],set(),frozenset(),[0]*(n+1))
print("shifted families",cnt,"distinct f-vectors with all singletons",len(res))
def val(f,x): return sum(c*x**k for k,c in enumerate(f) if k>=2)
import math
tab=[(10,10,5),(15,13,4),(21,0,0)]
bad=0
for k in range(1,400):
    p=k/400; x=(1-p)/p
    m=max(res,key=lambda f:val(f,x)); t=max(c[0]*x*x+c[1]*x**3+c[2]*x**4 for c in tab)
    if abs(val(m,x)-t)>1e-9*max(1,t): bad+=1; print("MISMATCH",p,m,val(m,x),t)
print("mismatches",bad)
for x in (100,1,0.01): print(x,max(res,key=lambda f:val(f,x)))
