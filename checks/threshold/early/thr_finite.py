# Exact finite-r scan of integer-weight threshold families  F = {F : w([n]\F) <= T},  w([n]) = rT+1  (hence r-wise
# intersecting; non-trivial as all weights <= T), with at most two weight classes (a^{m_a}, b^{m_b}), 1<=a<b<=T<=Tmax.
# Measure = P(a*Bin(m_a,q)+b*Bin(m_b,q) <= T).  Compared with bd_r(p)=p^r(1+rq) and Tokushige's p^{r-v}, v=ceil(1/q)-1.
import numpy as np, math, itertools
from scipy.stats import binom
def meas(classes,T,q):
    P=np.zeros(T+1); P[0]=1.0
    for w,m in classes:
        kmax=T//w
        pk=binom.pmf(np.arange(kmax+1),m,q)
        Q=np.zeros(T+1)
        for k in range(kmax+1):
            Q[k*w:]+=pk[k]*P[:T+1-k*w]
        P=Q
    return P.sum()
def brute_check(classes,T,r):
    # brute-force r-wise intersecting check on the ground set (small instances only)
    w=[x for (x,m) in classes for _ in range(m)]; n=len(w)
    A=[S for S in range(1<<n) if sum(w[i] for i in range(n) if S>>i&1)<=T]
    mx=[S for S in A if not any((S|o)==o and o!=S for o in A)]
    cur=set(mx); full=(1<<n)-1
    for _ in range(r-1):
        cur={a|b for a in cur for b in mx}
    return full not in cur
print("brute-force r-wise intersecting checks:",
      brute_check([(1,4)],1,3), brute_check([(1,3),(2,2)],2,3), brute_check([(1,7)],2,3), brute_check([(2,3),(3,1),(1,4)],3,4))
for r in [12,20,40,80]:
    for lam in [1.6,1.75,1.85,2.0,2.5,3.0]:
        q=lam/r; p=1-q
        bd=p**r*(1+r*q); v=math.ceil(1/q-1e-12)-1; tok=p**(r-v)
        best=(0,None)
        for T in range(1,7):
            tot=r*T+1
            for a in range(1,T+1):
                for b in range(a,T+1):
                    for mb in range(0,tot//b+1):
                        rem=tot-b*mb
                        if a==b and mb>0: continue
                        if rem%a: continue
                        ma=rem//a
                        val=meas([(a,ma),(b,mb)],T,q)
                        if val>best[0]: best=(val,(T,a,ma,b,mb))
        print("r=%d lam=%.2f bd=%.5f tok=%.5f best2class=%.5f %s ratio_to_max=%.4f"%(r,lam,bd,tok,best[0],best[1],best[0]/max(bd,tok)),flush=True)
