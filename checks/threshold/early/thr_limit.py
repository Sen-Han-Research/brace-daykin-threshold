# Limit model for linear threshold families: maximise P(x + CP(a) <= 1),
# jumps of size k/K with Poisson rates a_k>=0, sum_k a_k*(k/K) = lam - x  (x = drift of the infinitesimal part, 0<=x<1).
# Compare with max(e^{1-lam}, (1+lam)e^{-lam}).
import numpy as np, sys
from scipy.optimize import minimize
rng=np.random.default_rng(0)
def prob(a,T,K):
    # P(sum_k k*Pois(a_k) <= T) by Panjer recursion
    P=np.zeros(T+1); P[0]=np.exp(-a.sum())
    for s in range(1,T+1):
        ks=np.arange(1,min(s,K)+1)
        P[s]=(ks*a[ks-1]*P[s-ks]).sum()/s
    return P.sum()
def best(lam,K=12,starts=40):
    bestv=(0,None)
    for T in range(0,K+1):          # allowed jump budget T/K = 1-x  (x=1-T/K); x<1 means T>=1; T=K means x=0
        x=1-T/K
        if T==0: continue
        tot=(lam-x)*K               # sum_k k a_k = tot
        # parametrise a_k = tot*s_k/k with s on simplex
        def f(u):
            s=np.exp(u-u.max()); s/=s.sum()
            a=tot*s/np.arange(1,K+1)
            return -prob(a,T,K)
        for st in range(starts):
            u0=rng.normal(0,3,K)
            if st<K: u0=np.full(K,-20.0); u0[st]=0
            res=minimize(f,u0,method='Nelder-Mead',options={'maxiter':4000,'xatol':1e-7,'fatol':1e-12})
            if -res.fun>bestv[0]:
                s=np.exp(res.x-res.x.max()); s/=s.sum()
                bestv=(-res.fun,(T,np.round(tot*s/np.arange(1,K+1),4)))
    return bestv
for lam in [1.2,1.5,1.7,1.72,1.75,1.8,2.0,2.5,3.0]:
    K=8
    v,arg=best(lam,K,starts=14)
    ref=max(np.exp(1-lam),(1+lam)*np.exp(-lam))
    print("lam=%.2f  best threshold(K=%d)=%.6f  Tok(sup)=%.6f BD=%.6f  ratio=%.5f  T=%s rates=%s"%(lam,K,v,np.exp(1-lam),(1+lam)*np.exp(-lam),v/ref,arg[0],arg[1]),flush=True)
