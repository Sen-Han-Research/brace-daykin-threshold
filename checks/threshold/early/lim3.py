import numpy as np
from scipy.optimize import brentq
def z(c):
    if c<=1.0: return 1.0
    if c<1.0001: return 1-2*(c-1)
    return brentq(lambda x: x-np.exp(-c*(1-x)),0,1-1e-9)
cs=np.linspace(0,60,24001); zs=np.array([z(c) for c in cs])
Z=lambda c: np.interp(c,cs,zs)
def loss(n,lam,K=400):
    ss=np.linspace(0,lam,2001); out=np.zeros_like(ss)
    for y in np.linspace(0,n,K+1)[1:]:
        c=ss-y
        out=np.maximum(out,np.where(c>0,1-np.exp(-y*(1-Z(np.maximum(c,0)))),0))
    return np.trapezoid(out,ss)
def gain(n,lam,K=400,kmax=40):
    cc=np.linspace(0,lam,2001); d=np.minimum(2*n,cc)
    tot=np.zeros_like(cc)
    ys=np.linspace(0,n,K+1)
    from math import factorial
    for k in range(1,kmax):
        best=np.full_like(cc,np.inf)
        for y in ys:
            c=np.maximum(cc-y,0); zz=Z(c)
            v=np.where(cc-y>=0, zz**k*np.exp(-y*(1-zz)), np.inf)
            best=np.minimum(best,v)
        tot+=best*d**k/factorial(k)
    return np.trapezoid(tot,cc)
if __name__=="__main__":
    for lam in [3.5,4,4.5,5]:
        print(lam,[(n,round(loss(n,lam,100)-gain(n,lam,100),3)) for n in [0.02,0.1,0.2,0.3,0.45,0.6,0.8,1,1.3,1.7,2.5,4]],flush=True)
