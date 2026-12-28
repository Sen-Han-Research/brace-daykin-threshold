# limit functional with the new options: y<=d (Lemma X' with adaptive pairs), no restriction to n.
import numpy as np, sys
from math import factorial
from lim3 import Z
def bounds(n,d,lam,npts=801,K=40,kmax=25,new=True):
    cc=np.linspace(0,lam,npts)
    cands=[]
    ym = d if new else n
    for y in np.linspace(0,ym,K+1):
        cands.append((np.where(cc>=y,cc-y,np.nan), y*np.ones_like(cc)))
    for f1 in np.linspace(0,1,9):
        for f2 in np.linspace(0,1,9):
            if f2==0: continue
            y1=f1*np.minimum(cc,d)/2; y2=f2*np.maximum(d-cc,0)/2
            ok=cc<d
            cands.append((np.where(ok,cc-y1+y2,np.nan), y1+y2))
    e=np.where(cc<=d,cc,np.where(cc<=2*n,d,n))
    dl=np.zeros_like(cc)
    for ca,y in cands:
        v=1-np.exp(-y*(1-Z(np.nan_to_num(ca))))
        dl=np.fmax(dl,np.where(np.isnan(ca),0,v))
    L=np.trapezoid(dl,cc)
    tot=np.zeros_like(cc)
    for k in range(1,kmax):
        best=np.ones_like(cc)
        for ca,y in cands:
            zz=Z(np.nan_to_num(ca))
            v=zz**k*np.exp(-y*(1-zz))
            best=np.fmin(best,np.where(np.isnan(ca),1,v))
        tot+=best*e**k/factorial(k)
    return L,np.trapezoid(tot,cc)
if __name__=="__main__":
    for lam in [float(x) for x in sys.argv[1:]]:
        worst=(9,0,0)
        for n in [0.05,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,1,1.25,1.5,2,3]:
            row=[]
            for fr in [1,1.25,1.5,1.75,2]:
                d=n*fr
                L,G=bounds(n,d,lam)
                row.append(round((L-G)/n,3))
                if (L-G)/n<worst[0]: worst=((L-G)/n,n,d)
            print(lam,n,row,flush=True)
        print("worst (per n)",lam,worst)
