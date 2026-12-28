#!/usr/bin/env python3
"""Regime II verifier (0<q<=q0): scaled variables n=qE, d=qD, c=qj.
Checks, for every box [n-,n+]x[d-,d+] covering {n0<=n<dT, n<=d<=min(2n,dT)}:
   sum_cells (h+q0)*Gamma_i - (h-q0)*Lambda_i < 0   and the tail condition at c=C,
plus the termwise criterion (TW) at d=dT and the small-n inequality for n<=n0.
usage: verify2.py C q0 h n0 dT rn [part nparts]
"""
import numpy as np, sys, math, time
C=float(sys.argv[1]); Q0=float(sys.argv[2]); H=float(sys.argv[3]); N0=float(sys.argv[4]); DT=float(sys.argv[5]); RN=float(sys.argv[6])
PART=int(sys.argv[7]) if len(sys.argv)>7 else 0; NPARTS=int(sys.argv[8]) if len(sys.argv)>8 else 1
KAPPA=1.0/(1-Q0)**2
ETA=H/50.0
# ---- certified upper bounds for z(c) on the grid c=g*ETA
def z_up_table(cmax):
    g=np.arange(0,int(cmax/ETA)+3); c=g*ETA
    out=np.ones(len(c))
    idx=np.where(c>1+1e-9)[0]; cc=c[idx]
    f=lambda x: np.exp(-cc*(1-x))-x
    xm=1-np.log(cc)/cc
    good=f(xm)<=-1e-12
    lo=np.zeros(len(cc)); hi=xm.copy()
    for _ in range(70):
        mid=0.5*(lo+hi); neg=f(mid)<=-1e-13
        hi=np.where(neg,mid,hi); lo=np.where(neg,lo,mid)
    res=np.where(good,hi,1.0)
    assert np.all(f(res)[good]<=-1e-13)
    out[idx]=res
    return np.minimum.accumulate(out)
ZT=z_up_table(C+DT+2)
def Z(c):
    """upper bound of z at argument >= c (c array); uses z nonincreasing: round c down to grid."""
    g=np.floor(np.maximum(c,0)/ETA-1e-9).astype(int)
    g=np.clip(g,0,len(ZT)-1)
    return ZT[g]
M=int(round(C/H)); assert abs(M*H-C)<1e-9
cm=np.arange(0,M)*H; cp=cm+H
FA=[0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1.0]
def check_box(n1,n2,d1,d2):
    # eps upper
    eps=np.where(cm>=2*n2, n2, np.minimum(cp,d2))
    lg=np.zeros(M)             # log of upper bound for g_i  (loss = 1-exp(lg))
    G=np.expm1(KAPPA*eps*Z(cm))   # option 0
    def use(yeff,carg,valid):
        nonlocal lg,G
        z=Z(carg)
        ex=-np.maximum(yeff,0)*(1-z)
        lg=np.minimum(lg,np.where(valid,ex,0.0))
        G=np.minimum(G,np.where(valid,np.exp(ex)*np.expm1(KAPPA*eps*z),np.inf))
    ymax=n1-Q0
    for f in FA:
        y=np.minimum(f*ymax,cm-2*Q0)
        valid=(y>=Q0)
        use(y-Q0,cm-y,valid)
    inb=cp<=d1
    for f2 in (0.25,0.5,0.75,1.0):
        y2=f2*np.maximum(d1-cp,0)/2
        for f1 in (0.0,0.5,1.0):
            y1=f1*cm/2
            carg=cm-y1+y2-Q0
            valid=inb&(np.maximum(y1,y2)>=Q0)&(carg>=2*Q0)
            use(y1+y2-2*Q0,carg,valid)
    Lam=-np.expm1(lg)
    tot=((H+Q0)*G-(H-Q0)*Lam).sum()
    # tail at c>C : need C>=d2
    if C<d2: return False,tot,"C<d+"
    epsT=n2 if C>=2*n2 else d2
    okT=False
    for f in FA:
        y=f*ymax
        if y<Q0 or C-y<2*Q0: continue
        zT=float(Z(np.array([C-y]))[0])
        if KAPPA*epsT*zT <= (y-Q0)*(1-zT)-1e-9: okT=True
    return (tot<-1e-7 and okT),tot,okT
if __name__=="__main__":
    t0=time.time()
    # (TW)
    zs=float(Z(np.array([(DT-Q0)/2]))[0])
    tw=(0.5-Q0/DT)*(1-zs) >= KAPPA*zs+1e-9
    # small n
    x=2*N0/(1-Q0); th=math.expm1(x)/x; P6=math.pi**2/6
    lhs=(1-N0/2)*(C-2*N0-P6); rhs=th*(4*N0+P6)/(1-Q0)
    sn=lhs>rhs+1e-9
    print("TW at dT=%g: z*<=%.5f -> %s ; small-n (n0=%g): %.4f > %.4f -> %s"%(DT,zs,tw,N0,lhs,rhs,sn),flush=True)
    ok=tw and sn
    # boxes
    ns=[N0]
    while ns[-1]<DT: ns.append(ns[-1]*RN)
    worst=(1e9,None); nb=0
    for k in range(len(ns)-1):
        if k%NPARTS!=PART: continue
        n1,n2=ns[k],ns[k+1]
        dlo=n1; dhi=min(2*n2,DT)
        ds=[dlo]
        while ds[-1]<dhi: ds.append(ds[-1]*RN)
        for m in range(len(ds)-1):
            d1,d2=ds[m],min(ds[m+1],max(dhi,ds[m]*1.0000001))
            res=check_box(n1,n2,d1,d2); nb+=1
            if not res[0]:
                ok=False; print("FAIL box n[%.4f,%.4f] d[%.4f,%.4f]"%(n1,n2,d1,d2),res,flush=True); break
            rel=-res[1]/n1
            if rel<worst[0]: worst=(rel,(n1,n2,d1,d2),res[1])
        if not ok: break
    print("RESULT C=%g q0=%g h=%g n0=%g dT=%g rn=%g part %d/%d: %s ; boxes=%d ; worst(rel,box,tot)=%s ; time %.0fs"%(C,Q0,H,N0,DT,RN,PART,NPARTS,"ALL VERIFIED" if ok else "FAILED",nb,worst,time.time()-t0))
