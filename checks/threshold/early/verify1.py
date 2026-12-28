#!/usr/bin/env python3
"""Regime I verifier (q0 <= q < 1/2): for every q-interval [q1,q2], every admissible (D,E)
(grouped in boxes), checks  sum_{j=1}^{R} gainUB_j - sum_{j=0}^{R} lossLB_j < 0  with R=ceil(C/q2),
the tail condition gainUB_{j} <= lossLB_{j} for j>R, and the termwise criterion (TW) for D>=D_T.
All bounds are monotone envelopes over the q-interval and the box.
Double precision; every accepted inequality has margin >= 1e-6 (rounding errors are < 1e-9).
usage: verify1.py C qlo qhi [ratio_q] [ratio_box]
"""
import numpy as np, sys, math, time
C=float(sys.argv[1]); QLO=float(sys.argv[2]); QHI=float(sys.argv[3])
RQ=float(sys.argv[4]) if len(sys.argv)>4 else 1.01
RB=float(sys.argv[5]) if len(sys.argv)>5 else 1.03
EXACT=40
def alpha_up(q1,A):
    """upper bounds for alpha_a(p), p<=1-q1, a=0..A (index 0 unused), nonincreasing in a."""
    p=1-q1; q=q1
    a=np.arange(0,A+1,dtype=float)
    out=np.ones(A+1)
    idx=np.where(a*q>1.0+1e-9)[0]
    if len(idx)==0: return out
    aa=a[idx]
    xm=(1.0/(q*aa))**(1.0/(aa-1.0))          # minimiser of h(x)=p+q x^a-x
    h=lambda x: p+q*x**aa-x
    good=h(xm)<=-1e-12
    lo=np.full(len(idx),p); hi=xm.copy()      # h(lo)>0 (h(p)=q p^a>0), h(hi)<=-1e-12 where good
    for _ in range(70):
        mid=0.5*(lo+hi); hm=h(mid)
        neg=hm<=-1e-13
        hi=np.where(neg,mid,hi); lo=np.where(neg,lo,mid)
    res=np.where(good,hi,1.0)
    assert np.all(h(res)[good]<=-1e-13)
    out[idx]=np.minimum(res,1.0)
    out=np.minimum.accumulate(out)
    return out
def box_edges(maxv):
    ed=[(i,i) for i in range(1,min(EXACT,maxv)+1)]
    lo=EXACT+1
    while lo<=maxv:
        hi=min(maxv,max(lo,int(math.floor(lo*RB))))
        ed.append((lo,hi)); lo=hi+1
    return ed
FR=[0.2,0.4,0.6,0.8,1.0]
def check_interval(q1,q2):
    R=int(math.floor(C/q2+1e-12))+1   # q in [q1,q2): r>=C/q>C/q2
    A=R+3
    al=alpha_up(q1,A); a_idx=np.arange(A+1)
    ze=al**a_idx; ze[0]=1.0; ze[1]=1.0
    pm=1-q2; rho=q2/(1-q2)
    ratio=ze/(pm*(1-ze)+ze)
    lal=np.log(al)                 # <=0
    lbase_drop=np.log1p(rho*ratio) # log(1+rho*zeta/alpha)
    lbase=np.log1p(rho*ze)
    # termwise threshold D_T
    DT=None
    for D in range(4,R+2):
        a=(D-1+1)//2  # ceil((D-1)/2)
        if a>=2 and (0.5-1.0/D)*(-lal[a]) >= lbase_drop[a]*(1+1e-9)+1e-12:
            DT=D;break
    if DT is None: return (False,"no D_T<=R+1",None)
    Dmax=DT-1
    j=np.arange(0,R+2)             # include j=R+1 for the tail check
    worst=(1e18,None)
    Ded=box_edges(Dmax); Eed=box_edges(Dmax)
    nb=0
    for (D1,D2) in Ded:
        inb=j<=D1
        jb=j[inb]
        for (E1,E2) in Eed:
            if E2<(D1+1)//2 or E1>D2: continue
            nb+=1
            Ehi=min(E2,D2); Elo=max(E1,(D1+1)//2)   # actual range of E in the box
            # counts (upper): e_j(D2,Ehi)
            e=np.where(j<=2*Ehi,np.minimum(j,D2),Ehi).astype(float)
            # ---- loss lower bound: log of min alpha^v
            lg=np.zeros(R+2)           # log upper bound of g_i  (0 = trivial)
            vA=np.where(j>=2*Ehi,Elo,Elo-1)
            for f in FR:
                v=np.minimum(np.floor(f*vA).astype(int),np.maximum(j-2,0))
                a=j-v
                val=np.where((v>=1)&(a>=2),v*lal[np.maximum(a,1)],0.0)
                lg=np.minimum(lg,val)
            if len(jb)>1:
                lgb=lg[inb]
                for f in FR:
                    v2=(np.floor(f*(D1-jb))//2).astype(int)
                    for f2 in (0.0,0.5,1.0):
                        v1=np.floor(f2*(jb//2)).astype(int)
                        a=jb-v1+v2; v=v1+v2
                        val=np.where((v>=1)&(a>=2),v*lal[np.maximum(a,1)],0.0)
                        lgb=np.minimum(lgb,val)
                lg[inb]=lgb
            loss=-np.expm1(lg)         # 1-exp(lg)
            # ---- gain upper bound
            jj=np.maximum(j,1)
            G=np.expm1(e*lbase[jj])    # option 0
            for f in FR:
                v=np.minimum(int(math.floor(f*(Elo-1))),np.maximum(j-2,0))
                a=j-v; am=np.maximum(a,1)
                val=np.where((v>=1)&(a>=2),np.exp(v*lal[am])*np.expm1(e*lbase_drop[am]),np.inf)
                G=np.minimum(G,val)
            if len(jb)>1:
                Gb=G[inb]; eb=e[inb]
                for f in FR:
                    v2=(np.floor(f*(D1-jb))//2).astype(int)
                    a=jb+v2; am=np.maximum(a,1)
                    val=np.where((v2>=1)&(a>=2),np.exp(v2*lal[am])*np.expm1(eb*lbase[am]),np.inf)
                    Gb=np.minimum(Gb,val)
                    for f2 in (0.5,1.0):
                        v1=np.floor(f2*(jb//2)).astype(int)
                        a=jb-v1+v2; v=v1+v2; am=np.maximum(a,1)
                        val=np.where((v>=1)&(a>=2),np.exp(v*lal[am])*np.expm1(eb*lbase_drop[am]),np.inf)
                        Gb=np.minimum(Gb,val)
                G[inb]=Gb
            G[0]=0.0
            tot=G[1:R+1].sum()-loss[0:R+1].sum()
            # tail: j=R+1, fixed-v options of type A / option 0 only
            jt=R+1
            if not (jt>D2): return (False,"R<D2",(D1,D2,E1,E2))
            et=float(Ehi if jt>2*Ehi else D2)
            gt=math.expm1(et*lbase[jt]); lt=0.0
            for f in FR:
                v=int(math.floor(f*(Elo-1)))
                if v>=1 and jt-v>=2:
                    gt=min(gt,math.exp(v*lal[jt-v])*math.expm1(et*lbase_drop[jt-v]))
                vl=int(math.floor(f*(Elo if jt>=2*Ehi else Elo-1)))
                if vl>=1 and jt-vl>=2: lt=max(lt,-math.expm1(vl*lal[jt-vl]))
            if not (tot<-1e-6 and gt<=lt-1e-9):
                return (False,"fail",(D1,D2,E1,E2,tot,gt,lt))
            rel=-tot/Elo
            if rel<worst[0]: worst=(rel,(D1,D2,E1,E2),-tot)
    return (True,(R,DT,nb),worst)
if __name__=="__main__":
    t0=time.time()
    q2=QHI; ok=True; cnt=0; gw=(1e18,None)
    while q2>QLO*(1+1e-12):
        q1=max(QLO,q2/RQ)
        res=check_interval(q1,q2)
        cnt+=1
        if not res[0]:
            ok=False; print("FAIL q in [%.6f,%.6f]"%(q1,q2),res,flush=True); break
        if res[2][0]<gw[0]: gw=(res[2][0],(q1,q2),res[1],res[2])
        if cnt%20==1: print("ok [%.6f,%.6f] R,DT,boxes=%s worst(rel,box,abs)=%s t=%.0fs"%(q1,q2,res[1],res[2],time.time()-t0),flush=True)
        q2=q1
    print("RESULT C=%g q in [%g,%g): %s ; intervals=%d ; worst=%s ; time %.0fs"%(C,QLO,QHI,"ALL VERIFIED" if ok else "FAILED",cnt,gw,time.time()-t0))
