# exploratory (NOT a certificate): least C on a 1/16 grid for which check_interval passes on sample q-intervals
import sys; sys_argv=sys.argv[:]; sys.argv=[sys.argv[0]]
import time, numpy as np
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'src'))
from mycheckF import check_interval
qs=[float(x) for x in sys_argv[1].split(',')]; rq=float(sys_argv[2]); mode=sys_argv[3]
AP='A' in mode; E1='E1' in mode
for q2 in qs:
    q1=q2/rq; t0=time.time()
    lo,hi=3.0,7.0   # fail at lo, pass at hi (assumed)
    last=None
    while hi-lo>1/16+1e-12:
        mid=(lo+hi)/2
        res=check_interval(repr(mid),q1,q2,1.03,40,False,None,AP,E1)
        if res['ok']: hi=mid; last=res
        else: lo=mid; lf=res
    print("q2=%.5f minC=%.4f R=%s worst=%s | fail at %.4f: %s  t=%.0fs"%(q2,hi,last and last['R'],last and last['worst'][1:3],lo,{k:(v if not isinstance(v,float) else round(v,4)) for k,v in lf.items() if k in('why','box','tot','gt','lt','R')},time.time()-t0),flush=True)
