"""Independent exact checker written from the text of Section 'The cases r=4,5,6'."""
import sys, json, time
from fractions import Fraction as Fr
from math import comb, lcm
from functools import lru_cache
YD=10**12; G=10**18              # dual scale; scale of rounded-up upper bounds
class Bad(Exception): pass
def up(x): return -((-x.numerator*G)//x.denominator)   # ceil(x*G)
@lru_cache(None)
def alpha(a,p):                  # rational x<=1 with p+q x^a<=x, hence >= least root
    q=1-p
    if p>=Fr(a-1,a): return Fr(1)
    if a==2: return p/q
    x=float(p)
    for _ in range(3000): x=float(p)+float(q)*x**a
    for e in (10**-13,1e-12,1e-10,1e-8):
        X=Fr(int((x+e)*10**15)+1,10**15)
        if X<1 and p+q*X**a<=X: return X
    return Fr(1)
@lru_cache(None)
def AK(t,p):                     # sup over d of mu_p(|F cap [t+2d]|>=t+d)
    if p>=Fr(1,2): return Fr(1,2)
    q=1-p; m=p**t; d=0
    # mu_{d+1}>=mu_d iff p(t+2d+1)>=d+1; condition is monotone in d
    while p*(t+2*d+1)>=d+1:
        m+=comb(t+2*d,d+1)*p**(t+d+1)*q**(d+1)-comb(t+2*d,d)*p**(t+d)*q**(d+2); d+=1
        if d>3000: raise Bad('AK d')
    return m
class Ctx:
    def __init__(s,r,N):
        s.r,s.N=r,N; s.full=(1<<N)-1; n=1<<N
        s.pc=[bin(x).count('1') for x in range(n)]
        s.succ=[]
        for S in range(n):
            o=[]
            for b in range(N):
                if S>>b&1:
                    o.append(S^(1<<b))
                    if b+1<N and not S>>(b+1)&1: o.append(S^(1<<b)^(1<<(b+1)))
            s.succ.append(frozenset(o))
        s.pred=[[] for _ in range(n)]
        for S in range(n):
            for T in s.succ[S]: s.pred[T].append(S)
        # (iv): applicable (a,h)
        s.iv=[]
        for S in range(n):
            l=[]
            for a in range(2,r+1):
                t=r+1-a; h=a*s.pc[S]-(N-t)
                if h>0 and all(s.pc[S&((1<<(t+a*i))-1)]>i for i in range((N-t)//a+1)): l.append((a,h))
            s.iv.append(l)
        s.root=s.close(frozenset(),[1<<i for i in range(N)]+[(1<<(r-1))|(1<<r)])
    def close(s,L,gens):
        L=set(L); st=list(gens)
        while st:
            S=st.pop()
            if S not in L: L.add(S); st+=s.succ[S]
        return frozenset(L)
    def above(s,E,S):
        E=set(E); st=[S]
        while st:
            x=st.pop()
            if x not in E: E.add(x); st+=s.pred[x]
        return frozenset(E)
    def kappa(s,L):
        n=1<<s.N; k=[0]*n
        by=[[m for m in L if m>>b&1] for b in range(s.N)]
        # restrict to maximal members (safe: L is closed under deletion)
        by=[[m for m in l if not any((m|1<<c) in L for c in range(s.N) if not m>>c&1)] for l in by]
        for R in range(1,n):
            b=(R&-R).bit_length()-1
            k[R]=1+min(k[R&~m] for m in by[b])
        return k
    def interval(s,p1,p2):
        N,r=s.N,s.r; q1,q2=1-p1,1-p2
        c=[[sum(comb(N-i,k-j)*comb(i,j)*q1**(k-j)*q2**j*p1**(N-i-k+j)*p2**(i-j)
              for j in range(max(0,k-N+i),min(i,k)+1))/comb(N,k) for i in range(N+1)] for k in range(N+1)]
        M=N-r-1
        bd=[sum((comb(M,k)+(r+1)*(comb(M,k-1) if k else 0))*c[k][i] for k in range(M+2)) for i in range(N+1)]
        D=YD
        for row in c+[bd]:
            for x in row: D=lcm(D,x.denominator)
        s.D=D; s.c=[[int(x*D) for x in row] for row in c]; s.bd=[int(x*D) for x in bd]; s.p2=p2
        s.ivb=[min([G]+[up(alpha(a,p2)**h) for a,h in l]) for l in s.iv]
        s.k3=[]                  # (iii) as function of kappa
        for k in range(r+1):
            v=G
            for a in range(2,r+1):
                t=r-a-k+1
                if t>=1:
                    v=min(v,up(alpha(a,p2)**t))
                    if a==2: v=min(v,up(p2),up(AK(t,p2)))
            s.k3.append(v)
    def leaf(s,rows,L,E):
        r=s.r; n=1<<s.N; k=s.kappa(L); w=[0]*n; b=0
        for row in rows:
            if len(row)!=4: raise Bad('row')
            ty,S,T,y=row
            if any(type(v) is not int for v in (S,T,y)) or not(0<=S<n and 0<=T<n) : raise Bad('row')
            if y<0: raise Bad('negative y')
            if ty=='m':
                if T not in s.succ[S]: raise Bad('invalid (i)')
                w[S]+=y; w[T]-=y
            elif ty=='x':
                if S==T or k[s.full&~(S|T)]>r-2: raise Bad('invalid (ii)')
                w[S]+=y; w[T]+=y; b+=y
            else: raise Bad('type')
        f=s.D//YD; tot=[b*f*G]*(s.N+1)
        for S in range(n):
            if S in E: continue
            g=min(s.ivb[S],s.k3[min(k[s.full&~S],r)]); W=w[S]*f
            for i,c in enumerate(s.c[s.pc[S]]):
                if c>W: tot[i]+=g*(c-W)
        m=min(Fr(B*G-t,B*G) for B,t in zip(s.bd,tot))
        if m<=0: raise Bad('bound %.3g'%float(m))
        return m
    def tree(s,node,L,E,out):
        if node[0]=='L' and len(node)==2: out.append(s.leaf(node[1],L,E)); return
        if node[0]!='B' or len(node)!=4: raise Bad('node')
        S=node[1]
        if type(S) is not int or not 0<S<1<<s.N or S in L or S in E: raise Bad('branch pattern')
        s.tree(node[2],L,s.above(E,S),out); s.tree(node[3],s.close(L,[S]),E,out)
def one(ctx,o):
    p1,p2=Fr(*o['p1']),Fr(*o['p2'])
    if not 0<p1<p2<=Fr(1,2): raise Bad('interval')
    ctx.interval(p1,p2); out=[]; ctx.tree(o['tree'],ctx.root,frozenset(),out); return out
def cover(r,iv):
    if iv[0][0]!=Fr(2,r+2) or iv[-1][1]!=Fr(1,2): raise Bad('ends')
    if any(a[1]!=b[0] for a,b in zip(iv,iv[1:])): raise Bad('gap')
def load(f):
    l=[json.loads(x) for x in open(f)]; return l[0],l[1:]
if __name__=='__main__':
    for r,N in ((4,9),(5,8),(6,7)):
        t0=time.time(); h,O=load(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..','results','cert',f'r{r}.jsonl'))
        try:
            if h!={'r':r,'N':N}: raise Bad('header')
            cover(r,[(Fr(*o['p1']),Fr(*o['p2'])) for o in O]); ctx=Ctx(r,N); ms=[]
            for j,o in enumerate(O):
                try: ms.append(one(ctx,o))
                except Bad as e: raise Bad(f'interval {j}: {e}')
            print(r,'ACCEPT intervals',len(O),'leaves',sum(map(len,ms)),'min rel margin %.4g'%float(min(map(min,ms))),
              'at interval',min(range(len(ms)),key=lambda j:min(ms[j])),'%.0fs'%(time.time()-t0),flush=True)
        except Bad as e: print(r,'REJECT',e,flush=True)
