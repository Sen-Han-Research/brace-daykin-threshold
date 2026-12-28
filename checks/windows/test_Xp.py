# Brute-force test of Lemma X' (walk lemma with spare patterns AND adaptive windows) on random small families.
import random, itertools, sys
random.seed(int(sys.argv[1]) if len(sys.argv)>1 else 0)
def alpha(a,p):
    q=1-p
    if a*q<=1: return 1.0
    x=p
    for _ in range(200000):
        xn=p+q*x**a
        if xn-x<1e-16: break
        x=xn
    return x
def dominated_closure(S,n):
    S=sorted(S); out=set(); k=len(S)
    for kk in range(0,k+1):
        for T in itertools.combinations(range(1,n+1),kk):
            sub=S[:kk]
            if all(T[i]>=sub[i] for i in range(kk)): out.add(frozenset(T))
    return out
def mask(T):
    m=0
    for x in T: m|=1<<(x-1)
    return m
def coverfree(A,n,r):
    full=(1<<n)-1
    masks=set(mask(T) for T in A)
    mx=[m for m in masks if not any((m|o)==o and o!=m for o in masks)]
    cur=set(mx)
    for _ in range(r-1):
        nxt=set()
        for a in cur:
            for b in mx: nxt.add(a|b)
        if full in nxt: return False
        cur=nxt
    return full not in cur
def random_family(n,r,tries=60):
    A=set([frozenset()])|set(frozenset([i]) for i in range(1,n+1))
    for _ in range(tries):
        k=random.choice([2,2,2,3,3,4])
        S=random.sample(range(1,n+1),k)
        B=A|dominated_closure(S,n)
        if coverfree(B,n,r): A=B
    return A
def run(n,r,p,nfam):
    N=r+1; q=1-p; viol=0; tests=0; nontriv=0
    tail=list(range(N+1,n+1))
    for _ in range(nfam):
        A=random_family(n,r)      # A = family of missing sets (shifted: closed under subsets and right shifts)
        g={}
        for S in A:
            head=frozenset(x for x in S if x<=N); t=len([x for x in S if x>N])
            g[head]=g.get(head,0.0)+q**t*p**(len(tail)-t)
        alive=set(g.keys())
        # y[k] = least y with {y,...,y+k-1} in A (missing set of a member), over the whole ground set
        yk={}
        for k in (2,3,4):
            c=[y for y in range(1,n-k+2) if frozenset(range(y,y+k)) in A]
            yk[k]=min(c) if c else None
        if yk[2] is None or yk[2]>N-1: continue
        al=[S for S in alive if len(S)>=1]
        for _ in range(400):
            v=random.randint(0,2)
            Ps=[]; U=frozenset(); ok=True
            for _ in range(v):
                P=random.choice(al)
                if P&U: ok=False;break
                Ps.append(P); U|=P
            if not ok: continue
            S=random.choice(al)
            if S&U: continue
            m=min(S); sigma=len(U)-len(Ps)
            # windows: list of (k,w)
            wins=[]
            for k in (2,3,4):
                if yk[k] is not None and random.random()<0.6: wins.append((k,random.randint(1,2)))
            random.shuffle(wins)
            W=sum(w for k,w in wins); L=sum(k*w for k,w in wins)
            if W==0: continue
            a=N-len(Ps)-W-m+len([x for x in U if x<m])
            if a<2: continue
            X=[x for x in range(1,n+1) if x not in U]
            t=X.index(m)+1
            # window occupies ranks t+a .. t+a+L-1 of X (if beyond |X|, truncated: fewer elements to cover - fine)
            pos=t+a; ok=True
            for k,w in wins:
                if pos<=len(X):
                    if X[pos-1]<yk[k]: ok=False
                pos+=k*w
            if not ok: continue
            bound=alpha(a,p)**(sigma+(L-W)+a*(len(S)-1))
            tests+=1
            if bound<1: nontriv+=1
            if g[S]>bound+1e-12:
                viol+=1; print("VIOLATION",n,r,p,sorted(S),[sorted(P) for P in Ps],wins,a,sigma,g[S],bound)
    return tests,nontriv,viol
for (n,r) in [(8,3),(9,3),(10,3),(9,4),(10,4),(11,4),(10,5),(11,5),(12,6)]:
    for p in [0.3,0.5,0.6,0.7]:
        print(n,r,p,run(n,r,p,25),flush=True)
