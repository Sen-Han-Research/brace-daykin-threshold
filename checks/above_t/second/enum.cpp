// Independent enumeration of upward closed (optionally shifted) non-trivial r-wise t-intersecting
// families on [n]. Outputs the set of distinct layer profiles. Optional lemma checks at each leaf (shifted mode).
// usage: enum r t n mode(0=all upclosed,1=shifted) check(0/1)
#include <bits/stdc++.h>
using namespace std;
typedef bitset<1024> BS;
int r,t,n,FULL,N,T; bool SH,CHK;
vector<int> ord; vector<char> inF; int cnt[12]; long long leaves=0, viol[8];
set<vector<int>> profiles;
int exclCo=0;
static inline int pc(int x){return __builtin_popcount(x);}
bool coversIn(int A){
  for(int j=0;j<n;j++) if(!(A>>j&1) && !inF[A|(1<<j)]) return false;
  if(SH) for(int j=1;j<n;j++) if((A>>j&1)&&!(A>>(j-1)&1)) if(!inF[(A^(1<<j))|(1<<(j-1))]) return false;
  return true;
}
// ---- lemma checks ----
vector<int> famS; // famS[S] = bitmask over tail-subsets Y (as integers < 2^T) : bit Y set iff member
int tailfam(int S){ // S subset of [N] (bits 0..N-1) ; returns bitmask over Y in [0,2^T)
  int base=((1<<N)-1)&~S; int res=0;
  for(int Y=0;Y<(1<<T);Y++) if(inF[base|(Y<<N)]) res|=1<<Y;
  return res;
}
// is the collection of families (bitmasks over Y) "cross v-intersecting": every choice has |cap|>=v
bool crossInt(const vector<int>&fams,int v){
  int cur=1<<((1<<T)-1); // set of possible intersections; start {full tail}
  for(int f:fams){ int nx=0; for(int X=0;X<(1<<T);X++) if(cur>>X&1) for(int Y=0;Y<(1<<T);Y++) if(f>>Y&1) nx|=1<<(X&Y); cur=nx; if(!cur) return true; }
  for(int X=0;X<(1<<T);X++) if((cur>>X&1) && pc(X)<v) return false;
  return true;
}
void lemmaChecks(){
  // F not subset of K1 ?
  int full=(1<<T)-1;
  vector<int> g(1<<N); for(int S=0;S<(1<<N);S++) g[S]=tailfam(S);
  bool inK1=true; for(int S=0;S<(1<<N);S++) if(pc(S)>=2&&g[S]) inK1=false;
  if(inK1) return;
  // (R5)(iii)
  for(int i=t;i<=N;i++) if(!g[1<<(i-1)]) viol[0]++;
  // alive pairs
  int y0=0; for(int y=1;y<N;y++) if(g[(1<<(y-1))|(1<<y)]){ y0=y; break; }
  if(!y0){ viol[1]++; return; }
  for(int y=y0;y<N;y++) if(!g[(1<<(y-1))|(1<<y)]) viol[1]++;
  int D=N-y0;
  for(int S=0;S<(1<<N);S++) if(pc(S)>=2&&g[S]){
    int m=__builtin_ctz(S)+1; int rest=S&~(1<<(m-1));
    for(int x=1;x<=y0;x++) if(rest>>(x-1)&1) viol[2]++;          // (R6): S\{min} inside V=[y0+1,N]
    // Lemma 1/2 walk statement
    int k=pc(S); int a=(m>=t)?(N-m):r; if(a<2) continue;
    for(int Y=0;Y<(1<<T);Y++) if(g[S]>>Y&1){
      bool ok=false;
      for(int i=2; a*(i-1)<=T; i++){ int len=a*(i-1); int miss=len-pc(Y&((1<<len)-1)); if(miss<=i-k){ok=true;break;} }
      if(!ok) viol[3]++;
    }
  }
  // Lemma 4 (combinatorial part): u-subsets J of [N-2], 2<=u<=r-1, all alive => cross intersecting
  for(int u=2;u<=r-1;u++) for(int J=0;J<(1<<(N-2));J++) if(pc(J)==u){
    vector<int> fs; bool alive=true; for(int i=0;i<N-2;i++) if(J>>i&1){ if(!g[1<<i]) alive=false; fs.push_back(g[1<<i]); }
    if(alive && !crossInt(fs,1)) viol[4]++;
  }
  // Lemma 5: F_{i} is u-wise v-intersecting
  for(int v=1;2*v<=D+1;v++) for(int u=2;2*v+u<=r+1;u++) for(int i=1;i<=N-2*v-u+1;i++){
    vector<int> fs(u,g[1<<(i-1)]);
    if(g[1<<(i-1)] && !crossInt(fs,v)) viol[5]++;
    // walk statement: every Y misses <=k of first v+uk positions, some k>=0 with v+uk<=T
    for(int Y=0;Y<(1<<T);Y++) if(g[1<<(i-1)]>>Y&1){ bool ok=false; for(int k=0;v+u*k<=T;k++){int len=v+u*k; if(len-pc(Y&((1<<len)-1))<=k){ok=true;break;}} if(!ok) viol[6]++; }
  }
  // monotonicity (R5)(ii): F_{i} subset F_{i'} for i<i'
  for(int i=1;i<N;i++) if(g[1<<(i-1)] & ~g[1<<i]) viol[7]++;
  (void)full;
}
void leaf(){
  int common=FULL; for(int A=0;A<=FULL;A++) if(inF[A]) common&=A;
  if(!inF[FULL]) return; if(pc(common)>=t) return;
  leaves++; profiles.insert(vector<int>(cnt,cnt+n+1));
  if(CHK) lemmaChecks();
}
void rec(int pos, vector<BS>&I){
  while(pos<(int)ord.size()){
    int A=ord[pos];
    bool can = pc(A)>=t && coversIn(A);
    if(can){ // compatibility
      const BS&top=I[r-1];
      for(int X=top._Find_first(); X<1024; X=top._Find_next(X)) if(pc(A&X)<t){can=false;break;}
    }
    bool isCo = pc(A)==n-1;
    if(can){
      vector<BS> J=I;
      for(int k=r-1;k>=1;k--){ const BS&low=I[k-1]; for(int X=low._Find_first(); X<1024; X=low._Find_next(X)) J[k].set(A&X); }
      inF[A]=1; cnt[pc(A)]++;
      rec(pos+1,J);
      inF[A]=0; cnt[pc(A)]--;
    }
    // exclude
    if(isCo){ exclCo++; if(exclCo>=t){ // trivial: prune. restore counters on the way back
        // count how many we added in this frame: handled by caller-side bookkeeping below
        throw 1; } }
    pos++;
  }
  leaf();
}
// wrapper to make exclCo bookkeeping exception-safe
void recSafe(int pos, vector<BS>&I);
int main(int argc,char**argv){
  r=atoi(argv[1]); t=atoi(argv[2]); n=atoi(argv[3]); SH=atoi(argv[4]); CHK=argc>5&&atoi(argv[5]);
  FULL=(1<<n)-1; N=t+r; T=n-N;
  for(int A=0;A<=FULL;A++) ord.push_back(A);
  auto sum=[&](int A){int s=0; for(int j=0;j<n;j++) if(A>>j&1) s+=j; return s;};
  stable_sort(ord.begin(),ord.end(),[&](int a,int b){ if(pc(a)!=pc(b)) return pc(a)>pc(b); return sum(a)<sum(b);});
  inF.assign(FULL+1,0);
  vector<BS> I(r); I[0].set(FULL);
  recSafe(0,I);
  printf("r=%d t=%d n=%d mode=%s leaves=%lld profiles=%zu\n",r,t,n,SH?"shifted":"all",leaves,profiles.size());
  if(CHK){ printf("viol:"); for(int i=0;i<8;i++) printf(" %lld",viol[i]); printf("\n"); }
  for(auto&p:profiles){ printf("P"); for(int x:p) printf(" %d",x); printf("\n"); }
}
// iterative-friendly recursion with explicit bookkeeping (no exceptions)
void recSafe(int pos, vector<BS>&I){
  int localExcl=0;
  while(pos<(int)ord.size()){
    int A=ord[pos];
    bool can = pc(A)>=t && coversIn(A);
    if(can){ const BS&top=I[r-1];
      for(int X=top._Find_first(); X<1024; X=top._Find_next(X)) if(pc(A&X)<t){can=false;break;} }
    if(can){
      vector<BS> J=I;
      for(int k=r-1;k>=1;k--){ const BS&low=I[k-1]; for(int X=low._Find_first(); X<1024; X=low._Find_next(X)) J[k].set(A&X); }
      inF[A]=1; cnt[pc(A)]++;
      recSafe(pos+1,J);
      inF[A]=0; cnt[pc(A)]--;
    }
    if(pc(A)==n-1){ exclCo++; localExcl++; if(exclCo>=t){ exclCo-=localExcl; return; } }
    pos++;
  }
  leaf();
  exclCo-=localExcl;
}
