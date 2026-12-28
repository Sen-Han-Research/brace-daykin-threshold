// enum7.cpp -- identical to enum6.cpp except that the bitset has 1024 instead of 512 bits, so that the cases
// (n,d) = (10,4) and (11,4) (1012 candidate missing sets) fit.  Added for Table 3.
// Usage: enum7 n d T   -- enumerates all shifted complexes of missing sets (sizes 2..d+1) on [n] in which no
// n-d-1 faces/singletons partition [n] (i.e. the shifted, upward closed, non-trivial r-wise intersecting families
// with r = n-d-1 all of whose members miss at most d+1 elements); prints the number of complexes, the number of
// profiles (f_2,...,f_{d+1}) and the Pareto-maximal profiles.  T = time limit in seconds.
#include <bits/stdc++.h>
using namespace std;
typedef bitset<1024> B;
int n,d; vector<int> F; vector<B> need; vector<vector<array<int,6>>> bad; vector<int> bs;
unordered_set<unsigned long long> seen; vector<array<int,6>> prof; long long cnt=0; double T0;
void parts(int k,int rest,vector<int>&cur,map<int,int>&ix){
  if(!rest){ if(k==0){ array<int,6> a; a.fill(-1); int c=0,m=-1; for(int f:cur) if(__builtin_popcount(f)>1){ auto it=ix.find(f); if(it==ix.end()) return; a[c++]=it->second; m=max(m,it->second);} bad[m].push_back(a);} return; }
  if(k<=0) return; int lo=rest&-rest, r2=rest^lo;
  for(int s=r2;;s=(s-1)&r2){ cur.push_back(lo|s); parts(k-1,r2^s,cur,ix); cur.pop_back(); if(!s) break; }
}
B K; array<int,6> v;
void rec(int st){
  cnt++; unsigned long long h=0; for(int i=0;i<d;i++) h=h*200+v[i];
  if(seen.insert(h).second) prof.push_back(v);
  if((cnt&0xfffff)==0 && clock()/(double)CLOCKS_PER_SEC>T0){ printf("TIMEOUT count>=%lld profiles>=%zu\n",cnt,prof.size()); exit(1);}
  for(int i=st;i<(int)F.size();i++){
    if((need[i]&~K).any()) continue;
    K.set(i); bool b=false;
    for(auto&a:bad[i]){ bool all=true; for(int j=0;j<6&&a[j]>=0;j++) if(!K[a[j]]){all=false;break;} if(all){b=true;break;} }
    if(!b){ int t=__builtin_popcount(F[i])-2; v[t]++; rec(i+1); v[t]--; }
    K.reset(i);
  }
}
int main(int c,char**a){ n=atoi(a[1]); d=atoi(a[2]); T0=atof(a[3]); v.fill(0);
  for(int f=0;f<1<<n;f++){int p=__builtin_popcount(f); if(p>=2&&p<=d+1) F.push_back(f);} 
  map<int,int> ix; for(int i=0;i<(int)F.size();i++) ix[F[i]]=i;
  need.resize(F.size()); bad.resize(F.size());
  for(int i=0;i<(int)F.size();i++){int f=F[i]; for(int x=0;x<n;x++) if(f>>x&1){ if(__builtin_popcount(f)>2) need[i].set(ix[f^1<<x]); if(x&&!(f>>(x-1)&1)) need[i].set(ix[f^1<<x^1<<(x-1)]);} }
  vector<int> cur; parts(n-d-1,(1<<n)-1,cur,ix);
  rec(0); vector<array<int,6>> P;
  for(auto&u:prof){ bool dom=false; for(auto&w:prof) if(w!=u){ bool g=true; for(int i=0;i<d;i++) if(w[i]<u[i]){g=false;break;} if(g){dom=true;break;} } if(!dom) P.push_back(u);} 
  sort(P.begin(),P.end()); printf("n=%d d=%d count=%lld profiles=%zu pareto=%zu\n",n,d,cnt,prof.size(),P.size());
  for(auto&u:P){for(int i=0;i<d;i++) printf("%d ",u[i]); puts("");}
}
