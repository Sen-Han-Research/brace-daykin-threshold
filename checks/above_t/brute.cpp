// Exhaustive enumeration of shifted, upward closed, non-trivial r-wise t-intersecting families on [n].
// (The maximum of mu_p over all non-trivial r-wise t-intersecting families on [n] is attained by such a family:
//  upward closure and shifting preserve everything, see paper/main.tex, proof of Theorem T.)
// For each p in a grid prints the maximum measure, the layer vector and the generators of an optimal family.
// usage: brute r t n [p-values as rationals a/b ...]
#include <bits/stdc++.h>
using namespace std;
int r,t,n,FULL; bool NOSHIFT=false; // NOSHIFT: enumerate ALL upward closed families (validation of the shifting reduction)
vector<int> ord; vector<int> posof;
vector<char> inF;
vector<vector<int>> I; // I[k] = list of masks that are intersections of <=k members (k=0: FULL)
vector<vector<char>> inI;
vector<double> P; vector<vector<double>> w;
long long cnt[16]; long long leaves=0;
vector<double> best; vector<vector<long long>> bestcnt; vector<vector<int>> bestgen;
vector<int> stackF;
inline int pc(int x){return __builtin_popcount(x);}
bool upperAllIn(int A){
    if(NOSHIFT){ for(int j=0;j<n;j++) if(!(A>>j&1) && !inF[A|(1<<j)]) return false; return true; }
    if(!(A>>(n-1)&1)) { if(!inF[A|(1<<(n-1))]) return false; }
    for(int j=1;j<n;j++) if((A>>j&1) && !(A>>(j-1)&1)){ int B=(A^(1<<j))|(1<<(j-1)); if(!inF[B]) return false; }
    return true;
}
bool compatible(int A){
    if(pc(A)<t) return false;
    for(int X: I[r-1]) if(pc(A&X)<t) return false;
    return true;
}
void leaf(){
    if(getenv("DUMP")){ if(NOSHIFT){ int c=0; for(int j=0;j<n;j++) if(inF[FULL^(1<<j)]) c++; if(c<n-t+1) return; } for(int A:stackF) printf("%d ",A); printf("\n"); leaves++; return; }
    if(NOSHIFT){ int c=0; for(int j=0;j<n;j++) if(inF[FULL^(1<<j)]) c++; if(c<n-t+1) return; }
    leaves++;
    for(size_t g=0;g<P.size();g++){
        double s=0; for(int k=0;k<=n;k++) s+=cnt[k]*w[g][k];
        if(s>best[g]+1e-13){ best[g]=s; bestcnt[g].assign(cnt,cnt+n+1); bestgen[g]=stackF; }
    }
}
void rec(int pos){
    int idx=-1;
    for(int i=pos;i<(int)ord.size();i++){ int A=ord[i]; if(inF[A]) continue; if(pc(A)<t) continue; if(upperAllIn(A) && compatible(A)){ idx=i; break; } }
    if(idx<0){ leaf(); return; }
    int A=ord[idx];
    // include
    vector<pair<int,int>> added;
    for(int k=r-1;k>=1;k--){ // I[k] += {A & X : X in I[k-1]}  (old I[k-1]; processing k descending keeps I[k-1] old)
        size_t sz=I[k-1].size();
        for(size_t i=0;i<sz;i++){ int Y=A&I[k-1][i]; if(!inI[k][Y]){ inI[k][Y]=1; I[k].push_back(Y); added.push_back({k,Y}); } }
    }
    inF[A]=1; cnt[pc(A)]++; stackF.push_back(A);
    rec(idx+1);
    stackF.pop_back(); inF[A]=0; cnt[pc(A)]--;
    for(int i=(int)added.size()-1;i>=0;i--){ inI[added[i].first][added[i].second]=0; I[added[i].first].pop_back(); }
    // exclude
    rec(idx+1);
}
bool includeForced(int A){ // include A permanently (before the search); returns false if incompatible
    if(inF[A]) return true;
    if(!compatible(A)) return false;
    for(int k=r-1;k>=1;k--){ size_t sz=I[k-1].size();
        for(size_t i=0;i<sz;i++){ int Y=A&I[k-1][i]; if(!inI[k][Y]){ inI[k][Y]=1; I[k].push_back(Y);} } }
    inF[A]=1; cnt[pc(A)]++; stackF.push_back(A); return true;
}
int main(int argc,char**argv){
    r=atoi(argv[1]); t=atoi(argv[2]); n=atoi(argv[3]); if(n<0){ n=-n; NOSHIFT=true; } FULL=(1<<n)-1;
    for(int i=4;i<argc;i++){ int a,b; sscanf(argv[i],"%d/%d",&a,&b); P.push_back((double)a/b); }
    for(double p:P){ vector<double> ww(n+1); for(int k=0;k<=n;k++) ww[k]=pow(p,k)*pow(1-p,n-k); w.push_back(ww); }
    best.assign(P.size(),-1); bestcnt.resize(P.size()); bestgen.resize(P.size());
    for(int A=0;A<=FULL;A++) ord.push_back(A);
    auto key=[&](int A){int s=0; for(int j=0;j<n;j++) if(A>>j&1) s+=(NOSHIFT?1:n-j); return s;};
    stable_sort(ord.begin(),ord.end(),[&](int a,int b){return key(a)>key(b);});
    inF.assign(FULL+1,0); I.assign(r,{}); inI.assign(r,vector<char>(FULL+1,0));
    I[0].push_back(FULL); inI[0][FULL]=1;
    // non-trivial + shifted + upward closed  <=>  [n] and [n]\{i} (i>=t) are members: include them first
    bool ok=includeForced(FULL);
    if(!NOSHIFT) for(int i=n;i>=t && ok;i--) ok=includeForced(FULL^(1<<(i-1)));
    if(!ok){ printf("r=%d t=%d n=%d: no non-trivial family\n",r,t,n); return 0; }
    rec(0);
    if(getenv("DUMP")) return 0;
    printf("r=%d t=%d n=%d: %lld shifted upward closed non-trivial r-wise t-intersecting families (leaves)\n",r,t,n,leaves);
    for(size_t g=0;g<P.size();g++){
        printf("p=%s max=%.12f layers(k=0..n):",argv[4+g],best[g]);
        for(int k=0;k<=n;k++) printf(" %lld",bestcnt[g][k]);
        // generators: members with no lower neighbour in F  (rebuild)
        vector<char> in(FULL+1,0); for(int A:bestgen[g]) in[A]=1;
        printf(" gens(missing sets):");
        for(int A:bestgen[g]){
            bool minimal=true;
            // lower neighbours: remove element n; shift j -> j+1
            if(A>>(n-1)&1){ if(in[A^(1<<(n-1))]) minimal=false; }
            for(int j=0;j<n-1;j++) if((A>>j&1)&&!(A>>(j+1)&1)){ int B=(A^(1<<j))|(1<<(j+1)); if(in[B]) minimal=false; }
            if(minimal){ printf(" {"); for(int j=0;j<n;j++) if(!(A>>j&1)) printf("%d",j+1); printf("}"); }
        }
        printf("\n");
    }
}
