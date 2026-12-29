// MAP engine: lengths reachable by Rains shortening (puncture code K) and the real rank of each cut.
// Usage:
//   mapeng cuts  basis.txt rows.txt N lo hi seconds seed keep
//      basis.txt: K basis, one hex word per line (bit j = site j).  rows.txt: "Xhex Zhex" per check row.
//      dim K <= 32: exhaustive Gray enumeration over K (exact weight histogram, lines "H w count"),
//                   rank computed for the first `keep` words of each weight in [lo,hi].
//      dim K  > 32: sampled. ISD on K+<1> (singles, pairs) for low weights, then random walks that
//                   aim at every weight in [lo,hi]. Rank computed for up to `keep` words per weight.
//      Output "W w rank hex" = best (lowest rank) witness found for weight w.
//   mapeng stab rows.txt N maxw
//      Minimum weight of the stabilizer group (Gray enumeration over all 2^m products of the m rows,
//      m <= 34) and the count of elements of weight <= maxw. Output "S minw count_le_maxw".
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <vector>
#include <string>
#include <fstream>
#include <random>
#include <algorithm>
#include <chrono>
using namespace std;
typedef uint64_t U;
int N, Wd;
typedef vector<U> V;
static inline int pc(const V& a){int c=0;for(U x:a)c+=__builtin_popcountll(x);return c;}
static inline void xo(V& a,const V& b){for(int t=0;t<Wd;t++)a[t]^=b[t];}
static inline bool bit(const V& a,int j){return a[j>>6]>>(j&63)&1;}
V parsehex(const string& s){V r(Wd,0);int b=0;
    for(int i=int(s.size())-1;i>=0;i--){int c=s[i];if(c=='x'||c=='X')break;int v=(c<='9')?c-'0':(c|32)-'a'+10;
        for(int q=0;q<4;q++,b++)if(v>>q&1){if(b<N)r[b/64]|=U(1)<<(b%64);}}
    return r;}
void prhex(const V& w){for(int t=Wd-1;t>=0;t--)printf("%016llx",(unsigned long long)w[t]);}
vector<V> RX, RZ;
int projrank(const V& T){
    // rank of the rows restricted to T: vectors (X&T | Z&T) of 2*Wd words
    int m=RX.size();vector<V> M(m,V(2*Wd));
    for(int i=0;i<m;i++)for(int t=0;t<Wd;t++){M[i][t]=RX[i][t]&T[t];M[i][Wd+t]=RZ[i][t]&T[t];}
    int rk=0;int W2=2*Wd;
    for(int col=0;col<W2*64&&rk<m;col++){int w=col>>6;U msk=U(1)<<(col&63);
        int p=-1;for(int i=rk;i<m;i++)if(M[i][w]&msk){p=i;break;}
        if(p<0)continue;swap(M[p],M[rk]);
        for(int i=0;i<m;i++)if(i!=rk&&(M[i][w]&msk))for(int t=0;t<W2;t++)M[i][t]^=M[rk][t];
        rk++;}
    return rk;}
int main(int argc,char**argv){
    string mode=argv[1];
    if(mode=="stab"){
        ifstream rf(argv[2]);N=atoi(argv[3]);int maxw=atoi(argv[4]);Wd=(N+63)/64;string a,b;
        while(rf>>a>>b){RX.push_back(parsehex(a));RZ.push_back(parsehex(b));}
        int m=RX.size();if(m>34){printf("S -1 -1\n");return 0;}
        V x(Wd,0),z(Wd,0);int minw=N+1;unsigned long long cnt=0;
        for(unsigned long long j=1;j<(1ULL<<m);j++){int i=__builtin_ctzll(j);xo(x,RX[i]);xo(z,RZ[i]);
            int c=0;for(int t=0;t<Wd;t++)c+=__builtin_popcountll(x[t]|z[t]);
            if(c<minw)minw=c;if(c<=maxw)cnt++;}
        printf("S %d %llu\n",minw,cnt);return 0;}
    ifstream in(argv[2]);ifstream rf(argv[3]);N=atoi(argv[4]);int lo=atoi(argv[5]),hi=atoi(argv[6]);
    double secs=atof(argv[7]);unsigned seed=atoi(argv[8]);int keep=atoi(argv[9]);
    Wd=(N+63)/64;string s,a,b;vector<V> B;
    while(in>>s)B.push_back(parsehex(s));
    while(rf>>a>>b){RX.push_back(parsehex(a));RZ.push_back(parsehex(b));}
    int k=B.size();
    vector<int> tried(N+1,0),best(N+1,1<<30);vector<V> wit(N+1);
    auto consider=[&](const V& w){int c=pc(w);if(c<lo||c>hi||tried[c]>=keep)return;tried[c]++;
        int r=projrank(w);if(r<best[c]){best[c]=r;wit[c]=w;}};
    auto t0=chrono::steady_clock::now();
    auto el=[&](){return chrono::duration<double>(chrono::steady_clock::now()-t0).count();};
    if(k<=32){
        V w(Wd,0);vector<unsigned long long> hist(N+1,0);hist[0]=1;
        for(unsigned long long j=1;j<(1ULL<<k);j++){int i=__builtin_ctzll(j);xo(w,B[i]);int c=pc(w);hist[c]++;
            if(c>=lo&&c<=hi&&tried[c]<keep)consider(w);}
        for(int c=0;c<=N;c++)if(hist[c])printf("H %d %llu\n",c,hist[c]);
    } else {
        // membership in K
        vector<V> R;vector<int> piv;
        for(auto r:B){for(size_t i=0;i<R.size();i++)if(bit(r,piv[i]))xo(r,R[i]);
            int p=-1;for(int j=0;j<N;j++)if(bit(r,j)){p=j;break;}
            if(p<0)continue;for(size_t i=0;i<R.size();i++)if(bit(R[i],p))xo(R[i],r);R.push_back(r);piv.push_back(p);}
        auto inK=[&](V r){for(size_t i=0;i<R.size();i++)if(bit(r,piv[i]))xo(r,R[i]);return pc(r)==0;};
        V ones(Wd,0);for(int j=0;j<N;j++)ones[j>>6]|=U(1)<<(j&63);
        bool onesK=inK(ones);
        vector<V> G=B;if(!onesK)G.push_back(ones);
        mt19937_64 rng(seed);
        vector<int> order(N);for(int j=0;j<N;j++)order[j]=j;
        vector<V> pool; // low-weight words of K (for walking)
        auto cons2=[&](const V& u){int c=pc(u);
            V v=u; if(!inK(v)){xo(v,ones);if(!inK(v))return;c=N-c;}
            consider(v); if(c<=N/2 && pool.size()<4000) pool.push_back(v);
            if(onesK){V w2=v;xo(w2,ones);consider(w2);}};
        // ISD phase: a third of the time
        long it=0;
        while(el()<secs/3){it++;
            shuffle(order.begin(),order.end(),rng);
            vector<V> M=G;int rk=0;
            for(int jj=0;jj<N&&rk<(int)M.size();jj++){int j=order[jj];
                int p=-1;for(int i=rk;i<(int)M.size();i++)if(bit(M[i],j)){p=i;break;}
                if(p<0)continue;swap(M[p],M[rk]);
                for(int i=0;i<(int)M.size();i++)if(i!=rk&&bit(M[i],j))xo(M[i],M[rk]);
                rk++;}
            M.resize(rk);
            for(int x=0;x<rk;x++){cons2(M[x]);for(int y=x+1;y<rk;y++){V u=M[x];xo(u,M[y]);cons2(u);}}
            if(it==1)for(auto&r:M)if(inK(r))pool.push_back(r);
        }
        for(auto&r:R)pool.push_back(r);
        fprintf(stderr,"isd iterations %ld pool %zu\n",it,pool.size());
        // walk phase: aim at each weight in [lo,hi] that is still missing or tried < keep
        vector<int> targets;for(int c=lo;c<=hi;c++)targets.push_back(c);
        V u=pool[0];
        long steps=0;
        while(el()<secs){
            int tg=targets[rng()%targets.size()];
            if(tried[tg]>=keep){bool all=true;for(int c:targets)if(tried[c]<keep){all=false;break;}if(all)break;continue;}
            // start from the best known word nearest to tg
            int near=-1;for(int d=0;d<=N;d++){if(tg-d>=0&&wit[tg-d].size()){near=tg-d;break;}if(tg+d<=N&&wit[tg+d].size()){near=tg+d;break;}}
            if(near>=0)u=wit[near];else u=pool[rng()%pool.size()];
            for(int st=0;st<400;st++){steps++;
                int cw=pc(u);if(cw==tg){consider(u);break;}
                int bestd=1<<30;V bu;
                for(int q=0;q<48;q++){const V& p=pool[rng()%pool.size()];V v=u;xo(v,p);int c=pc(v);
                    int d=abs(c-tg);if(d<bestd||(d==bestd&&(rng()&1))){bestd=d;bu=v;}}
                if(bestd<=abs(cw-tg)||(rng()%8==0))u=bu;
                consider(u);
            }
        }
        fprintf(stderr,"walk steps %ld\n",steps);
    }
    for(int c=lo;c<=hi;c++)if(wit[c].size()){printf("W %d %d ",c,best[c]);prhex(wit[c]);printf(" %d\n",tried[c]);}
    return 0;
}
