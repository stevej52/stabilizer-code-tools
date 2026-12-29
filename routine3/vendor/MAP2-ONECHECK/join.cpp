// List all zero syndromes, through requested maximum. Site words use ten bits.
#define NOMINMAX
#include <windows.h>
#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <algorithm>
#include <cstdint>
#include <cassert>
using namespace std;
using U=uint64_t;using I=uint32_t;
int n,w,q,half;
U s[256][4];
struct Item{U key,bits;};
vector<Item> pool;
vector<I> linkp,head;
size_t mask;
U sent,queries;
ofstream out;
inline I bucket(U x){return I(((x*0x9e3779b97f4a7c15ULL)>>32)&mask);}
inline void writepair(U a,U b){
    out.write((const char*)&a,8);out.write((const char*)&b,8);
    ++sent;assert(sent<=30000000);
}
inline int cnt(U z){unsigned long bit;return z?(_BitScanReverse64(&bit,z),int(bit/10)+1):0;}
template<class F> void each(int start,int stop,int len,U val,U word,F &f){
    if(len==0){f(val,word);return;}
    for(int i=start;i<=stop-len;++i)
        for(int c=1;c<=q;++c)each(i+1,stop,len-1,val^s[i][c],(word<<10)|(4*i+c),f);
}
U choose(int a,int b){U z=1;for(int i=1;i<=b;++i)z=z*(a+1-i)*q/i;return z;}
void init(U vol){
    assert(vol<620000000);
    size_t z=4;while(z<vol)z*=2;
    mask=z-1;head.assign(z,0);pool.reserve(vol+1);linkp.reserve(vol+1);
    pool.push_back({});linkp.push_back(0);
}
void insertkey(U key,U word){
    auto &h=head[bucket(key)];linkp.push_back(h);h=I(pool.size());pool.push_back({key,word});
}
void all(){
    U vol=0;for(int i=1;i<=w/2;i++)vol+=choose(n,i);
    init(vol);
    for(int a=1;a<=w/2;a++){
        auto record=[a](U key,U word){
            if(a==1&&!key)writepair(0,word);
            int first=int((word>>(10*(a-1)))>>2);
            for(I j=head[bucket(key)];j;j=linkp[j]){
                if(pool[j].key!=key)continue;
                U x=pool[j].bits;
                if(int((x&1023)>>2)<first&&cnt(x)>=a-1)writepair(x,word);
            }
            insertkey(key,word);
        };
        each(0,n,a,0,0,record);
    }
    assert(pool.size()==vol+1);
    if(w&1){
        for(int part=0;part<=1;++part){
            auto finalword=[part](U key,U word){
                ++queries;
                if(w==1){if(!key)writepair(0,word);return;}
                int last=int((word&1023)>>2);
                for(I j=head[bucket(key)];j;j=linkp[j]){
                    if(pool[j].key!=key)continue;
                    U x=pool[j].bits;
                    if(cnt(x)!=w/2)continue;
                    bool ok=true;
                    for(U y=x;y;y>>=10){
                        int i=int((y&1023)>>2);
                        if((i>=half)==part&&i<=last){ok=false;break;}
                    }
                    if(ok)writepair(x,word);
                }
            };
            each(part?half:0,part?n:half,w/2+1,0,0,finalword);
        }
        assert(queries==choose(half,w/2+1)+choose(n-half,w/2+1));
    }
}
// Given candidate sets A in one binary component, enumerate B. Positions in
// A are tried explicitly. The syndrome of the remaining B is the hash key.
// Column 1 supplies A, column 2 supplies B. A is no larger than B or A+B.
struct Target{U a,b;};
vector<Target> cand;
U aa[256];
void mixed(const string& file,int lo,int hi,int first,int last){
    ifstream in(file,ios::binary);assert(in);
    U x,y;
    while(in.read((char*)&x,8)){
        in.read((char*)&y,8);assert(in);
        int m=cnt(x)+cnt(y);
        if(m<lo||m>hi)continue;
        U a=0,base=0;
        for(U z:{x,y})for(;z;z>>=10){
            int i=(z&1023)>>2;
            a=(a<<8)|i;base^=aa[i];
        }
        cand.push_back({a,base});
    }
    assert(lo==hi);
    int m=lo;
    for(int outside=first;outside<=last;outside++){
        vector<unsigned> masks;
        for(unsigned t=0;t<(1u<<m);t++){
            int b=__popcnt(t);
            if(b+outside>=m&&m-b+outside>=m)masks.push_back(t);
        }
        if(masks.empty()||cand.empty())continue;
        U size=cand.size()*masks.size();
        pool.clear();linkp.clear();init(size);
        for(size_t k=0;k<cand.size();++k){
            U tmp=cand[k].a,z[8];
            for(int i=0;i<m;i++,tmp>>=8)z[i]=s[tmp&255][1];
            for(unsigned t:masks){
                U key=cand[k].b;
                for(int i=0;i<m;i++)if((t>>i)&1)key^=z[i];
                insertkey(key,(k<<8)|t);
            }
        }
        vector<unsigned char> bloom(1<<23);
        for(size_t j=1;j<pool.size();j++)bloom[(pool[j].key*0x9e3779b97f4a7c15ULL)>>41]=1;
        auto findit=[m,&bloom,outside](U key,U word){
            ++queries;
            if(!bloom[(key*0x9e3779b97f4a7c15ULL)>>41])return;
            for(I j=head[bucket(key)];j;j=linkp[j]){
                if(pool[j].key!=key)continue;
                U id=pool[j].bits;
                U a=cand[id>>8].a;
                bool ok=true;
                for(U u=word;u;u>>=10)for(int t=0;t<m;t++)
                    if(((u&1023)>>2)==((a>>(8*t))&255))ok=false;
                if(ok){
                    if(outside==6)writepair(a|((id&255)<<48),word);
                    else writepair(a,(word<<8)|(id&255));
                }
            }
        };
        assert(outside<=5||(outside==6&&m<=6));
        each(0,n,outside,0,0,findit);
    }
}
int main(int argc,char** argv){
    assert(SetPriorityClass(GetCurrentProcess(),BELOW_NORMAL_PRIORITY_CLASS));
    assert(argc>=2);out.open(argv[1],ios::binary);assert(out);
    assert(cin>>n>>w>>q);half=n/2;assert(n>0&&n<=256&&w>=1&&w<=12&&(q==1||q==3));
    for(int i=0;i<n;i++)for(int c=1;c<=q;c++)assert(cin>>s[i][c]);
    if(argc==2)all();
    else if(argc==3 && string(argv[2])=="circle"){
        assert(w==8&&!(n&1));
        auto vol=n*q*choose(half-1,3);init(vol);
        for(int i=0;i<n;i++)for(int j=i+1;j<i+half;j++)
        for(int k=j+1;k<i+half;k++)for(int l=k+1;l<i+half;l++)
        for(int a=1;a<=q;a++)for(int b=1;b<=q;b++)for(int c=1;c<=q;c++)for(int d=1;d<=q;d++){
            U key=s[i][a]^s[j%n][b]^s[k%n][c]^s[l%n][d];
            U x=(U(4*i+a)<<30)|(U(4*(j%n)+b)<<20)|(U(4*(k%n)+c)<<10)|(4*(l%n)+d);
            for(I p=head[bucket(key)];p;p=linkp[p]){
                if(pool[p].key!=key)continue;
                U y=pool[p].bits;
                bool ok=true;
                for(U u=x;u;u>>=10)for(U t=y;t;t>>=10)if(((u^t)&1020)==0)ok=false;
                if(ok)writepair(x,y);
            }
            insertkey(key,x);
        }
        assert(pool.size()==vol+1);
    }
    else{
        assert(argc==7&&q==1);
        for(int i=0;i<n;i++)assert(cin>>aa[i]);
        mixed(argv[2],stoi(argv[3]),stoi(argv[4]),stoi(argv[5]),stoi(argv[6]));
    }
    out.close();assert(out);cout<<pool.size()<<" "<<queries<<" "<<sent<<endl;
}
