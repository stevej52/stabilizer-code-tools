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

inline I bucket(U x){return I(((x*0x9e3779b97f4a7c15ULL)>>32)&mask);}

U *output;
U capacity;
struct Saturated{};
inline void writepair(U a,U b) {
    if (sent>=capacity) throw Saturated{};
    output[2*sent]=a;
    output[2*sent+1]=b;
    ++sent;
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

extern "C" __declspec(dllexport) int short_words(int N, int W, const U* columns,
                                                 U cap, U* pairs, U* info){
    if(N<1 || N>256 || W<1 || W>8 || W>N || cap>200000) return 9;
    n=N; w=W; q=3; half=n/2; sent=queries=0; output=pairs; capacity=cap;
    U vol=0;
    for(int i=1;i<=w/2;++i) vol+=choose(n,i);
    if(vol>26000000) return 8;
    for(int i=0;i<n;++i) for(int a=1;a<=q;++a) s[i][a]=columns[3*i+a-1];
    int result=0;
    try { all(); }
    catch(const Saturated&) { result=1; }
    catch(...) { result=7; }
    info[0]=sent; info[1]=queries; info[2]=pool.size();
    vector<Item>().swap(pool);
    vector<I>().swap(head);
    vector<I>().swap(linkp);
    output=nullptr;
    return result;
}
