// Exhaustive evaluation of MAP2-CONX points.py's quadratic coset map.
// One binary plane for each projective GF(4) point, low nonzero digit = 1.
#include <cstdint>
#include <intrin.h>
#include <vector>
using U=uint64_t;
struct Word {
    U a[4];
    Word operator^(const Word& y)const{
        return {a[0]^y.a[0],a[1]^y.a[1],a[2]^y.a[2],a[3]^y.a[3]};
    }
    int wt()const{
        return int(__popcnt64(a[0])+__popcnt64(a[1])+__popcnt64(a[2])+__popcnt64(a[3]));
    }
};
static int first(unsigned v){
    unsigned long i;
    _BitScanForward(&i,v);
    return int(i);
}
static bool normal(unsigned x){
    return x && !(first(x)&1) && !((x>>(first(x)+1))&1);
}
extern "C" __declspec(dllexport) U count_points(const Word *table,U *counts,U *examples){
    // q(x) = sum q(e_i) x_i + sum B(e_i,e_j) x_i x_j.
    const Word *b=table+32;
    auto value=[&](unsigned v){
        Word q{};
        while(v){
            int i=first(v);
            v&=v-1;
            q=q^table[i];
            for(unsigned w=v;w;w&=w-1)q=q^b[32*i+first(w)];
        }
        return q;
    };
    std::vector<unsigned> lo;
    std::vector<Word> V;
    for(unsigned i=1;i<65536;i++)if(normal(i)){
        lo.push_back(i);
        V.push_back(value(i));
    }
    auto save=[&](unsigned v,const Word& q){
        int w=q.wt();
        if(!counts[w]++)examples[w]=v;
    };
    U checked=0;
    for(unsigned h=0;h<65536;h++){
        Word q=value(h<<16);
        if(normal(h)){save(h<<16,q);++checked;}
        Word mixed[16]={};
        for(unsigned w=h;w;w&=w-1){
            int i=first(w)+16;
            for(int j=0;j<16;j++)mixed[j]=mixed[j]^b[i*32+j];
        }
        Word a[256],c[256];a[0]=q;c[0]=Word{};
        for(unsigned i=1;i<256;i++){
            a[i]=a[i&(i-1)]^mixed[first(i)];
            c[i]=c[i&(i-1)]^mixed[8+first(i)];
        }
        for(size_t j=0;j<lo.size();j++){
            unsigned l=lo[j];
            save((h<<16)|l,V[j]^a[l&255]^c[l>>8]);
        }
        checked+=lo.size();
    }
    return checked;
}
