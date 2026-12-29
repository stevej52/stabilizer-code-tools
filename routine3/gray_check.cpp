// Independent traversal of all normalized vectors. On each Gray edge use
// the first difference of a quadratic function with a different free site.
#include <intrin.h>
#include <cstdint>
using U=uint64_t;
struct W {
    U v[4];
    W operator^(const W& b)const{
        return {v[0]^b.v[0],v[1]^b.v[1],v[2]^b.v[2],v[3]^b.v[3]};
    }
    int weight()const{
        return int(__popcnt64(v[0])+__popcnt64(v[1])+__popcnt64(v[2])+__popcnt64(v[3]));
    }
};
static W difference[32][4][256];
extern "C" __declspec(dllexport) void verify_points(const W* data,U* result){
    for(int i=0;i<32;i++)for(int byte=0;byte<4;byte++){
        W* table=difference[i][byte];
        table[0]=(byte==0)?data[i]:W{};
        for(int b=0;b<8;b++)for(int j=0;j<(1<<b);j++)
            table[j+(1<<b)]=table[j]^data[32+32*i+8*byte+b];
    }
    for(int p=0;p<=30;p+=2){
        unsigned value=1u<<p;
        W q=data[p];
        result[q.weight()]++;
        for(unsigned k=1;k<(1u<<(30-p));k++){
            unsigned long bit;
            _BitScanForward(&bit,k);
            bit+=p+2;
            auto D=difference[bit];
            q=q^D[0][value&255]^D[1][(value>>8)&255]^D[2][(value>>16)&255]^D[3][value>>24];
            value^=1u<<bit;
            result[q.weight()]++;
        }
    }
}
