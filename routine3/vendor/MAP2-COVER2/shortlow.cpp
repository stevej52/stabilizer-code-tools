#include <vector>
#include <cstdint>
using U=uint64_t;
extern "C" __declspec(dllexport) int test(int n,int d,const U*a){
    unsigned N=1;
    while(N<2u*(1+3*n+(d>=5?9*n*(n-1)/2:0)))N*=2;
    std::vector<U> tab(N,~U(0));
    auto test=[&](U x,bool write){
        unsigned s=unsigned(((x*11995408973635179863ULL)>>31)&(N-1));
        while(tab[s]!=~U(0)){
            if(tab[s]==x)return false;
            s=(s+1)&(N-1);
        }
        if(write)tab[s]=x;
        return true;
    };
    test(0,true);
    for(int i=0;i<3*n;i++)if(!test(a[i],true))return 1;
    if(d==3)return 0;
    for(int i=0;i<3*n;i++)for(int j=0;j<(i/3)*3;j++)if(!test(a[i]^a[j],d==5))return 2;
    return 0;
}
