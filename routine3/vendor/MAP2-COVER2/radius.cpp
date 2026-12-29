#include <cstdint>
#include <vector>
#include <algorithm>
#include <intrin.h>
// Direct pure checks. Test every two-site syndrome for uniqueness.
// For weight five, split into two and three. A bucket hit compares every bit.
using U=uint64_t;
extern "C" __declspec(dllexport) int six(int n,const U *a){
    unsigned N=1;
    while(N<2u*(1+3*n+9*n*(n-1)/2))N*=2;
    std::vector<U> tab(N,~U(0));
    auto slot=[&](U x){return unsigned(((x*11995408973635179863ULL)>>31)&(N-1));};
    auto insert=[&](U x){
        unsigned s=slot(x);
        while(tab[s]!=~U(0)){
            if(tab[s]==x)return false;
            s=(s+1)&(N-1);
        }
        tab[s]=x;
        return true;
    };
    std::vector<unsigned char> filter(1<<20,0);
    auto index=[](U x){return unsigned((x*11400714819323198485ULL)>>41);};
    insert(0);
    for(int i=0;i<3*n;i++){
        if(!insert(a[i]))return 1;
        for(int j=0;j<(i/3)*3;j++){
            U x=a[i]^a[j];
            if(!insert(x))return 2;
            unsigned u=index(x);
            filter[u>>3]|=1u<<(u&7);
        }
    }
    for(int i=6;i<3*n;i++)for(int j=3;j<(i/3)*3;j++){
        U y=a[i]^a[j];
        for(int k=0;k<(j/3)*3;k++){
            U x=y^a[k];
            unsigned u=index(x);
            if(!(filter[u>>3]&(1u<<(u&7))))continue;
            unsigned s=slot(x);
            while(tab[s]!=~U(0)){
                if(tab[s]==x)return 3;
                s=(s+1)&(N-1);
            }
        }
    }
    return 0;
}
// Exclude all commuting errors through six by exact syndrome tallies.
extern "C" __declspec(dllexport) int seven(int n,int r,const U *a){
    if(r>36||r<1)return 9;
    // Alternative for narrow inputs with many checks: sorted list instead.
    std::vector<U> synd;
    const size_t count=1+3*n+9LL*n*(n-1)/2+27LL*n*(n-1)*(n-2)/6;
    if(count>110000000)return 8;
    synd.reserve(count);
    synd.push_back(0);
    for(int i=0;i<3*n;i++){
        synd.push_back(a[i]);
        for(int j=0;j<(i/3)*3;j++){
            U y=a[i]^a[j];
            synd.push_back(y);
            for(int k=0;k<(j/3)*3;k++)synd.push_back(y^a[k]);
        }
    }
    if(synd.size()!=count)return 7;
    std::sort(synd.begin(),synd.end());
    return std::adjacent_find(synd.begin(),synd.end())==synd.end()?0:1;
}
