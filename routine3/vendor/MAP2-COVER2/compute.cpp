#include <cstdint>
#include <intrin.h>
#include <algorithm>
using U=uint64_t;
#define API extern "C" __declspec(dllexport)
template<int L> struct Bits {
    U a[L];
    __forceinline Bits operator^(const Bits &b) const {
        Bits c;
        for(int i=0;i<L;i++)c.a[i]=a[i]^b.a[i];
        return c;
    }
    __forceinline int weight() const{
        int n=0;
        for(int i=0;i<L;i++)n+=int(__popcnt64(a[i]));
        return n;
    }
};
template<int L> struct Masks {
    Bits<L> *out;
    U *counts;
    __forceinline void visit(const Bits<L>& x) {
        int w=x.weight();
        if(counts[w]++==0)out[w]=x;
    }
    void sums(const Bits<L>* a,int n,int l,Bits<L> x){
        if(l==1){
            for(int i=0;i<n;i++)visit(x^a[i]);
            return;
        }
        for(int i=l-1;i<n;i++)sums(a,i,l-1,x^a[i]);
    }
    Bits<L> chunk[256];
    void recur(const Bits<L>* a,int n,Bits<L> x){
        if(!n){
            for(int i=0;i<256;i++)visit(x^chunk[i]);
            return;
        }
        recur(a,n-1,x);recur(a,n-1,x^a[n-1]);
    }
    void all(const Bits<L>* a,int n,Bits<L> x){
        int k=std::min(n,8);
        for(int i=0;i<k;i++)for(int j=0;j<(1<<i);j++)chunk[j+(1<<i)]=chunk[j]^a[i];
        if(n>=8)recur(a+8,n-8,x);
        else for(int j=0;j<(1<<k);j++)visit(chunk[j]);
    }
};
template<int L> void scan(const U *rows,int m,int level,U*out,U*counts){
    Masks<L> h{(Bits<L>*)out,counts};
    auto p=(const Bits<L>*)rows;
    if(level<0)h.all(p,m-1,{});
    else if(level==0)h.visit({});
    else h.sums(p,m,level,{});
}
#define CASE(W) case W: scan<W>(rows,m,level,out,counts); break
API void masks(int L,const U*rows,int m,int level,U*out,U*counts){
    switch(L){CASE(1);CASE(2);CASE(3);CASE(4);CASE(5);CASE(6);CASE(7);CASE(8);}
}
#undef CASE
template<int L>struct Stab{
    U x[L],z[L];
    __forceinline Stab operator^(const Stab& b)const{
        Stab t;
        for(int i=0;i<L;i++){t.x[i]=x[i]^b.x[i];t.z[i]=z[i]^b.z[i];}
        return t;
    }
    __forceinline int weight() const{
        int n=0;
        for(int i=0;i<L;i++)n+=int(__popcnt64(x[i]|z[i]));
        return n;
    }
};
template<int L> void enumerate(const Stab<L>*a,int n,Stab<L> x,U*hist,const Stab<L>*block,int count){
    if(n==0){
        for(int i=0;i<count;i++)hist[(x^block[i]).weight()]++;
        return;
    }
    enumerate(a,n-1,x,hist,block,count);
    enumerate(a,n-1,x^a[n-1],hist,block,count);
}
template<int L> void mac(const U *p,int n,U *hist){
    const auto a=(const Stab<L>*)p;
    Stab<L> block[256]={};
    int l=std::min(8,n);
    for(int i=0;i<l;i++)for(int j=0;j<(1<<i);j++)block[j+(1<<i)]=block[j]^a[i];
    enumerate(a+l,n-l,{},hist,block,1<<l);
}
#define CASE(W) case W: mac<W>(rows,m,hist); break
API void stabilizers(int L,const U *rows,int m,U*hist){
    switch(L){CASE(1);CASE(2);CASE(3);CASE(4);CASE(5);CASE(6);CASE(7);CASE(8);}
}
#undef CASE
