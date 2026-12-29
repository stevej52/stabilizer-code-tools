// Read-only check of the saved quadratic parity witnesses.
// Work one error at a time, independently of the elimination.
#define NOMINMAX
#include <windows.h>
#include <cstdint>
#include <cassert>
#include <fstream>
#include <iostream>
#include <algorithm>
#include <vector>
#include <string>
using namespace std;
using U=uint64_t;
using Byte=unsigned char;
void check(const string& base){
    bool comm=base.size()>5 && base.substr(base.size()-5)=="_comm";
    ifstream f(base+".coords",ios::binary),g(base+".labels",ios::binary);
    int k=0,L=0;
    assert(f.read((char*)&k,4)&&f.read((char*)&L,4));
    assert(k>0 && k<500 && L>0 && L<120001);
    int m=k*(k+1)/2, N=L-int(comm);
    vector<U> tag(L),sums(m);
    assert(g.read((char*)tag.data(),8*L)&&g.peek()==EOF);
    U goal=0;
    for(int i=0;i<L;i++){
        Byte data[64];int ids[512],len=0;
        assert(f.read((char*)data,(k+7)/8));
        for(int j=0;j<k;j++)if(data[j/8]&(1<<(j%8)))ids[len++]=j;
        if(i>=N){assert(len==0);continue;}
        assert(len);
        goal^=tag[i];
        for(int j=0;j<len;j++){
            U *r=sums.data()+ids[j]*(ids[j]+1)/2;
            for(int t=0;t<=j;t++)r[ids[t]]^=tag[i];
        }
    }
    if(comm){
        assert(goal);
        for(int i=0;i<m;i++){
            int x=f.get();assert(x==0||x==1);
            if(x)sums[i]^=tag.back();
        }
    }else assert(!goal);
    assert(f.peek()==EOF);
    for(U x:sums)assert(!x);
    // For a nonzero target reject even repetitions. For zero require
    // distinct nonzero labels and rule out a pair sum equal to a third.
    tag.resize(N);
    sort(tag.begin(),tag.end());
    if(!comm)assert(adjacent_find(tag.begin(),tag.end())==tag.end());
    // A 22-bit filter skips empty buckets. Use exact 64-bit comparisons.
    vector<U> occupied(1<<16);
    vector<int> first(1<<22,-1),nextIndex(N);
    for(int i=0;i<N;i++){
        U x=tag[i];
        assert(x!=goal);
        nextIndex[i]=first[x>>42];
        first[x>>42]=i;
        occupied[x>>48]|=U(1)<<((x>>42)&63);
    }
    for(int i=0;i<N;i++){
        U y=goal^tag[i];
        for(int j=0;j<i;j++){
            U want=y^tag[j];assert(want);
            if((occupied[want>>48]>>((want>>42)&63))&1)
                for(int t=first[want>>42];t>=0;t=nextIndex[t])assert(tag[t]!=want);
        }
    }
    cout<<base<<" verified "<<m<<" features, "<<N<<" labels"<<endl;
}
int main(int argc, char **argv){
    assert(SetPriorityClass(GetCurrentProcess(),BELOW_NORMAL_PRIORITY_CLASS));
    assert(argc>1);
    for(int i=1;i<argc;i++)check(argv[i]);
}
