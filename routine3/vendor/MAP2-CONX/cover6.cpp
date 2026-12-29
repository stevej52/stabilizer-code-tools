// List binary six-site patterns with zero A syndrome, tally all extra syndromes.
#include <cstdio>
#include <algorithm>
#include <array>
#include <vector>
#include <cassert>
using namespace std;
struct Triple{int i,j,k;};
int X[255],Y[3][255];
int count6[2048],count5[2048],deg[2048][255],d5[2048][255];
vector<Triple> rows[65536];
int main(){
    int b;
    assert(scanf("%d",&b)==1);
    for(int i=0;i<255;i++)assert(scanf("%d%d%d%d",&X[i],&Y[0][i],&Y[1][i],&Y[2][i])==4);
    for(int i=0;i<255;i++)for(int j=i+1;j<255;j++)for(int k=j+1;k<255;k++)
        rows[X[i]^X[j]^X[k]].push_back({i,j,k});
    for(int i=0;i<255;i++)for(int j=i+1;j<255;j++){
        for(int k=j;k<255;k++){
            int s=X[i]^X[j]^(k==j?0:X[k]);
            for(auto t:rows[s]){
                if(t.i<=k)continue;
                int cells[6]={i,j,t.i,t.j,t.k,k};
                int l=5+(j!=k);
                for(int axis=0;axis<3;axis++){
                    int z=0;for(int r=0;r<l;r++)z^=Y[axis][cells[r]];
                    (l==5?count5:count6)[z]++;
                    auto D=l==5?d5[z]:deg[z];
                    for(int r=0;r<l;r++)D[cells[r]]++;
                }
            }
        }
    }
    for(int v=0;v<(1<<b);v++){
        printf("%d %d %d",v,count5[v],count6[v]);
        for(int i=0;i<255;i++)printf(" %d",d5[v][i]+deg[v][i]);
        printf("\n");
    }
}
