from six import *
from family import matrix,subset
def small(k):
    ax=Axis(k);a,b=ax.a,ax.b
    X=ax.R[:8]
    assert len(set(ax.X))==128 and low(128) in span(X)
    A=basis(x&y for x in X for y in X)
    assert len(A)==29
    P=[u for i,u in ax.mv.items() if i<128]
    # If all cubic moments vanish, the word is in RM(3,7) by self-duality.
    H=basis(x&y for x in X for y in A)
    assert len(H)==64 and all(not par(u&v) for u in H for v in H)
    L=basis(sum(par(z&x&y)<<(i*29+j) for i,x in enumerate(X) for j,y in enumerate(A)) for z in P)
    assert all(len(basis((v>>(i*29))&low(29) for i in range(8)))==7 for v in span(L) if v)
    print(k,'AB dimensions',len(P),len(L),flush=True)
    assert len(basis(u^lin(ax.J,u)^(1<<i) for i,u in enumerate(ax.J)))==7
    one,two,alt=ax.mclasses()
    assert set(one)==set(ax.X) and len(two)==8128 and len(alt)==2667
    v1=0
    for x in one:
        M=outer(x,x,8)
        for V in ax.vchoices([x],M):
            y=(V>>(7*next(bits(x))))&127
            z=sum(par(j&y)<<i for i,j in enumerate(ax.J))
            if liftkey(ax,M,V,wedge(y,z,b)) is not None:
                assert (x,y) in zip(ax.X,ax.Y)
                v1+=1
    assert v1==128
    if k=='CT128_105':
        assert not list(ax.rank1V())
        for x,y in two:assert len(list(ax.vchoices([x,y],outer(x,x,8)^outer(y,y,8))))==1
        for x,y in alt:assert not list(ax.vchoices([x,y],outer(x,y,8)^outer(y,x,8)))
        assert len(basis(A+[v&low(128) for v in ax.R]))==29
    print(k,'M classes',len(one),len(two),len(alt),flush=True)
def padding():
    for c in ['CB','CT']:
        base=c+'128_105'
        for k in [c+'128_104',c+'128_103']:subset(base,k)
        for k in [c+'129_105',c+'130_105']+(['CB129_104'] if c=='CB' else []):
            R=matrix(k);n=parents[k]['n']
            mask=sum(1<<i for i,v in enumerate(columns(R,n)) if len(basis(v))==2)
            A=restrict(R,n,mask)
            assert mask.bit_count()==128 and len(basis(A+matrix(base)))==len(basis(A))
    for k,z in [('CT88_56','CT86_56'),('CT226_182','CT224_182')]:
        R=matrix(k);n=parents[k]['n']
        mask=sum(1<<i for i,v in enumerate(columns(R,n)) if len(basis(v))==2)
        assert parents[z]['gf4'] and len(basis(restrict(R,n,mask)+matrix(z)))==len(matrix(z))
    subset('CT86_64','CT86_63')
    S=sum(1<<(i-1) for i in [34,50,73,78,105,108,110,112,113,125,137,140,143,144,147,157,158,160,168,176,179,182,208,211,214,217,240,243,246,249,252,256])
    assert len(basis(matrix('CT224_182')+restrict(matrix('CT256_214'),256,low(256)^S)))==42
    assert not any(gram(restrict(matrix('CT256_214'),256,low(256)^S),224))
    for n,k in [(155,135),(164,144)]:
        h=matrix(f'Volokitin{n}_{k}')
        s=matrix(f'Volokitin{n+1}_{k}')
        assert len(basis(h+restrict(s,n+1,low(n))))==20
        subset(f'Volokitin{n}_{k}',f'Volokitin{n}_{k-1}')
if __name__=='__main__':
    padding()
    small('CT128_105');small('CB128_105')
    print('OK')
