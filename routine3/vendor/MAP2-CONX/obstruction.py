from gal_bounds import *
from itertools import accumulate
def loadtable(k):
    ax=Axis(k)
    def form(y,z):return f'{y} {z} {y^z}'
    inp='\n'.join([str(ax.b)]+[f'{x} {form(y,z)}' for x,y,z in zip(ax.X,ax.Y,ax.Z)])+'\n'
    lines=subprocess.check_output(['cover6.exe'],input=inp.encode()).decode().splitlines()
    T={}
    for s in lines:
        j,c5,c6,*D=map(int,s.split())
        assert sum(D)==5*c5+6*c6
        T[j]=(c5+c6,D)
    assert not T[0][0] and len(T)==1<<ax.b
    return ax,T
def guarantee(T,V):
    N=sum(T[v][0] for v in V)
    counts=sorted(map(sum,zip(*(T[v][1] for v in V))),reverse=True)
    if not N:return -1
    return next(i for i,v in enumerate(accumulate(counts)) if v>=N)
def make(k):
    ax,T=loadtable(k)
    print(k,'single',collections.Counter(guarantee(T,[v]) for v in T if v),flush=True)
    # Every nonzero auxiliary syndrome in D. Test all triples in a plane
    # simultaneously. Summing degrees over the family is valid with multiplicities.
    summary={}
    W=[w for w,m in ax.wfree]
    b=ax.b
    for w in span(W):
        if Wrank(w,b) not in (2,4):continue
        S=list(span(basis((w>>(b*i))&low(b) for i in range(b))))[1:]
        g=gram_from_w(w,b)
        if len(S)==3:
            h=guarantee(T,S)
        else:
            from child import variants
            # For each non-degenerate split one new-site error can
            # have any syndrome in either of the resulting two planes.
            h=min(guarantee(T,[u for x,y in P for u in (x,y,x^y)]) for P in variants(g))
        summary[w]=h
    print(k,'plane',collections.Counter(summary.values()),flush=True)
    dump(f'obstruction{k}.json',dict(guarantees=summary,individual={v:guarantee(T,[v]) for v in T if v}))
def gram_from_w(w,b):return [(w>>(b*i))&low(b) for i in range(b)]
if __name__=='__main__':
    for k in sys.argv[1:]:make(k)
