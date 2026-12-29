from binary import *
from itertools import combinations
parents=json.load(open('parents.json'))
def variants(G):
    P=list(pairs(G))
    if len(P)<=1:
        yield P;return
    assert len(P)==2
    U=sum(([x,y] for x,y in P),[])
    L=[]
    def product4(x,y):return par(x&(((y&5)<<1)|((y&10)>>1)))
    for x in range(1,16):
        for y in range(x+1,16):
            if y>x^y or not product4(x,y):continue
            a,b,c=[v for v in range(1,16) if not (product4(v,x) or product4(v,y))]
            if a<x:continue
            L.append([(lin(U,x),lin(U,y)),(lin(U,a),lin(U,b))])
    assert len(L)==10
    yield from L
def single(R,n):
    return [[(z,1<<j),(x,1<<(j+n)),(x^z,(1<<j)|(1<<(n+j)))] for j,(x,z) in enumerate(columns(R,n))]
def errors(E,t,i=0):
    if not t:
        yield 0,0;return
    for j in range(i,len(E)-t+1):
        for a,b in errors(E,t-1,j+1):
            for x,y in E[j]:yield x^a,y^b
def lowchild(R,n,d):
    assert d in (5,6)
    E=single(R,n)
    tab={};P=elim(R)
    for t in range(3):
        for a,u in errors(E,t):
            if a in tab:
                v=tab[a]^u
                if red(P,v):return v
            else:tab[a]=u
    if d==6:
        for a,u in errors(E,3):
            if a in tab and red(P,tab[a]^u):return tab[a]^u
    return 0
def attempt(k,T,e,d=None,short=False):
    p=parents[k];N=p['n']
    assert 0<=T<1<<N
    R=list(map(pack,p['S']))
    S=restrict(R,N,low(N)^T)
    m=N-T.bit_count()
    n=m+e
    G=gram(S,m)
    assert len(basis(G))==2*e
    out=dict(parent=k,N=N,deleted=list(bits(T)),added=list(range(m,n)),k=n-len(basis(S)),n=n,rank_defect=2*e,repairs=[])
    d=d or p['d']
    for aux in variants(G):
        Q,nn=repair(S,m,aux)
        assert n==nn and all(not sym(a,b,n) for a in Q for b in Q)
        err=lowchild(Q,n,d)
        if err:
            assert wt(err,n)<d and red(elim(Q),err) and not any(sym(a,err,n) for a in Q)
        else:
            print('PASSED',k,T,e,aux,flush=True)
        info=dict(aux=aux,child=[pauli(v,n) for v in Q],logical=pauli(err,n) if err else None,upper=wt(err,n) if err else None,lower=d if not err else None)
        out['repairs'].append(info)
        if not err or short:break
    return out
def demo():
    for f in sorted(Path('.').glob('*_*_*.json')):
        if not f.name.startswith(('CT','CB')):continue
        doc=json.load(open(f));k,g=f.stem.rsplit('_',1)
        g=int(g);N=parents[k]['n']
        for name,a in doc.items():
            if not a['hits']:continue
            T=a['hits'][0][1]
            trials=[(T,1),(T|(1<<next(bits(low(N)^T))),2)] if name=='one' else [(T,2)] if name=='virtual' else [(T^(T&-T),2)]
            for u,e in trials:
                c=attempt(k,u,e)
                assert c['n']==N-g
                print(k,name,e,c['k'],[r['upper'] for r in c['repairs']],flush=True)
                dump(f'checks/{k}_{N-g}_e{e}_{name}.json',c)
if __name__=='__main__':
    Path('checks').mkdir(exist_ok=True)
    demo()
