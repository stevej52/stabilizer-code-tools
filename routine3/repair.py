from binary import *
from fractions import Fraction as F
from functools import cache

# MAP2-CONX\child.py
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

# MAP2-CONX\bound.py
def lp(t,d):
    # Distance distribution of centralizer projected to T (kernel of syndromes on T).
    X=list(range(d,t+1))
    def K(j,i):
        return sum((-1)**l*3**(j-l)*math.comb(i,l)*math.comb(t-i,j-l) for l in range(j+1))
    M=[list(map(F,[-K(j,i) for i in X]+[int(a==j) for a in range(1,t+1)]+[K(j,0)])) for j in range(1,t+1)]
    v=list(map(F,[-1]*len(X)+[0]*t+[1]))
    piv=list(range(len(X),len(X)+t))
    for it in range(500):
        c=next((i for i,x in enumerate(v[:-1]) if x<0),None)
        if c is None:break
        _,_,z=min((r[-1]/r[c],piv[a],a) for a,r in enumerate(M) if r[c]>0)
        piv[z]=c
        s=[a/M[z][c] for a in M[z]]
        for j,r in enumerate(M+[v]):
            if r[c]:
                q=r[c]
                for h,x in enumerate(s):r[h]-=q*x
        M[z]=s
    else:raise ValueError
    y=v[len(X):-1]
    assert all(a>=0 for a in y)
    assert all(sum(-a*K(j,i) for j,a in enumerate(y,1))>=1 for i in X)
    assert v[-1]==1+sum(a*K(j,0) for j,a in enumerate(y,1))
    return v[-1],y
def veto(t,d,e):
    if t<e:return 'fewer active deleted sites than repair sites'
    if t==e:return ''
    if t<d:return f'active t={t} < pure distance {d}, defect would be {t}'
    if t<=22:
        val,y=lp(t,d)
        if val<1<<(t-e):return f'LP({t},{d})={val} < 2^{t-e} on active sites'
    return ''

# MAP2-CONX\reach.py
def canonical(R):
    E=elim(R)
    for i in sorted(E):E[i]=red({j:v for j,v in E.items() if j<i},E[i])
    return [E[j] for j in sorted(E)]
def coset_checks(Q,n,goal):
    V=Q.copy()
    rng=random.Random(n+604)
    while len(V)<goal:
        S=null([swap(x,n) for x in V],2*n)
        v=lin(S,rng.getrandbits(len(S)))
        if red(elim(V),v):V.append(v)
    assert not any(gram(V,n)) and len(basis(V))==goal
    return V
