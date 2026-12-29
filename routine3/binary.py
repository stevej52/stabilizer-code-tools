"""Small exact binary linear algebra. Pauli X at bit i, Z at bit n+i."""
from pathlib import Path
from itertools import combinations,product
from functools import reduce
from operator import xor
import csv, json, hashlib, random, math
root=Path(__file__).resolve().parent.parent
prev=root/'MAP2-SHORTEN2-B'
import os
mp=Path(os.environ.get('ROUTINE3_MAP_DIR', str(Path(__file__).resolve().parent/'map')))
def readcsv(f):
    with open(f,encoding='utf-8-sig',newline='') as h:return list(csv.DictReader(h))
def digest(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def dump(f,obj):Path(f).write_text(json.dumps(obj,indent=1)+'\n',encoding='utf-8')
def bits(x):
    while x:
        b=x&-x
        yield b.bit_length()-1
        x^=b
def low(n):return (1<<n)-1
def lin(b,x):return reduce(xor,(b[i] for i in bits(x)),0)
def par(x):return x.bit_count()&1
def elim(rows):
    p={}
    for v in rows:
        while v:
            i=v.bit_length()-1
            if i not in p:
                p[i]=v
                break
            v^=p[i]
    return p
def red(p,v):
    for i in sorted(p,reverse=True):
        if (v>>i)&1:v^=p[i]
    return v
def basis(rows):return list(elim(rows).values())
def null(rows,n):
    p=elim(rows)
    piv=sorted(p)
    out=[]
    for i in range(n):
        if i not in p:
            v=1<<i
            for j in piv:
                if par(p[j]&v):v|=1<<j
            out.append(v)
    return out
def span(b):
    v=0
    yield v
    for i in range(1,1<<len(b)):
        v^=b[(i&-i).bit_length()-1]
        yield v
def pack(s):
    n=len(s)
    assert set(s)<=set("IXZY")
    return sum((1<<i)*(int(c in 'XY')+(int(c in 'ZY')<<n)) for i,c in enumerate(s))
def pauli(v,n):return ''.join("IXZY"[((v>>i)&1)+2*((v>>(n+i))&1)] for i in range(n))
def wt(v,n):return ((v|(v>>n))&low(n)).bit_count()
def swap(v,n):return ((v&low(n))<<n)|(v>>n)
def sym(x,y,n):return par(x&swap(y,n))
def gram(rows,n):return [sum(sym(a,b,n)<<j for j,b in enumerate(rows)) for a in rows]
def patterns(rows,n):
    return [((a&(b>>n))^(b&(a>>n)))&low(n) for i,a in enumerate(rows) for b in rows[:i]]
def columns(rows,n):
    return [(sum(((a>>i)&1)<<j for j,a in enumerate(rows)),sum(((a>>(n+i))&1)<<j for j,a in enumerate(rows))) for i in range(n)]
def restrict(rows,n,T):
    sites=list(bits(T))
    return [pack(''.join(s[i] for i in sites)) for s in map(lambda v:pauli(v,n),rows)]
def pairs(G):
    G=G.copy()
    while any(G):
        i=next(k for k,v in enumerate(G) if v)
        j=next(bits(G[i]))
        u,v=G[i],G[j]
        for k in bits(v):G[k]^=u
        for k in bits(u):G[k]^=v
        yield u,v
def repair(rows,n,aux=None):
    P=list(pairs(gram(rows,n))) if aux is None else aux
    m=n+len(P)
    out=[(a&low(n))|((a>>n)<<m) for a in rows]
    for j,(x,z) in enumerate(P):
        for i in bits(x):out[i]|=1<<(n+j)
        for i in bits(z):out[i]|=1<<(m+n+j)
    assert not any(gram(out,m)) and len(basis(rows))==len(basis(out))
    return out,m
def random_iso(n,r,seed):
    rng=random.Random(seed)
    R=[]
    for j in range(r):
        ker=null([swap(a,n) for a in R],2*n)
        while True:
            a=lin(ker,rng.getrandbits(len(ker)))
            if red(elim(R),a):break
        R.append(a)
    assert not any(gram(R,n)) and len(basis(R))==r
    return R
def check5(R,n):
    assert not any(gram(R,n))
    T={0:0}
    E=[]
    P=elim(R)
    def insert(s,v):
        if s in T:
            diff=v^T[s]
            if red(P,diff):return diff
        else:T[s]=v
    for i,(x,z) in enumerate(columns(R,n)):
        L=[(z,1<<i),(x,1<<(i+n)),(x^z,(1<<i)|(1<<(i+n)))]
        for s,v in L:
            diff=insert(s,v)
            if diff:return dict(logical=pauli(diff,n),upper=wt(diff,n))
            for t,u in E:
                diff=insert(s^t,v^u)
                if diff:return dict(logical=pauli(diff,n),upper=wt(diff,n))
        E+=L
    ans=dict(through2=len(T),lower=5,pure=len(T)==1+3*n+9*math.comb(n,2))
    for (s,v),(t,u),(r,w) in combinations(E,3):
        y=s^t^r
        if y in T:
            diff=T[y]^v^u^w
            if red(P,diff):
                assert wt(diff,n)==5 and all(not sym(diff,a,n) for a in R)
                return dict(**ans,upper=5,logical=pauli(diff,n))
    return dict(**ans,lower6=True)
