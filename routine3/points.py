from binary import *
import collections
parents={}
def wedge(x,z):
    r=0
    for i in bits(x):r^=(z&low(i))<<(i*(i-1)//2)
    for i in bits(z):r^=(x&low(i))<<(i*(i-1)//2)
    return r
def minus(x):return x&-x
class Points:
    def __init__(self,key,block):
        p=parents[key];n=p['n']
        R=list(map(pack,p['S']))
        def J(v):return (v>>n)|(((v&low(n))^(v>>n))<<n)
        r=len(R);assert r%2==0
        V=[]
        for v in R:
            if red(elim(V),v):V.extend((v,J(v)))
        assert len(V)==r and len(basis(V+R))==r
        self.R=V
        mask=low(r)//3
        self.twist=lambda x:((x>>1)&mask)|(((x^(x>>1))&mask)<<1)
        self.n,self.r,self.key=n,r,key
        C=columns(V,n)
        assert all(z==self.twist(x) for x,z in C)
        self.C=C
        self.S=[wedge(x,z) for x,z in C]
        P=elim((v<<n)|(1<<i) for i,v in enumerate(self.S))
        self.K=[x for j,x in P.items() if j<n]
        assert len(self.K)==p['dim']
        assert block==1 or n%block==0
        self.b=block
        rows=elim((x<<r)|(1<<i) for i,x in enumerate(V))
        def rot(y):
            return sum(((((y>>i)&low(block))<<1&low(block))|((y>>(i+block-1))&1))<<i for i in range(0,n,block))
        W=[red(rows,(rot(v)|(rot(v>>n)<<n))<<r) for v in V]
        assert all(a<1<<r for a in W)
        self.rot=[sum(par((1<<j)&v)<<i for i,v in enumerate(W)) for j in range(r)]
        self.bases=[]
        # Polarize q(x)=x wedge Jx, then build small tables.
        def q(v):return red(P,wedge(v,self.twist(v))<<n)
        diag=[q(1<<j) for j in range(r)]
        cross=[[q((1<<i)^(1<<j))^diag[i]^diag[j] for j in range(r)] for i in range(r)]
        self.cross=cross
        self.diag=diag
    def it(self):
        # Representatives of one-dimensional GF4 subspaces. First nonzero digit 1.
        r=self.r
        for i in range(0,r,2):
            for j in range(0,1<<(r-i-2)):
                yield (1<<i)|(j<<(i+2))
    def cyclic(self):
        seen=set()
        J=self.twist
        for v in self.it():
            if v in seen:continue
            yield v
            q=v
            for j in range(self.b):
                for z in (q,J(q),q^J(q)):
                    if (minus(z).bit_length()&1) and not z&(minus(z)<<1):seen.add(z)
                q=lin(self.rot,q)
            assert q==v
        assert len(seen)==low(self.r)//3
    def coset(self,x):
        v=0
        while x:
            j=next(bits(x));x^=1<<j
            v^=self.diag[j]^lin(self.cross[j],x)
        return v
