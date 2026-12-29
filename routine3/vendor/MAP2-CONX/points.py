from child import *
from cosets import systematic
import collections,sys,subprocess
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
    def write_vol(self):
        leaders=[]
        for x in self.cyclic():
            v=self.coset(x)
            assert v<1<<self.n
            assert lin(self.S,v)==wedge(x,self.twist(x))
            leaders.append(v)
        print(self.key,len(leaders),len(self.K),flush=True)
        dump(self.key+'.json',dict(n=self.n,leaders=leaders,P=self.K))
    def small(self):
        assert self.b==1 and self.r==22
        T=collections.defaultdict(list)
        d=collections.Counter()
        my=0
        for v in self.it():
            a=self.coset(v)
            T[a>>self.n].append(a&low(self.n))
            my+=1
        print('points',my,'buckets',len(T),'largest',max(map(len,T.values())),flush=True)
        K=list(span(self.K))
        for u in T[0]:
            d[1]+=1
            for p in K:d['r1w'+str((p^u).bit_count())]+=1
        for L in T.values():
            for x,y in combinations(L,2):
                d[2]+=1;w=x^y
                for p in K:
                    if (p^w).bit_count()<=13:d['r2w'+str((p^w).bit_count())]+=1
        print(d,flush=True)
        dump('small86.json',dict(points=my,buckets=len(T),counts=d))
if __name__=='__main__':
    for a in sys.argv[1:]:
        if a=='86':Points('CT86_64',1).small()
        else:Points('Volokitin'+a+'_'+str(int(a)-20),31 if a=='155' else 41).write_vol()
