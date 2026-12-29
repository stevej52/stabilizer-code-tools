from binary import *
import collections,sys,time
from itertools import accumulate
parents={}
F=[1]
for i in range(254):
    F.append((F[-1]<<1)^(0x11d if F[-1]&128 else 0))
assert len(set(F))==255

# MAP2-CONX/axes.py
def tr(rows,n):return [sum(((u>>j)&1)<<i for i,u in enumerate(rows)) for j in range(n)]
def combine_space(rows,labels,off):
    return elim((x<<off)|y for x,y in zip(rows,labels))
def split(R,n):
    A=[u for u in basis(R) if u<1<<n]
    p=elim(R)
    assert all(not red(p,a<<n) for a in A)
    D=[v for i,v in elim([*A,*[x<<n for x in A],*R]).items() if v not in A and v not in [x<<n for x in A]]
    B=[v&low(n) for v in D]
    assert len(basis(A+B))==len(A)+len(B)
    u=elim((v<<len(B)) for v in A)
    C=[red(u,(x>>n)<<len(B))>>len(B) for x in D]
    b=combine_space(A+B,[0]*len(A)+[1<<i for i in range(len(B))],len(B))
    J=[red(b,c<<len(B)) for c in C]
    assert all(v<1<<len(B) for v in J)
    assert len(basis(J))==len(basis(v^(1<<i) for i,v in enumerate(J)))==len(B)
    return A,B,J
def outer(x,y,m):
    return sum(y<<(j*m) for j in bits(x))
class Axis:
    def __init__(self,key):
        p=parents[key]
        R=list(map(pack,p['S']))
        n=p['n']
        A,B,J=split(R,n)
        C=[lin(B,j) for j in J]
        a=len(A);b=len(B)
        self.n,self.a,self.b,self.J=n,a,b,J
        self.key=key
        self.X,self.Y,self.Z=tr(A,n),tr(B,n),tr(C,n)
        self.R=A+[v<<n for v in A]+[(x|(z<<n)) for x,z in zip(B,C)]
        assert len(basis(self.R+R))==len(R)
        self.M=[outer(u,u,a) for u in self.X]
        self.V=[outer(u,v,b) for u,v in zip(self.X,self.Y)]
        self.W=[outer(y,z,b)^outer(z,y,b) for y,z in zip(self.Y,self.Z)]
        self.m=combine_space(self.M,[1<<i for i in range(n)],n)
        self.mv=combine_space([(x<<(a*b))|y for x,y in zip(self.M,self.V)],[1<<i for i in range(n)],n)
        self.mvw=combine_space([(((x<<(a*b))|y)<<(b*b))|z for x,y,z in zip(self.M,self.V,self.W)],[1<<i for i in range(n)],n)
        self.kernel=[v for i,v in self.mvw.items() if i<n]
        assert len(self.kernel)==p['dim']
        self.wfree=[(v>>n,v&low(n)) for i,v in self.mvw.items() if n<=i<n+b*b]
        self.Mres=[red(self.m,(1<<j)<<n)>>n for j in range(a*a)]
        self.Vres=[red(self.mv,(1<<j)<<n)>>n for j in range(a*b)]
    def mclasses(self):
        a=self.a
        H=collections.defaultdict(list)
        one=[];two=[];alt=[]
        for x in range(1,1<<a):
            m=lin(self.Mres,outer(x,x,a))
            if not m:one.append(x)
            two.extend((y,x) for y in H[m])
            H[m].append(x)
            masks=[lin(self.Mres,outer(x,1<<j,a)^outer(1<<j,x,a)) for j in range(a)]
            sub=elim((u<<a)|(1<<j) for j,u in enumerate(masks))
            for y in span([v for i,v in sub.items() if i<a]):
                if x<y<x^y:alt.append((x,y))
        return one,two,alt
    def rank1V(self):
        # maps vv^t -> equivalently V=x*y^t with M=0
        a,b=self.a,self.b
        for y in range(1,1<<b):
            m=[lin(self.Vres[i*b:],y) for i in range(a)]
            for x in span(null(tr(m,a*b),a)):
                if x:yield x,y
    def vchoices(self,U,M):
        n,a,b=self.n,self.a,self.b
        vec=[outer(x,1<<j,b) for x in U for j in range(b)]
        r=red(self.mv,M<<(a*b+n))
        d=elim((lin(self.Vres,v)<<len(vec))|(1<<j) for j,v in enumerate(vec))
        x=red(d,(r>>n)<<len(vec))
        if x>>len(vec):return
        for m in span([z for j,z in d.items() if j<len(vec)]):yield lin(vec,x^m)
    def probe(self,f):
        print(self.key,self.a,self.b,'kernel',len(self.kernel),'freeW',len(self.wfree),flush=True)
        cnt=collections.Counter()
        if 'w' in f:
            print('freeW ranks',collections.Counter(len(basis((x>>(i*self.b))&low(self.b) for i in range(self.b))) for x in span([v for v,u in self.wfree])),flush=True)
        if 'm' in f:
            one,two,alt=self.mclasses()
            print('M',len(one),len(two),len(alt),len(set(one)-set(self.X)),flush=True)
            if 'v' in f:
                for x in one:
                    cnt['one',sum(1 for v in self.vchoices([x],outer(x,x,self.a)))]+=1
                for x,y in two:
                    cnt['two',sum(1 for v in self.vchoices([x,y],outer(x,x,self.a)^outer(y,y,self.a)))]+=1
                for x,y in alt:
                    cnt['alt',sum(1 for v in self.vchoices([x,y],outer(x,y,self.a)^outer(y,x,self.a)))]+=1
                print('V',cnt,flush=True)
        if 't' in f:
            print('rank1V',sum(1 for _ in self.rank1V()),flush=True)

# MAP2-CONX/six.py
def liftkey(ax,M,V,W):
    n,a,b=ax.n,ax.a,ax.b
    out=red(ax.mvw,(((M<<(a*b)|V)<<(b*b))|W)<<n)
    if out>>n:return None
    return out
def Wrank(w,b):
    return len(basis((w>>(b*i))&low(b) for i in range(b)))
def wedge(v,z,b):return outer(v,z,b)^outer(z,v,b)

# MAP2-CONX/quartic.py
def trace(e,t):
    d=2 if e==85 else 8
    def tr(r):
        a=reduce(xor,(F[r*(1<<j)%255] for j in range(d)))
        assert a<=1
        return a
    return sum(tr(e*i+t)<<x for i,x in enumerate(F))

# MAP2-CONX/gal.py
def field(z):return sum(1<<F[-i%255] for i in bits(z))|par(z)
def spaces():
    R=[sum(1<<i for i in range(256) if j&i==j) for j in range(256) if j.bit_count()<=3]
    T={j:[trace(j,k*85 if j==85 else k) for k in range(2 if j==85 else 8)] for j in (27,29,43,85)}
    return R,T

# MAP2-CONX/gal_bounds.py
def founders():
    R,Y=spaces()
    T=Y[27]+[trace(45,j) for j in range(8)]+Y[85]
    assert len(basis(R+T))==111
    return R,T

# MAP2-CONX/obstruction.py
def guarantee(T,V):
    N=sum(T[v][0] for v in V)
    counts=sorted(map(sum,zip(*(T[v][1] for v in V))),reverse=True)
    if not N:return -1
    return next(i for i,v in enumerate(accumulate(counts)) if v>=N)
def gram_from_w(w,b):return [(w>>(b*i))&low(b) for i in range(b)]
