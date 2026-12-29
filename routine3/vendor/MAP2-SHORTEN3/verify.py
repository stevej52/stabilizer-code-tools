"""Bit i = X, bit i+N = Z on site i. All indices are zero-based."""
import ctypes, itertools as it, json, hashlib, csv, random, math
from pathlib import Path
from collections import Counter, defaultdict
from functools import reduce
from operator import xor
kernel=ctypes.windll.kernel32
me=ctypes.c_void_p(-1)
assert kernel.SetPriorityClass(me,0x4000) and kernel.GetPriorityClass(me)==0x4000
ROOT=Path(__file__).resolve().parent
CF=ROOT.parent
import os
MAP=Path(os.environ.get('ROUTINE3_MAP_DIR', str(Path(__file__).resolve().parent/'map')))
SRC=CF/'CAND6'/'sources'
AIMS=[173,177,179,181,183,185,193,195,197,199,201,215]
def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()
def save(name,obj): (ROOT/name).write_text(json.dumps(obj,indent=2)+'\n',encoding='utf8')
def get(name):return json.loads((ROOT/name).read_bytes())
def read(path):
    with open(path,encoding='utf-8-sig',newline='') as stream:return list(csv.DictReader(stream))
def bits(v):
    while v:
        a=v&-v
        yield a.bit_length()-1
        v-=a
def vec(ix):return sum(1<<i for i in ix)
def low(n):return (1<<n)-1
def dot(x,y):return (x&y).bit_count()&1
def span(a):
    b={}
    for v in a:
        while v:
            j=v.bit_length()-1
            if j not in b:b[j]=v;break
            v^=b[j]
    return b
def rank(a):return len(span(a))
def null(a,n):
    b=span(a); keys=sorted(b)
    p=[]
    for i in range(n):
        if i in b:continue
        v=1<<i
        for j in keys:v|=dot(b[j],v)<<j
        p.append(v)
    return p
def orth(a,v):return all(not dot(u,v) for u in a)
def products(n,g):
    return [((x&(z>>n))^(z&(x>>n)))&low(n) for x,z in it.combinations(g,2)]
def analyze(n,g,k=None):
    assert all(0<x<1<<(2*n) for x in g)
    r=rank(g)
    assert k is None or r==n-k
    f=products(n,g)
    assert orth(f,low(n))
    h=list(span(f).values());p=null(h,n)
    assert all(orth(f,x) for x in p) and rank(p)==len(p)==n-len(h)
    return h,p
def pack(s):
    return vec(i for i,c in enumerate(s) if c in 'XY')|(vec(i for i,c in enumerate(s) if c in 'ZY')<<len(s))
def letters(n,v):return ''.join('IXZY'[((v>>i)&1)+2*((v>>(i+n))&1)] for i in range(n))
def restrict(n,g,w):
    ids=list(bits(w))
    assert w.bit_length()<=n
    return [pack(''.join(r[i] for i in ids)) for r in map(lambda x:letters(n,x),g)]
def crick():
    f=SRC/'crick.json'; raw=json.loads(f.read_bytes())
    assert sha(f) in (SRC/'crickchecks.txt').read_text()
    g=[int(row,16) for row in raw['binary_rows_hex']]
    assert [letters(255,v) for v in g]==next((CF/'MAP2-REBUILD'/'matrices').glob('n255_k233_*.txt')).read_text().splitlines()
    return g
def paulis(n,g):
    out=[]
    for i in range(n):
        X=vec(j for j,u in enumerate(g) if u>>(i+n)&1)
        Z=vec(j for j,u in enumerate(g) if u>>i&1)
        out.append([(X,1<<i),(Z,1<<(i+n)),(X^Z,(1<<i)|(1<<(i+n)))])
    return out
def logical(n,g,v):
    return orth(products(n,g+[v]),low(n)) and rank(g+[v])>rank(g)
def direct5(n,g):
    # All errors of weight at most 2 must have different syndromes.
    a=paulis(n,g)
    d={0:0}
    for i,col in enumerate(a):
        for s,x in col:
            d[s]=x
            for prev in a[:i]:
                for t,y in prev:d[s^t]=x^y
    assert len(d)==1+3*n+9*math.comb(n,2)
    for u,v,w in it.combinations(a,3):
        for (s,x),(t,y),(r,z) in it.product(u,v,w):
            f=s^t^r
            if f in d:
                err=d[f]^x^y^z
                if logical(n,g,err):
                    assert ((err|(err>>n))&low(n)).bit_count()==5
                    return dict(pure=5,d=5,distinct=len(d),logical=letters(n,err))
    raise ValueError('no upper witness')
def fixed(h,n,m,j):
    # Blocks of length m. Each orbit under m/j-site shifts has length j.
    orbs=[vec(range(b+i,b+m,m//j)) for b in range(0,n,m) for i in range(m//j)]
    mat=[vec(i for i,o in enumerate(orbs) if dot(u,o)) for u in h]
    return orbs,mat
def random_commuting(n,r):
    rng=random.Random(20261228)
    g=[]
    for _ in range(r):
        constraints=[(x>>n)|((x&low(n))<<n) for x in g]
        while True:
            x=rng.getrandbits(2*n)
            for j,y in sorted(span(constraints).items()):
                if dot(y,x):x^=1<<j
            if rank(g+[x])>len(g):break
        assert orth(constraints,x)
        g.append(x)
    return g
def controls():
    n=255;g=crick()
    h,p=analyze(n,g,233); dp=direct5(n,g)
    orbs,m=fixed(h,n,85,5)
    assert len(orbs)==51 and rank(m)==17
    bags=defaultdict(list); cuts=set()
    for i,j,k in it.combinations(orbs,3):
        x=i|j|k
        key=tuple(dot(y,x) for y in h)
        for v in bags[key]:
            if not x&v:cuts.add(x|v)
        bags[key].append(x)
    assert len(cuts)==187 and all(x.bit_count()==30 and orth(h,x) for x in cuts)
    x=min(cuts)
    ref=(CF/'MAP2-SHORTEN'/'checks'/'CRICK255_225_203.txt').read_text().splitlines()
    gg=restrict(n,g,low(n)^x)
    assert [letters(225,y) for y in gg]==ref
    analyze(225,gg,203)
    pos=dict(parent=dp,pdim=len(p),fixed_rank=rank(m),distinct_deletions=len(cuts),deletion=hex(x),child=direct5(225,gg),rank=rank(gg),match=True)
    print('positive',pos,flush=True)
    R=random_commuting(255,22)
    h,p=analyze(255,R,233)
    assert len(p)==24
    assert rank(p[1:]+[low(n)])==len(p)
    counts=Counter()
    v=0
    for i in range(1<<23):
        if i:v^=p[(i&-i).bit_length()]
        t=v.bit_count()
        counts[t]+=1;counts[n-t]+=1
    assert sum(counts.values())==1<<24
    assert all(counts[t]==0 for t in AIMS+[225])
    neg=dict(seed=20261228,random_matrix=[letters(n,x) for x in R],rank=22,pdim=len(p),weight_counts=dict(sorted(counts.items())),tested=AIMS+[225])
    print('negative',sorted(counts)[:5],sorted(counts)[-5:],flush=True)
    save('controls.json',dict(positive=pos,negative=neg))
if __name__=='__main__':controls()
