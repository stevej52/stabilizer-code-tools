from pathlib import Path
import collections, itertools as it, random, re
import checks as v
from operator import xor
from functools import reduce as fold

# MAP2-SHORTEN3\table.py
def parse(f,n,k,d):
    page=f.read_bytes().decode('latin1')
    label=f'Construction of a [[{n},{k},{d}]]'
    assert label in page,(f,page[:900])
    before,marker,after=page.partition('stabilizer matrix:')
    assert marker and label in before
    g=[]
    for a,b in re.findall(r'\[\s*([01\s]+)\|([01\s]+)\]',after):
        x,z=[''.join(s.split()) for s in (a,b)]
        assert len(x)==len(z)==n
        g.append(int(x[::-1],2)+(int(z[::-1],2)<<n))
    assert len(g)==n-k,(f,len(g))
    return g,before[before.index(label):].strip()

# MAP2-ONECHECK\linear.py
def swap(n,x):return ((x&v.low(n))<<n)|(x>>n)
def wt(n,x):return ((x|(x>>n))&v.low(n)).bit_count()
def reduce(x,b):
    for i in sorted(b,reverse=True):
        if x>>i&1:x^=b[i]
    return x
def check(n,g,k):
    assert len(g)==n-k==v.rank(g)
    assert all(0<x<1<<(2*n) and v.orth(g,swap(n,x)) for x in g)
def solve(n,g,ee):
    # Each homogeneous parent equation has low bit zero, target equations one.
    b=v.span([swap(n,x)<<1 for x in g]+[(swap(n,x)<<1)|1 for x in ee])
    if 0 in b:return None
    x=1
    for i in sorted(b):x|=v.dot(x,b[i])<<i
    x>>=1
    assert v.orth(g,swap(n,x)) and all(v.dot(swap(n,x),y) for y in ee)
    assert v.rank(g+[x])==len(g)+1
    return x
def small(n,g):
    # Store all singles and pairs. Each triple uses its lowest site as a single.
    a=v.paulis(n,g)
    b=v.span(g)
    hits=[]
    pairs=collections.defaultdict(list)
    for i,col in enumerate(a):
        for s,x in col:
            if not s:hits.append(x)
            for j in range(i+1,n):
                for t,y in a[j]:
                    if s==t:hits.append(x^y)
                    pairs[s^t].append((i,j,x^y))
    for i,col in enumerate(a):
        for s,x in col:
            for j,k,y in pairs.get(s,()):
                if i<j:hits.append(x^y)
    logicals=[x for x in hits if reduce(x,b)]
    assert len(logicals)==len(set(logicals))
    return logicals,pairs

# MAP2-ONECHECK\engine.py
def readbits(path,n):
    width=(2*n+7)//8
    data=Path(path).read_bytes()
    assert len(data)%width==0
    return [int.from_bytes(data[i:i+width],'little') for i in range(0,len(data),width)]

# MAP2-ONECHECK\process.py
def witness(n,h,e):
    assert v.orth(h,swap(n,e)) and v.rank(h+[e])==len(h)+1
def contradiction(n,h,ee):
    # Row provenance of an odd relation in N(S)/S.
    b={}
    for i,x in enumerate(h+ee):
        z=x;mask=1<<i
        while z:
            t=z.bit_length()-1
            if t not in b:b[t]=(z,mask);break
            p,m=b[t]
            z^=p;mask^=m
        if not z and (mask>>len(h)).bit_count()%2:
            support=list(v.bits(mask>>len(h)))
            assert v.rank(h+[fold(xor,(ee[j] for j in support))])==len(h)
            # For each possible absorption in this relation, find a survivor.
            exc=[]
            for j in support:
                e=ee[j]
                a=next((u for u,f in enumerate(ee) if u!=j and not v.dot(swap(n,e),f) and v.rank(h+[e,f])==len(h)+2),None)
                if a is None:return None
                exc.append(a)
            for j in set(support+exc):witness(n,h,ee[j])
            return dict(odd_indices=support,blockers=exc)
    return None

# MAP2-ONECHECK\quad.py
def quotient(h,ee):
    b=v.span(h)
    # Strip the stabilizer pivots and then coordinatize the span of the errors.
    base={}
    seen=set()
    rows=[]
    for i,e in enumerate(ee):
        x=reduce(e,b)
        if x in seen:continue
        assert x
        seen.add(x)
        y=0
        while x:
            j=x.bit_length()-1
            if j not in base:base[j]=(x,1<<len(base))
            t,u=base[j];x^=t;y^=u
        rows.append((i,y))
    assert len(set(y for i,y in rows))==len(rows)
    return len(base),rows
def encode(x):
    m=0
    for j in v.bits(x):
        m|=(x&v.low(j+1))<<(j*(j+1)//2)
    return m
def polar(q,k):
    return [v.vec(j for j in range(k) if i!=j and q>>((max(i,j)*(max(i,j)+1)//2)+min(i,j))&1) for i in range(k)]
def ranktest(y,b,k):
    if len(b)>12:return None
    return min(v.rank(polar(fold(xor,(b[j] for j in v.bits(t)),y),k)) for t in range(1<<len(b)))
def half(rows,k):
    rng=random.Random(20261228)
    m=k*(k+1)//2
    L=len(rows)
    # Systematic equations. Each bit tracks the linear combination of checks.
    base={}
    used=[]
    for i,x in enumerate(rows):
        t=encode(x)
        y=1<<i
        while t:
            j=t.bit_length()-1
            if j not in base:
                base[j]=(t,y)
                break
            u,z=base[j]
            t^=u;y^=z
        if not t:used.append(y)
    b={}
    deps=0
    for s in used:
        # Dependencies must also annihilate the right-hand side.
        if s.bit_count()%2:
            if not b:b[0]=s;continue
            s^=b[0]
        deps|=s
    # For inconsistency, search for two contradictory subsystems with
    # disjoint support only via the homogeneous-dependency coverage check.
    if b:
        return dict(rank=len(base),inconsistent=True,proof=not (b[0]&~deps))
    def solve1(z,homogeneous):
        for j,(r,bits) in sorted(base.items()):
            if v.dot(r,z)^(0 if homogeneous else bits.bit_count()%2):z|=1<<j
        return z
    y=solve1(0,False)
    free=[j for j in range(m) if j not in base]
    rank=None
    if len(free)<=12:
        rank=ranktest(y,[solve1(1<<j,True) for j in free],k)
    return dict(rank=len(base),inconsistent=False,free=len(free),minpolar=rank,coverage=deps.bit_count(),proof=bool(deps==v.low(L) and rank and rank>2))

# MAP2-ONECHECK\comm.py
def coefficients(n,h,E):
    b=v.span(h);basis={};G=[];coords=[]
    for e in E:
        x=reduce(e,b);y=0
        while x:
            j=x.bit_length()-1
            if j not in basis:
                basis[j]=(x,1<<len(G));G.append(x)
            x0,y0=basis[j];y^=y0;x^=x0
        coords.append(y)
    k=len(G)
    assert k==2*(n-len(h)) and len(set(coords))==len(coords) and all(coords)
    gram=[v.vec(j for j,y in enumerate(G) if v.dot(swap(n,x),y)) for x in G]
    table=[x^(1<<(i+k)) for i,x in enumerate(gram)]
    for i in range(k):
        ix=next(j for j in range(i,k) if table[j]>>i&1)
        table[i],table[ix]=table[ix],table[i]
        for j in range(k):
            if i!=j and (table[j]>>i&1):table[j]^=table[i]
    inverse=[x>>k for x in table]
    assert all(fold(xor,(gram[j] for j in v.bits(x)))==1<<i and not (x>>i&1) for i,x in enumerate(inverse))
    return k,coords,bytes(x>>j&1 for i,x in enumerate(inverse) for j in range(i+1))
