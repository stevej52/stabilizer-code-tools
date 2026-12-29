"""Necessary condition for two detection bits, with up to three absorbed classes."""
from engine import *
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
def attempt(name):
    r=load('proofs/'+name+'.json')
    assert r['parent'][1]-r['target'][1]==2
    n=r['active'];h=list(map(v.pack,r['active_checks']))
    ee=readbits(r['prefix'],n)
    k,rows=quotient(h,ee)
    print(name,k,len(rows),k*(k+1)//2,flush=True)
    rng=random.Random(20261228)
    rng.shuffle(rows)
    result=[]
    for i in range(2):
        data=half([y for idx,y in rows[i::2]],k)
        print(data,flush=True)
        result.append(data)
        if not data['proof']:break
    if len(result)==2 and all(z['proof'] for z in result):
        Path('quadratic').mkdir(exist_ok=True)
        save('quadratic/'+name+'.json',dict(seed=20261228,rank=k,distinct=len(rows),halves=result))
if __name__=='__main__':
    for name in sys.argv[1:]:attempt(name)
