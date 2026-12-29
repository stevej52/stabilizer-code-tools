"""Binary symplectic checks. Complete enumeration for controls."""
from inputs import *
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
def save_g(path,n,g):
    Path(path).write_text(''.join(v.letters(n,x)+'\n' for x in g),encoding='ascii')
def controls():
    n=125
    g=parse(control(),125,113,3)[0]
    check(n,g,113)
    e,p=small(n,g)
    assert min(wt(n,y) for y in e)==3
    a=solve(n,g,e)
    assert a
    h=g+[a]
    check(n,h,112)
    left,p=small(n,h)
    assert not left
    u=next(x^y for vals in p.values() for (i,j,x),(l,m,y) in it.combinations(vals,2) if j<l and v.logical(n,h,x^y))
    assert wt(n,u)==4
    save_g('control-positive.txt',n,h)
    print('stored',len(e),'errors, check',v.letters(n,a),'witness',v.letters(n,u),flush=True)
    # Random walk on commuting independent matrices, reject single/pair collisions.
    rng=random.Random(20261228)
    r=g[:]
    draw=0
    for step in range(1800):
        sites=rng.sample(range(n),4)
        t=sum(rng.choice([1,1<<n,1+(1<<n)])<<i for i in sites)
        f=[x^t if v.dot(swap(n,x),t) else x for x in r]
        if len({s for col in v.paulis(n,f) for s,x in col if s})==3*n:
            r=f
            draw+=1
    check(n,r,113)
    er,_=small(n,r)
    assert min(wt(n,x) for x in er)==3 and solve(n,r,er) is None
    assert len({reduce(x,v.span(r)) for x in er})==len(er)
    save_g('control-random.txt',n,r)
    print('random',draw,len(er),'errors, inconsistent')
    save('controls.json',dict(source=str(control()),sha256=v.sha(control()),positive_errors=len(e),added=v.letters(n,a),child_d=4,witness=v.letters(n,u),negative_seed=20261228,draw=draw,negative_errors=len(er),negative='inconsistent'))
if __name__=='__main__':controls()
