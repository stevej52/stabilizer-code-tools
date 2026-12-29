"""Second count. Different check basis, direct row equations, site 0 fixed, Gray traversal."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from common import *
import ctypes as ct, random, collections

def go():
    p=next(q for q in catalog() if q['id']=='TWD257')
    g=read_parent(p)
    pairs=[]
    for u in reversed(g):
        if not contained([u],pairs):
            x=u&z.low(257);y=u>>257
            pairs.extend([u,y|((x^y)<<257)])
    assert len(pairs)==32 and same_span(g,pairs)
    even=0x55555555
    def turn(x):
        s=x&even;t=(x>>1)&even
        return t|((s^t)<<1)
    assert all(turn(x)==y and turn(y)==(x^y) for x,y in z.columns(pairs,257))
    # For each row pair the unknowns are sites 1..256. Solve Hm=rhs.
    eq={}
    cells=list(itertools.combinations(range(32),2))
    for ix,(i,j) in enumerate(cells):
        u,v=pairs[i],pairs[j]
        x=(((u&(v>>257))^(v&(u>>257)))&z.low(257))>>1
        rhs=1<<ix
        while x:
            pos=x.bit_length()-1
            if pos not in eq:
                eq[pos]=(x,rhs)
                break
            a,b=eq[pos];x^=a;rhs^=b
    assert sorted(eq)==list(range(256))
    def mask(x):
        y=turn(x)
        rhs=sum(((((x>>i)&(y>>j))^((x>>j)&(y>>i)))&1)<<r for r,(i,j) in enumerate(cells))
        t=0
        for j in range(256):
            a,b=eq[j]
            if ((a&t).bit_count()+(b&rhs).bit_count())%2:t|=1<<j
        lhs=z.gram(z.restrict(pairs,257,t<<1),t.bit_count()) if t else [0]*32
        assert lhs==[(x if y>>i&1 else 0)^(y if x>>i&1 else 0) for i in range(32)]
        return t
    diag=[mask(1<<j) for j in range(32)]
    cross=[[0]*32 for i in range(32)]
    for i,j in cells:
        cross[i][j]=cross[j][i]=mask((1<<i)|(1<<j))^diag[i]^diag[j]
    data=b''.join(x.to_bytes(32,'little') for x in diag+sum(cross,[]))
    U=ct.c_uint64
    counts=(U*257)()
    lib=ct.CDLL(str(ROOT/'gray_check.dll'))
    lib.verify_points.argtypes=[ct.c_void_p,ct.POINTER(U)]
    lib.verify_points.restype=None
    lib.verify_points(data,counts)
    sizes=collections.Counter()
    for w,v in enumerate(counts):
        if v:sizes[w]+=v;sizes[257-w]+=v
    prior=json.loads((ROOT/'points.json').read_bytes())
    assert digest(data)!=prior['quadratic_table']
    assert sum(counts)==prior['total']==1431655765 and p['span']==prior['span']
    assert sizes=={int(w):v for w,v in prior['counts'].items()}
    assert all(w<=85 for w in sizes if w&1) and max(w for w in sizes if w&1)==85
    # On pairs of distinct projective directions, check the rank-four
    # construction and parity assertion directly as a supplementary guard.
    rng=random.Random(20261228)
    def fast(x):
        return cut.add(diag[i]^cut.add(cross[i][j] for j in z.bits(x) if j<i) for i in z.bits(x))
    for trial in range(100):
        x,y=rng.randrange(1,1<<32),rng.randrange(1,1<<32)
        assert y not in (x,turn(x),x^turn(x))
        u=(fast(x)^fast(y))<<1
        if u.bit_count()&1:u^=z.low(257)
        assert not u.bit_count()%2 and u.bit_count()<=170
        assert len(z.basis(z.gram(z.restrict(pairs,257,u),u.bit_count())))==4
    info=dict(points=sum(counts),masks=sum(sizes.values()),quadratic_table=digest(data),
              counts=dict(sorted(sizes.items())),sampled_rank_four=100,resources=limits.usage())
    put(ROOT/'gray.json',info)
    print('Both counts agree',sum(counts),'rank-four controls 100',limits.usage())
if __name__=='__main__':go()
