"""One repair site on the GF(4)-linear TWD257 check matrix."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from common import *
import ctypes as ct, subprocess
import points

def go():
    if '--build' in sys.argv:
        subprocess.run(['cmd.exe','/d','/c','call build_points.cmd'],cwd=ROOT,check=True,
                       creationflags=subprocess.BELOW_NORMAL_PRIORITY_CLASS,timeout=90)
    p=next(q for q in catalog() if q['id']=='TWD257')
    g=read_parent(p)
    points.parents['TWD257']=dict(n=257,S=lines(257,g),dim=1)
    ax=points.Points('TWD257',257)
    assert ax.r==32 and ax.K==[z.low(257)] and same_span(ax.R,g)
    table=ax.diag+sum(ax.cross,[])
    assert max(table)<1<<256
    assert all(ax.cross[i][j]==ax.cross[j][i] for i in range(32) for j in range(32))
    # The projected Gram plane must be x wedge Jx. Verify the quadratic lift
    # on a basis and every polarized product before counting.
    for v in [1<<i for i in range(32)]+[(1<<i)|(1<<j) for i in range(32) for j in range(i)]:
        u=ax.coset(v)
        assert u<1<<256 and z.lin(ax.S,u)==points.wedge(v,ax.twist(v))
    assert all(ax.coset(v) in (1<<i,z.low(257)^(1<<i)) for i,(v,w) in enumerate(ax.C))
    data=b''.join(x.to_bytes(32,'little') for x in table)
    lib=ct.CDLL(str(ROOT/'point_count.dll'))
    U=ct.c_uint64
    counts=(U*257)()
    reps=(U*257)()
    lib.count_points.argtypes=[ct.c_void_p,ct.POINTER(U),ct.POINTER(U)]
    lib.count_points.restype=U
    total=lib.count_points(data,counts,reps)
    assert total==sum(counts)==z.low(32)//3 and counts[0]==0
    sizes=collections.Counter()
    masks={}
    for i,count in enumerate(counts):
        if count:
            v=int(reps[i])
            u=ax.coset(v)
            assert u.bit_count()==i and z.lin(ax.S,u)==points.wedge(v,ax.twist(v))
            for mask in (u,z.low(257)^u):
                w=mask.bit_count()
                sizes[w]+=count
                masks[w]=hex(mask)
    assert sizes[1]==sizes[256]==257 and sum(sizes.values())==2*total
    assert all(sizes[i]==sizes[257-i] and sizes[i]%257==0 for i in range(1,257))
    for s,v in masks.items():
        if s==257:continue
        h=z.restrict(g,257,z.low(257)^int(v,16))
        assert len(z.basis(z.gram(h,257-s)))==2
    ans=dict(parent=p['id'],span=p['span'],total=total,counts=dict(sorted(sizes.items())),masks=masks,
             quadratic_table=digest(data))
    put(ROOT/'points.json',ans)
    print('one-repair points',total,'weights',sorted(sizes),'checks',[(w,sizes[w]) for w in [40,183]])
    print(digest((ROOT/'points.json').read_bytes()),limits.usage())
if __name__=='__main__':
    import collections
    go()
