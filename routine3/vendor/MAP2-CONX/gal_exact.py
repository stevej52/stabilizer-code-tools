from gal_bounds import *
def main(k):
    ax=Axis(k);b=ax.b
    assert len(basis(ax.X))==16
    R,T=founders()
    D=elim(R+T[:8])
    # The 1-bit exceptional direction in the 26-column projection.
    J=lambda y:sum(par(r&y)<<i for i,r in enumerate(ax.J))
    if b==10:
        y0=92
        for x,y in zip(ax.X,ax.Y):
            u=liftkey(ax,0,outer(x,y0,b),wedge(y,J(y),b)^wedge(y^y0,J(y^y0),b))
            assert u is not None and not red(D,field(u))
        wedges=[wedge(y,1<<i,b) for y in (y0,J(y0)) for i in range(b)]
        K=elim([v<<255 for v in wedges]+[(w<<255)|m for w,m in ax.wfree])
        assert all(not red(D,field(v)) for i,v in K.items() if i<255)
    assert all(not red(D,field(v)) for v in ax.kernel)
    wmap=json.load(open(f'obstruction{k}.json'))['guarantees']
    counts=collections.Counter()
    seen=0
    for w in span([w for w,v in ax.wfree]):
        r=Wrank(w,b)
        if not r or r>4:continue
        seen+=1
        z=field(liftkey(ax,0,0,w))
        extra=bool(red(D,z))
        assert not extra or (b==10 and r==4)
        counts[r,extra,wmap[str(w)]]+=1
    assert len(wmap)==seen
    print(k,counts,flush=True)
    return [[*x,y] for x,y in counts.items()]
if __name__=='__main__':
    dump('gal_exact.json',{k:main(k) for k in ['GAL213','GAL212']})
