"""Verify inclusion arguments, direct witnesses and compact absence certificates."""
from process import *
def verify_one(p):
    r=load(p)
    n,k,d=r['target']
    N,K,bound=r['parent']
    assert N==n and 1<=K-k<=3 and bound<d
    j=K-k
    nm=p.stem
    f=Path('checks')/(nm+'.txt')
    assert v.sha(f)==r['sha'] and r['commuting'] and r['rank']==n-K
    raw=f.read_text().splitlines()
    assert len(raw)==n-K and all(len(x)==n and not set(x)-set('IXYZ') for x in raw)
    g=list(map(v.pack,raw))
    if re.fullmatch('T[0-9]+_[0-9]+',nm):
        fp=Path(r['source'])
        assert v.sha(fp)==r['external']['sha256']
        assert g==parse(fp,n,K,bound)[0]
    m,h,keep=strip(n,g,K)
    assert m==r['active'] and h==list(map(v.pack,r['active_checks']))
    assert r['fixed']==list(v.bits(v.low(n)^keep))
    file,L,idx,mode=r['enumeration']
    assert all(i==-1 or i>=0 for i in idx)
    if file=='work/root222.bin' or mode=='pure':
        k0=222 if mode=='bits' else 214
        mask=v.vec(i for i,x in enumerate(idx) if x>=0)
        b=v.restrict(256,rt[256,k0],mask)
        assert v.rank(h+b)==len(h)
        assert (d,k0) in [(8,222),(9,214)]
    elif mode=='anchor':
        assert cyclic(m,h)
        cnt=sum(i*(a+b) for i,(a,b) in enumerate(zip(r['logical'],r['stabilizers']),1))
        assert cnt==m*(Path(file).stat().st_size//16)
    else:
        match=re.fullmatch('work/(?:T|test_)([0-9]+)_([0-9]+).bin',file)
        if match:
            a,b=map(int,match.groups())
            z,u,_=strip(a,ct(a,b)[0],b)
            assert m==z and v.rank(h+u)==len(h)
    assert len(r['logical'])==d-1
    minimum=next(i for i,c in enumerate(r['logical'],1) if c)
    assert r['measured']==minimum and minimum>=bound
    if r['example']:
        x=v.pack(r['example'])
        witness(m,h,x)
        assert wt(m,x)==minimum
    else:raise ValueError(('need minimum example',nm))
    if r['extra']:
        assert r.get('screen') and sum(r['screen']['logical'])>0,nm
        added=list(map(v.pack,r['extra']))
        check(m,h+added,K-j)
        x=v.pack(r['rejected_example'])
        witness(m,h+added,x)
        assert wt(m,x)<d
        assert not r['second']['extra']
    if j==1:
        assert r['odd'] and r['verdict']=='proved absent',nm
        rec=r['odd']
        prefix=readbits(r.get('odd_file',r['prefix']),m)
        a=rec['odd_indices']
        assert len(a)%2 and len(a)==len(rec['blockers'])
        assert v.rank(h+[fold(xor,(prefix[i] for i in a))])==len(h)
        for u,t in zip(a,rec['blockers']):
            x,y=prefix[u],prefix[t]
            assert max(wt(m,x),wt(m,y))<d and not v.dot(swap(m,x),y)
            assert v.rank(h+[x,y])==len(h)+2
            assert v.orth(h,swap(m,x)) and v.orth(h,swap(m,y))
        return 'odd relation'
    groups=Path('groups')/p.name
    if groups.exists():
        z=load(groups)
        assert len(z)==2**j
        b=v.span(h);seen=set()
        for group in z:
            assert len(group)==2**j+1
            new=set()
            for x,y in it.combinations(map(v.pack,group),2):
                e=x^y
                assert 0<wt(m,e)<d
                assert v.orth(h,swap(m,e))
                u=reduce(e,b)
                assert u and u not in seen
                new.add(u)
            seen.update(new)
        return 'syndrome groups'
    assert r['verdict']=='undecided'
    return 'search'
if __name__=='__main__':
    c=Counter()
    for p in sorted(Path('proofs').glob('*.json')):
        try:c[verify_one(p)]+=1
        except Exception as exc:
            print('FAILED',p.stem,repr(exc),flush=True)
            c['failed']+=1
    print(c)
    assert not c['failed']
