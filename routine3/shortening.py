"""Direct Rains restriction on the actual parent and a weight certificate."""
from common import *

def spectrum(n,g,max_dim=23):
    h,p=cut.validate(n,g,n-len(g))
    b,fixed=cut.group(n,g,p)
    reps=None
    if len(b)<=max_dim and n<=512:
        reps=cut.fill(n,b,fixed,cut.scan(n,b,-1) if b else {0:0})
        cut.check_masks(n,h,reps)
    return h,p,reps

def direct(n,g,d):
    """Only success is a proof. A collision can be a check product."""
    if not g:return d<=1
    if d<=1:return True
    if d<=7 and len(g)<64 and n<=256 and (d<7 or len(g)<=36):
        if cut.low(n,g,max(3,d)):return True
    return False

def weight_info(p,n):
    if 'c' in p:
        c=p['c']
        w=proof(C/c['weights'])
        require(w['parent']==c['tag'] and w['n']==p['n'],'Wrong spectrum')
        if str(n) in w['reps']:
            v=int(w['reps'][str(n)],16)
            q=proof(C/c['dist'])[str(n)]
            assert q['mask']==w['reps'][str(n)] and q['n']==n
            return v,q,c['weights']
        if n in w['absent']:
            return False,None,c['weights']+' | '+c['why']
        return None,None,'COVER2 partial list | '+c['weights']
    if 'engine' in p:
        name=p['engine']['w'].get(str(n))
        if name:
            f=ROOT/'vendor/MAP2-ENGINE-ALL/wit'/name
            a=frozen(f).decode('ascii').splitlines()
            v=int(a[1].split()[-1],16)
            assert list(z.bits(v))==list(map(int,a[2].split()))
            return v,None,'MAP2-ENGINE-ALL/wit/'+name
        return None,None,'No engine witness at this weight'
    return None,None,'No recorded weight list'

def shorten(ctx,p,archived=False):
    n,k,d=ctx.t
    N=p['n']
    g=read_parent(p)
    v,q,why=weight_info(p,n)
    h,b,reps=spectrum(N,g,-1 if archived else 23)
    if 'c' in p:assert len(b)==p['c']['dim']
    if 'engine' in p:assert len(b)==p['engine']['dim']
    if reps is not None:
        if v is False:assert n not in reps
        if v:assert n in reps
        if n not in reps:
            return answer(ABSENT,'Exhaustive active kernel with complements and fixed sites',dim=len(b),source=why)
        if not v:v=reps[n]
    if v is False:
        return answer(ABSENT,'Excluded by the archived COVER2 weight proof',dim=len(b),source=why)
    if v is None:
        return answer(UNKNOWN,'Weight not settled by the saved list or bounded replay',dim=len(b),source=why)
    assert 0<v<1<<N and v.bit_count()==n and all(not z.par(y&v) for y in h)
    m,rows=cut.restrict(N,g,v)
    raw=cut.independent(rows)
    assert m==n and same_span(raw,z.restrict(g,N,v))
    validate(n,n-len(raw),raw)
    if q:assert q['rank']==len(raw) and q['row_sha256']==cut.checksum(n,raw)
    if len(raw)>n-k:
        return answer(UNKNOWN,'Recorded support rank too large. Other supports not excluded',rank=len(raw))
    if k==0 or p['k']==0:
        return answer(UNKNOWN,'Stabilizer-state distance requires separate verification')
    if p['d']<d and (not q or q['d']<d):
        return answer(UNKNOWN,'Parent distance alone does not reach target')
    final=reduce_dimension(n,raw,k)
    # If the representative itself has a stronger bound, its receipt must
    # identify this precise matrix before an improvement can be used.
    if p['d']>=d:
        reason='Rains restriction, verified support and rank, parent lower bound '+str(p['d'])
    else:
        assert q['proof']=='exact' and q['k']>=k
        reason='COVER2 checked representative '+q['method']
    if not archived and d<=6 and direct(n,final,d):
        reason+=' | direct pure distance lower bound on final checks'
    prefix='map_cut_' if archived else 'cut_'
    return ctx.save(prefix+p['id'],p,raw,final,reason,kept=list(z.bits(v)),
                    removed=list(z.bits(v^z.low(N))),weight_proof=why,
                    appended=lines(n,final[len(raw):]),restricted_rows=lines(n,raw))

def eligible(p,t):
    n,k,d=t
    if p['n']<=n:return False
    # Standard factory budget, plus known reductions in rank at recorded supports.
    r=p.get('c',{}).get('drops',{}).get(str(n),p['r'])
    D=max(p['d'],p.get('c',{}).get('stronger',{}).get(str(n),0))
    return r<=n-k and D>=d
