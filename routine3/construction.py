"""MAP2-CONX, direct route. The repaired code must meet d BEFORE any extra checks."""
from common import *
from shortening import direct, weight_info
import random

def eligible_x(p,t):
    n,k,d=t
    return p['n']>=n and p['r']<=n-k and p['d']>=d

def translated(p,g):
    if p['id'] not in ('CB-a-1138','CB-a-1139'):return [],None
    perm=proof(ROOT/f"vendor/perm-g{p['k']}.json")['at_grassl_site_take_edel']
    assert sorted(perm)==list(range(256))
    relabel=str.maketrans('XYZ','XZY')
    code=[z.pack(''.join(s[i] for i in perm).translate(relabel)) for s in lines(256,g)]
    alias=f"CT256_{p['k']}"
    assert same_span(code,list(map(z.pack,conx()[alias]['S'])))
    return [alias],perm

def pure_active(p,g,m,h,pad):
    if 'active_pure' in p:
        return p['active_pure']
    if p['id']=='R0253':
        q=proof(ROOT/'vendor/R0253.json')
        assert digest(frozen(ROOT/p['file']))==q['sha256'] and q['completed']
        assert q['B'][:8]==[1]+[0]*7 and not pad
        return 8,'MAP2-REBUILD verified normalizer histogram'
    # Only a positive pure test supplies a projection lower bound.
    if p['d']<=6 and m<=256 and direct(m,h,p['d']):
        return p['d'],'direct pure distance test'
    return 1,''

def projection(p,g,t,e):
    N=p['n']
    m,h,pad=active(N,g)
    D,ref=pure_active(p,g,m,h,pad)
    if D<2 or t-len(pad)>22 and t-len(pad)>=D:return None
    cases=[]
    for i in range(max(0,t-m),min(t,len(pad))+1):
        u=t-i
        reason=cx.veto(u,D,e)
        if not reason and e<u<=22 and (u+e)%2:
            # A GF(4)-closed active space has even binary projection rank.
            rot=[(a>>m)|(((a^(a>>m))&z.low(m))<<m) for a in h]
            if contained(rot,h):
                val,_=cx.lp(u,D)
                if val<1<<(u-e+1):
                    reason=f'GF4 even rank, LP({u},{D})={val} < 2^{u-e+1}'
        if not reason:return None
        cases.append(reason)
    if not cases:return None
    return answer(ABSENT,' / '.join(cases),purity=ref,fixed=pad,verification='active projection bound recomputed')

def earlier(ctx,p,g,e):
    n,k,d=ctx.t
    ext,perm=translated(p,g)
    names=p['x']+ext
    rows=[oldx()[(ctx.t,s,e)] for s in names if (ctx.t,s,e) in oldx()]
    if not rows:return None
    agrees=[]
    for row in rows:
        tag=row['matrix_id']
        q=conx()[tag]
        parent=list(map(z.pack,q['S']))
        assert digest(asbytes(p['n'],parent))==q['sha']==row['pauli_sha256']
        assert (q['n'],q['k'])==(p['n'],p['k'])
        if not perm:assert same_span(g,parent)
        agrees.append(tag)
    verdicts={row['verdict'] for row in rows}
    assert not (REACHED in verdicts and ABSENT in verdicts)
    if ABSENT not in verdicts:return None
    r=next(row for row in rows if row['verdict']==ABSENT)
    assert int(r['t'])==p['n']-n+e
    extra=dict(previous=agrees,evidence='MAP2-CONX/CONX.csv and THEOREM.md',
               verification='prior proof bound to exact matrix')
    if perm:extra.update(relabel='XYZ -> XZY',permutation=perm)
    if ctx.t==(218,176,8):
        t=255-n+e if r['matrix_id']=='GAL213' else p['n']-n+e
        sizes={int(row['w']):row['decision'] for row in table_rows(ROOT/'vendor/SIZES.csv')
               if int(row['checks'])==42}
        if r['matrix_id']=='GAL213':
            totals=proof(X/'gal_exact.json')['GAL213']
            guarantees=proof(X/'obstructionGAL213.json')['guarantees']
            exceptional=sum(num for rank,other,cap,num in totals if other)
            assert exceptional==25 and all(rank==4 and cap>=t for rank,other,cap,num in totals if other)
            assert min(guarantees.values())>=t
            assert sum(num for rank,other,cap,num in totals)==len(guarantees)
            weights={w+(w%2) for w in range(t-e,t+e+1)}
            extra.update(exceptional_classes=exceptional,minimum_incidence_limit=min(guarantees.values()))
        elif p['n']==256:
            weights={w for w in range(t-e,t+e+1) if w%2==0}
        else:return answer(ABSENT,r['argument'],**extra)
        assert weights and all(sizes[v]=='none' for v in weights)
        extra.update(excluded_weights=sorted(weights),verification='prior axis reduction, weight and incidence bounds rechecked')
    return answer(ABSENT,r['argument'],**extra)

def direct_cached(ctx,n,h,d):
    key=n,stamp(n,h),d
    if key not in ctx.cache:
        ctx.cache[key]=direct(n,h,d)
    return ctx.cache[key]

@lru_cache(None)
def point_lists():
    data=(ROOT/'points.json').read_bytes()
    assert digest(data)=='3e886ac7fcc3e1efd9ed2416b0a37cc0c9538b24833af1239191aecc43053ce3'
    a=json.loads(data)
    b=json.loads((ROOT/'gray.json').read_bytes())
    assert a['total']==b['points']==1431655765 and a['counts']==b['counts']
    assert a['quadratic_table']!=b['quadratic_table']
    assert max(int(w) for w in a['counts'] if int(w)%2)==85
    return a

def points_bound(p,t,e):
    if p['id']!='TWD257':return None
    a=point_lists()
    assert p['span']==a['span'] and p['c']['dim']==1
    proof=dict(evidence='points.json, gray.json, PROOF.md',deletion_size=t,
               verification='Two complete counts of all 1,431,655,765 projective points')
    if e==1 and str(t) not in a['counts']:
        return answer(ABSENT,'Deletion size absent from the exact binary Gram rank-two spectrum',**proof)
    # A rank-four form is the sum of two GF(4) rank-one forms.
    # Each has an odd lift of weight at most 85. Their XOR is even.
    if e==2 and (257-t if t%2 else t)>170:
        return answer(ABSENT,'Even representative would exceed twice the maximum odd one-plane weight',
                      required_even_weight=257-t if t%2 else t,maximum=170,**proof)
    return None

def paired_bound(ctx,p,t,e):
    if p['id'] not in ('B-GAL213','GALINDO255','B-GAL212','GALINDO255-212'):
        return None
    cases=json.loads((ROOT/'axes.json').read_bytes())['cases']
    assert digest(json.dumps(cases,sort_keys=True).encode())=='e48ba28b5ac66734a41c0738cde9cada240fba41a4cd4f11526b6c34da551f76'
    cert=cases[p['id']]
    assert cert['span']==p['span'] and cert['gram_kernel']==p['c']['dim']
    base=next(q for q in catalog() if q['id']=='CT-256-214-8')
    absent=set(proof(C/base['c']['weights'])['absent'])
    possible={u+(u%2) for u in range(max(0,t-e),min(t+e,255)+1)}
    if not possible or not possible<=absent:return None
    exceptional=cert['exceptional_rank4'] if e==2 else {}
    if exceptional and (ctx.t[2]<8 or min(exceptional.values())<t or cert['projection_minimum']<=t+6):
        return None
    old=[s for s in p['x'] if (ctx.t,s,e) in oldx()]
    return answer(ABSENT,'Paired axes exclude regular deletions. Any remaining repair has a short logical.',
                  excluded_weights=sorted(possible),exceptional_classes=len(exceptional),
                  projection_minimum=cert['projection_minimum'],previous=old,
                  minimum_incidence_limit=min(exceptional.values(),default=None),
                  evidence='axes_check.py, axes.json and MAP2-CONX/THEOREM.md',
                  verification='ROUTINE3 paired-axis certificate and COVER2 weight proof')

def previous_child(ctx,p,g,e,archived=False):
    """Recompute the saved deletions using CONX's own half-space masks."""
    n,k,d=ctx.t
    if not set(p['x']).intersection({'CB256_222','CT256_222'}) and p['id']!='CB-a-1139':return None
    if not ((n,e) in [(221,1),(221,2),(222,2)] and k<=n-34 and d<=7 and k>0):return None
    ext,perm=translated(p,g)
    T=proof(X/('half2.json' if n==222 else 'half1.json'))['mask']
    if n==221 and e==2:T|=1<<next(z.bits(z.low(256)^T))
    refs=[]
    for alias in p['x']+ext:
        f=X/f'checks/{alias}_{n}_e{e}.json'
        if not f.exists():continue
        q=proof(f)
        assert q['deleted']==list(z.bits(T)) and q['sha256']==conx()[alias]['sha']
        assert q['added']==list(range(n-e,n))
        refs.append(q)
    assert refs
    if perm:T=sum(1<<perm[i] for i in z.bits(T))
    m=n-e
    kept=z.low(256)^T
    rows=z.restrict(g,256,kept)
    H=cx.canonical(rows)
    assert m==kept.bit_count() and same_span(rows,H) and len(H)==34
    assert len(z.basis(z.gram(H,m)))==2*e
    raw,size=z.repair(H,m)
    assert n==size
    validate(n,n-34,raw)
    if perm:
        # Transport the proven repair explicitly, then verify both inclusions.
        original=refs[0]['deleted']
        old=[i for i in range(256) if i not in original]
        order=sorted(range(m),key=lambda i:perm[old[i]])
        tr=str.maketrans('XYZ','XZY')
        def transport(s):return ''.join(s[i] for i in order).translate(tr)+s[m:]
        raw=list(map(z.pack,map(transport,refs[0]['raw'])))
        assert same_span(H,z.restrict(raw,n,z.low(m)))
        validate(n,n-34,raw)
    else:
        for q in refs:assert q['raw']==lines(n,raw)
    final=cx.coset_checks(raw,n,n-k)
    validate(n,k,final)
    if archived:
        assert not perm and k==n-36
    else:assert direct_cached(ctx,n,raw,7)
    if k==n-36 and not perm:
        for q in refs:
            assert q['final']==lines(n,final)
            for group,key in ((raw,'raw_proof'),(final,'final_proof')):
                y=z.pack(q[key]['logical'])
                assert logical(n,group,y) and z.wt(y,n)==7
                assert q[key]['lower']==7 and q[key]['unique_through_three']==sum(math.comb(n,i)*3**i for i in range(4))
        if not archived:assert direct_cached(ctx,n,final,7)
    reason='Direct pure distance >=7 on repaired child'
    if k==n-36 and not perm:reason+=' and final child, weight-seven logical on both'
    if archived:reason='MAP2-CONX direct distance receipts matched to rebuilt raw and final matrices'
    prefix='map_x_' if archived else 'x_'
    return ctx.save(f'{prefix}{p["id"]}_e{e}',p,raw,final,reason,previous=[q['parent'] for q in refs],
                    deleted=list(z.bits(T)),repair_sites=list(range(m,n)),gram_rank=2*e,
                    repaired_rows=lines(n,raw),appended=lines(n,final[len(raw):]),
                    unique_through_three=sum(math.comb(n,i)*3**i for i in range(4)))

def patterns_for(g,N):
    # A Gram matrix on any eight combinations gives a rank lower bound.
    # The first eight unmodified rows sometimes all use the same Pauli.
    rng=random.Random(20261228+N)
    cols=z.columns([z.lin(g,rng.getrandbits(len(g))) for _ in range(8)],N)
    return [sum((((x if b>>i&1 else 0)^(b if x>>i&1 else 0)))<<(8*i) for i in range(8)) for x,b in cols]

def trials(ctx,p,g,e,t):
    N=p['n']
    n,k,d=ctx.t
    m=n-e
    if m<=0 or k==0 or not p['k']:return answer(UNKNOWN,'Outside direct logical route')
    if p['r']<2*e:return answer(ABSENT,'Gram rank cannot exceed parent rank')
    total=math.comb(N,t)
    full=total<=4096
    small=patterns_for(g,N)
    limit=4096 if full else 384
    def masks():
        if full:
            yield from itertools.combinations(range(N),t)
            return
        if p['id']=='TWD257' and e==1:
            rep=point_lists()['masks'].get(str(t))
            if rep:yield list(z.bits(int(rep,16)))
        rng=random.Random(20261228+N*101+t)
        for i in range(32):yield [(i+j)%N for j in range(t)]
        for _ in range(limit-32):yield rng.sample(range(N),t)
    count=hits=attempts=unproved=0
    for S in masks():
        if ctx.remaining()<=0 or attempts>=16 or hits>=64:break
        count+=1
        v=cut.add(small[i] for i in S)
        if len(z.basis((v>>(8*i))&255 for i in range(8)))>2*e:continue
        mask=z.low(N)^sum(1<<i for i in S)
        raw=cx.canonical(z.restrict(g,N,mask))
        G=z.gram(raw,m)
        if len(z.basis(G))!=2*e or len(raw)>n-k:continue
        hits+=1
        for aux in cx.variants(G):
            if attempts>=16 or ctx.remaining()<=0:
                unproved+=1
                break
            Q,size=z.repair(raw,m,aux)
            assert size==n and same_span(raw,z.restrict(Q,n,z.low(m)))
            validate(n,n-len(Q),Q)
            attempts+=1
            found=direct_cached(ctx,n,Q,d)
            if not found and d==5 and attempts<=2:
                err=cx.lowchild(Q,n,d)
                if err:
                    assert logical(n,Q,err) and z.wt(err,n)<d
                    continue
                found=True
            if not found:
                unproved+=1
                continue
            final=reduce_dimension(n,Q,k)
            return ctx.save(f'x_{p["id"]}_e{e}',p,Q,final,
                     'Direct syndrome test on raw repair, then subcode',
                     deleted=sorted(S),repair_sites=list(range(m,n)),gram_rank=2*e,
                     repaired_rows=lines(n,Q),appended=lines(n,final[len(Q):]))
    info=dict(deletions_tested=count,deletions_total=total,rank_hits=hits,
              repairs_tested=attempts,unresolved_repairs=unproved)
    if full and count==total and not unproved:
        return answer(ABSENT,'Every deletion excluded by rank or a short logical for every repair class',**info)
    return answer(UNKNOWN,'Bounded deletions or unproved repair distance',**info)

def construct(ctx,p,e):
    n,k,d=ctx.t
    N=p['n']
    t=N-n+e
    if n<=e or t>N or not k:return answer(UNKNOWN,'Outside direct positive-k construction')
    g=read_parent(p)
    hit=previous_child(ctx,p,g,e)
    if hit:return hit
    row=points_bound(p,t,e)
    if row:return row
    row=projection(p,g,t,e)
    if row:
        row['previous']=[s for s in p['x'] if (ctx.t,s,e) in oldx()]
        return row
    row=paired_bound(ctx,p,t,e)
    if row:return row
    prior=earlier(ctx,p,g,e)
    if prior:return prior
    return trials(ctx,p,g,e,t)
