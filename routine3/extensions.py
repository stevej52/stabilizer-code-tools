"""One to three added stabilizer checks. Never infer absence from failed trials."""
from common import *
from certificates import binding, replay, readwords, verify_odd, verify_words
from shortening import direct
import random

def enumerate_short(n,g,d,ctx,can_join=True):
    """Every non-check below d, or a prefix explicitly flagged incomplete."""
    if d<=1:return [],True
    if d==4 and n<=160:
        ee,pairs=add.small(n,g)
        return ee,True
    half=(d-1)//2
    other=d-1-half
    size=lambda t:sum(math.comb(n,i)*3**i for i in range(min(n,t)+1))
    if size(half)>490000 or size(other)>950000:
        if can_join and ctx.remaining()>15:
            from shortwords import words
            return words(n,g,d-1)
        return [],False
    E=cx.single(g,n)
    tab={}
    for i in range(half+1):
        for a,x in cx.errors(E,i):
            tab.setdefault(a,[]).append(x)
    found=set()
    b=z.elim(g)
    attempts=0
    for i in range(other+1):
        for a,y in cx.errors(E,i):
            for x in tab.get(a,()):
                attempts+=1
                if attempts>1500000 or len(found)>=64000 or (attempts%4096==0 and ctx.remaining()<=0):
                    return sorted(found),False
                if x!=y and z.red(b,x^y):found.add(x^y)
    return sorted(found),True

def survives(n,h,words):
    P=z.elim(h)
    G=[z.swap(x,n) for x in h]
    return next((x for x in words if all(not z.par(x&y) for y in G) and z.red(P,x)),None)

def search(n,g,j,ee,ctx,complete,seed=1731):
    """Detect all listed logicals or absorb the offending class into the new span."""
    rng=random.Random(seed)
    if not ee:
        return reduce_dimension(n,g,n-len(g)-j),None,1
    if j==1:
        v=add.solve(n,g,ee)
        if v is not None:return g+[v],None,1
        odd=add.contradiction(n,g,ee[:1024])
        if odd:
            return None,odd,1
        # If no detector hits every word, a working single check must
        # coincide modulo the parent with at least one missed word.
        seen=set()
        b=z.elim(g)
        for y in ee:
            if ctx.remaining()<=0 or len(seen)>=2048:return None,None,len(seen)
            x=z.red(b,y)
            if x in seen:continue
            seen.add(x)
            if survives(n,g+[x],ee) is None:return g+[x],None,len(seen)
        return None,'all possible absorptions excluded',len(seen)
    prefix=ee[:min(2048,len(ee))]
    attempts=0
    for t in range(128 if complete else 32):
        if ctx.remaining()<=0:break
        attempts+=1
        h=g[:]
        for i in range(j-1):
            # Include trials absorbing a short class.
            if t%3==0:
                y=rng.choice(prefix)
                if any(z.sym(y,u,n) for u in h) or not z.red(z.elim(h),y):break
            else:
                b=z.null([z.swap(x,n) for x in h],2*n)
                y=z.lin(b,rng.getrandbits(len(b)))
                if not z.red(z.elim(h),y):break
            h.append(y)
        if len(h)!=len(g)+j-1:continue
        p=z.elim(h)
        left=[x for x in prefix if not any(z.sym(x,u,n) for u in h[len(g):]) and z.red(p,x)]
        v=add.solve(n,h,left) if left else reduce_dimension(n,h,n-len(h)-1)[-1]
        if v is None:continue
        if survives(n,h+[v],ee) is None:return h+[v],None,attempts
    return None,None,attempts

def extend(ctx,p):
    n,k,d=ctx.t
    j=p['k']-k
    assert p['n']==n and 1<=j<=3
    if not k:return answer(UNKNOWN,'State distance not covered by logical subcoding')
    g=read_parent(p)
    def accept(h,why,**info):
        assert contained(g,h)
        more=[]
        for x in h:
            if z.red(z.elim(g+more),x):more.append(x)
        assert len(more)==j
        return ctx.save('add_'+p['id'],p,g,h,why,appended=lines(n,more),**info)
    if p['d']>=d:
        return accept(reduce_dimension(n,g,k),'Parent lower bound and explicit subcode')
    if contained(g,ctx.g) and direct(n,ctx.g,d) and not p.get('control125'):
        return accept(ctx.g,'Candidate contains the public check space and passes the direct pure distance test')
    old=None
    for tag in p['a']:
        row=olda()[tag]
        if word_id(row)[:2]==(n,k) and int(row['d'])<=d:
            old=replay(ctx,p,g,tag)
            if old['verdict']==ABSENT:return old
    m,h,pads=active(n,g)
    ee,complete=enumerate_short(m,h,d,ctx,not old)
    if old and not complete:
        row,q,m,h=binding(p,old['matrix'],g,ctx)
        ee=readwords(A/q['prefix'],m)[:2048]
        verify_words(m,h,ee,d)
        complete=(len(ee)==int(row['active_short_logicals']) and len(set(ee))==len(ee)
                  and int(row['d'])==d and row['complete']=='yes')
    if not complete and not ee:
        return answer(UNKNOWN,'No complete short-word list within the enumeration cap',checks_added=j)
    found,neg,tries=search(m,h,j,ee,ctx,complete)
    info=dict(checks_added=j,active=m,short_words_tested=len(ee),complete=complete,trials=tries)
    if old:info['previous']=old
    if neg:
        assert j==1
        if isinstance(neg,dict):
            verify_odd(m,h,ee,neg,d)
            info['obstruction']=[(z.pauli(ee[u],m),z.pauli(ee[v],m)) for u,v in zip(neg['odd_indices'],neg['blockers'])]
        return answer(ABSENT,'Inconsistent one-check detector and every possible absorption excluded',**info)
    if found is None:
        return answer(UNKNOWN,'Bounded trials inconclusive. No exclusion inferred',**info)
    validate(m,k,found)
    assert survives(m,found,ee) is None and contained(h,found)
    fresh=direct(m,found,d)
    if not complete and not fresh:
        return answer(UNKNOWN,'Passed prefix only. Child distance unproved',**info)
    positions=[i for i in range(n) if i not in pads]
    def lift(x):
        return sum((1<<positions[i%m])<<(n if i>=m else 0) for i in z.bits(x))
    final=g+[lift(x) for x in found[len(h):]]
    validate(n,k,final)
    why='All short parent logicals detected or absorbed' if complete else 'Direct pure bound on active child'
    if p.get('control125') and (n,k,d)==(125,112,4):
        saved=proof(A/'controls.json')
        assert len(ee)==saved['positive_errors']==106 and z.pauli(final[-1],n)==saved['added']
        assert not add.small(n,final)[0]
        y=z.pack(saved['witness'])
        assert logical(n,final,y) and z.wt(y,n)==d
        info['logical_at_d']=saved['witness']
        why+=' | direct distance exactly four'
    return accept(final,why,**info)
