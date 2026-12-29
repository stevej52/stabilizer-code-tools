from binary import *
from functools import cache
from fractions import Fraction as F
@cache
def lp(t,d):
    # Distance distribution of centralizer projected to T (kernel of syndromes on T).
    X=list(range(d,t+1))
    def K(j,i):
        return sum((-1)**l*3**(j-l)*math.comb(i,l)*math.comb(t-i,j-l) for l in range(j+1))
    M=[list(map(F,[-K(j,i) for i in X]+[int(a==j) for a in range(1,t+1)]+[K(j,0)])) for j in range(1,t+1)]
    v=list(map(F,[-1]*len(X)+[0]*t+[1]))
    piv=list(range(len(X),len(X)+t))
    for it in range(500):
        c=next((i for i,x in enumerate(v[:-1]) if x<0),None)
        if c is None:break
        _,_,z=min((r[-1]/r[c],piv[a],a) for a,r in enumerate(M) if r[c]>0)
        piv[z]=c
        s=[a/M[z][c] for a in M[z]]
        for j,r in enumerate(M+[v]):
            if r[c]:
                q=r[c]
                for h,x in enumerate(s):r[h]-=q*x
        M[z]=s
    else:raise ValueError
    y=v[len(X):-1]
    assert all(a>=0 for a in y)
    assert all(sum(-a*K(j,i) for j,a in enumerate(y,1))>=1 for i in X)
    assert v[-1]==1+sum(a*K(j,0) for j,a in enumerate(y,1))
    return v[-1],y
def veto(t,d,e):
    if t<e:return 'fewer active deleted sites than repair sites'
    if t==e:return ''
    if t<d:return f'active t={t} < pure distance {d}, defect would be {t}'
    if t<=22:
        val,y=lp(t,d)
        if val<1<<(t-e):return f'LP({t},{d})={val} < 2^{t-e} on active sites'
    return ''
def prepare():
    D=json.loads((root/'MAP2-SHORTEN3/distances-b.json').read_text())
    R=json.loads((root/'MAP2-SHORTEN3/parents-b.json').read_text())
    p=json.loads(Path('parents.json').read_text())
    for k,x in p.items():
        g='/'.join(str(x[c]) for c in 'nkd')
        A=list(map(pack,x['S']))
        n=x['n']
        fixed=[i for i,pair in enumerate(columns(A,n)) if len(basis(pair))<2]
        assert all(any(not red(elim(A),v<<i) for v in [1,1<<n,(1<<n)|1]) for i in fixed)
        assert len(fixed)==x['fixed']
        if k.startswith('CT'):
            if g in D:
                a=D[g]
                assert x['S']==R[g]['rows'] and a['parent_sha256']==R[g]['sha256'] and a['logical_distance']>=x['d']
                assert D[a['active']]['pure_distance']>=x['d']
                x['purity']='MAP2-SHORTEN3/distances-b.json '+g
            elif k in ['CT128_68','CT128_103']:
                j='CT128_70' if k=='CT128_68' else 'CT128_105'
                assert len(basis(A+list(map(pack,p[j]['S']))))==len(A)
                x['purity']='check space contains '+j
            else:
                assert k=='CT241_193'
                x['purity']='table D only'
        else:
            assert x['pure']>=x['d'] or fixed
            x['purity']='MAP2-SHORTEN2-B, pure active core'
        x['pads']=fixed
    return p
def cases():
    p=prepare()
    H=json.load(open('scope.json'))['targets']
    for target in H:
        for k,x in p.items():
            if target not in x['pairs']:continue
            for e in [1,2]:
                t=x['n']-target[0]+e
                a=[veto(t-j,x['d'],e) for j in range(min(x['fixed'],t)+1)]
                yield k,x,target,e,t,' / '.join(a) if all(a) else ''
if __name__=='__main__':
    from collections import defaultdict
    a=defaultdict(list)
    rows=list(cases())
    for k,x,target,e,t,b in rows:
        if not b:a[k].append((target[0],e))
    print(len(rows),sum(bool(r[-1]) for r in rows))
    for k,L in a.items():
        print(k,len(L),L[:6])
    dump('lp.json',{f'{t}/{d}':[str(y),*[str(u) for u in v]] for t in range(5,23) for d in [5,6,7,8,9,12,13] if d<=t for y,v in [lp(t,d)]})
