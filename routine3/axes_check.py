"""Replay the Galindo argument of MAP2-CONX/THEOREM.md for the actual COVER2 bases."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from common import *
import paired as a
import collections,subprocess

def named(name):
    return next(p for p in catalog() if p['id']==name)

def axes(name):
    p=named(name)
    a.parents[name]=dict(n=255,S=lines(255,read_parent(p)),dim=p['c']['dim'])
    ax=a.Axis(name)
    assert ax.a==16 and ax.b in (10,11) and len(set(ax.X))==255 and min(ax.X)>0
    assert same_span(ax.R,read_parent(p))
    assert len(z.basis(u^z.lin(ax.J,u)^(1<<i) for i,u in enumerate(ax.J)))==ax.b
    return ax

def reference(ax):
    # Identify the 101-dimensional space used in the old proof inside
    # the actual 103-dimensional 256/214 shortening kernel in field order.
    R,T=a.founders()
    d=a.elim(R+T[:8])
    assert len(d)==101
    g=read_parent(named('CT-256-214-8'))
    _,P=cut.validate(256,g,214)
    def field(u):return sum(1<<a.F[i] for i in a.bits(u&z.low(255)))|(u>>255)
    Q=list(map(field,P))
    assert len(Q)==103 and contained(list(d.values()),Q)
    assert all(not z.red(d,a.field(v)) for v in ax.kernel)
    return d

def axis_constraints(ax):
    one,two,alt=ax.mclasses()
    assert set(one)==set(ax.X) and not alt and len(two)==math.comb(255,2)
    assert all(x in one and y in one for x,y in two)
    return [len(one),len(two),len(alt)]

def v_constraints(ax,D):
    b=ax.b
    # For every nonzero y, solve x y^T in the attainable V space with M=0.
    directions=[]
    for y in range(1,1<<b):
        r=len(z.basis(z.lin(ax.Vres[i*b:],y) for i in range(ax.a)))
        assert r in (0,ax.a)
        if r==0:directions.append(y)
    assert len(directions)==11-b
    # Pair differences may have arbitrary rows before this test.
    for x,u in itertools.combinations(ax.X,2):
        columns=[z.lin(ax.Vres,a.outer(v,1<<i,b)) for v in (x,u) for i in range(b)]
        assert len(z.basis(columns))==2*b-2*len(directions)
    if not directions:return 0
    y0,=directions
    J=lambda y:sum(a.par(r&y)<<i for i,r in enumerate(ax.J))
    for x,y in zip(ax.X,ax.Y):
        u=a.liftkey(ax,0,a.outer(x,y0,b),a.wedge(y,J(y),b)^a.wedge(y^y0,J(y^y0),b))
        assert u is not None and not a.red(D,a.field(u))
    wedges=[a.wedge(y,1<<i,b) for y in (y0,J(y0)) for i in range(b)]
    K=z.elim([v<<255 for v in wedges]+[(w<<255)|m for w,m in ax.wfree])
    assert all(not z.red(D,a.field(v)) for i,v in K.items() if i<255)
    return y0

def min_projection(ax):
    # Enumerate the projection modulo complements, as in COVER2.
    n=255
    mask=z.low(n)
    B=z.basis([v&mask for v in ax.R])
    assert len(B)==ax.a+ax.b and not z.red(z.elim(B),mask)
    assert same_span(B,[v>>n for v in ax.R])
    C=z.basis(x^mask if x&1 else x for x in B)
    assert len(C)+1==len(B)
    counts=cut.scan(n,C+[mask],-1)
    return min((set(counts)|{n-v for v in counts})-{0})

def incidence(ax):
    f=X/'cover6.exe'
    assert digest(f.read_bytes())==json.loads((ROOT/'paired_hashes.json').read_bytes())[f.name]
    assert max(ax.X)<1<<16 and max(ax.Y+ax.Z)<1<<ax.b
    data='\n'.join([str(ax.b)]+[f'{x} {y} {z0} {y^z0}' for x,y,z0 in zip(ax.X,ax.Y,ax.Z)])+'\n'
    out=subprocess.run([str(f)],cwd=ROOT,input=data,text=True,capture_output=True,
                       check=True,timeout=90,creationflags=subprocess.BELOW_NORMAL_PRIORITY_CLASS)
    T={}
    for row in out.stdout.splitlines():
        i,c5,c6,*sites=map(int,row.split())
        assert len(sites)==255 and sum(sites)==5*c5+6*c6 and min(sites)>=0
        T[i]=(c5+c6,sites)
    assert set(T)==set(range(1<<ax.b)) and not T[0][0]
    return T

def certify(name,classes=None):
    p=named(name);ax=axes(name);D=reference(ax)
    if classes is None:classes=axis_constraints(ax)
    else:assert ax.X==axes('B-GAL213').X
    print(name,classes,limits.usage(),flush=True)
    y0=v_constraints(ax,D)
    dist=min_projection(ax)
    print(name,'direction',y0,'projection minimum',dist,flush=True)
    wanted={}
    tally=collections.Counter()
    words=[w for w,m in ax.wfree]
    assert len(z.basis(words))==len(words)<=20
    for w in z.span(words):
        r=a.Wrank(w,ax.b)
        if r not in (2,4):continue
        u=a.liftkey(ax,0,0,w)
        assert u is not None
        extra=bool(z.red(D,a.field(u)))
        tally[r,extra]+=1
        if extra:
            assert r==4
            wanted[w]=None
    if wanted:
        T=incidence(ax)
        for w in wanted:
            G=a.gram_from_w(w,ax.b)
            caps=[a.guarantee(T,[v for x,y in pairs for v in (x,y,x^y)]) for pairs in cx.variants(G)]
            assert len(caps)==10
            wanted[w]=min(caps)
    if name=='B-GAL213':
        old=proof(X/'obstructionGAL213.json')['guarantees']
        assert len(wanted)==25 and all(old[str(k)]==v for k,v in wanted.items())
    ans=dict(parent=name,span=p['span'],projection_minimum=dist,
             rank_one_direction=y0,M=classes,gram_kernel=len(ax.kernel),
             W_dimension=len(words),W_rank2=tally[2,False],W_regular_rank4=tally[4,False],
             exceptional_rank4=wanted,minimum_incidence=min(wanted.values(),default=None))
    print(name,dict(tally),'incidence',collections.Counter(wanted.values()),limits.usage(),flush=True)
    return ans

if __name__=='__main__':
    cases={}
    for name in ['B-GAL213','GALINDO255','B-GAL212','GALINDO255-212']:
        cases[name]=certify(name,None if not cases else cases['B-GAL213']['M'])
    put(ROOT/'axes.json',dict(cases=cases,resources=limits.usage()))
