from gal import *
import subprocess,itertools
def founders():
    R,Y=spaces()
    T=Y[27]+[trace(45,j) for j in range(8)]+Y[85]
    assert len(basis(R+T))==111
    return R,T
def classify():
    # Leaders for scaling and squaring via coefficient log orbits.
    R,T=founders()
    red0=elim([u<<18 for u in R]+[(v<<18)|(1<<i) for i,v in enumerate(T)])
    reps=[]
    for e,length in [(27,8),(45,8),(85,2)]:
        vec=[0]+[red(red0,trace(e,i*(255//low(length)))<<18) for i in range(low(length))]
        assert len(set(vec))==1<<length
        reps.append(vec)
    def shift(j,g,k,o):return 0 if not j else 1+((j-1)*2**g+k)%o
    seen=set()
    for a,b,c in itertools.product(range(256),range(256),range(4)):
        if (a,b,c) in seen:continue
        q=reps[0][a]^reps[1][b]^reps[2][c]
        orb={(shift(a,j,27*i,255),shift(b,j,45*i,255),shift(c,j,i,3)) for j in range(8) for i in range(255)}
        assert not seen&orb
        seen.update(orb)
        yield q,len(orb)
    assert len(seen)==1<<18
def report():
    R,T=founders()
    Q=dict(classify())
    z='\n'.join(map(str,[*tr(T,256),*Q]))+'\n'
    out=subprocess.check_output(['quartics.exe'],input=z.encode())
    result=[]
    for s in out.splitlines():
        i,g=map(int,s.split());w=lin(T,i).bit_count()%4
        result.append((i,g,w,Q[i]))
    assert sum(v[3] for v in result)==1<<18
    for h in [0,2]:
        Z=[a for a in result if a[2]==h and a[0]]
        print(h,len(Z),sorted(Z,key=lambda x:x[1])[:10])
    dump('gal_bounds.json',result)
def validate(k):
    ax=Axis(k);a,b=ax.a,ax.b
    R,T=founders()
    A=ax.R[:a];B=[u&low(255) for u in ax.R[2*a:]]
    C=[sum(1<<i for i in range(255) if F[-i*5%255]>>j&1) for j in range(8)]+[low(255)]
    H=[x&y for x in A for y in A+C]
    ker=null(H,255)
    assert len(basis([field(u) for u in ker]+R+T))==len(ker)==111
    D=elim([v<<b for v in A]+[(v<<b)|(1<<j) for j,v in enumerate(B)])
    z=[red(D,g<<b) for g in C]
    assert len(basis(z))==9 and max(z)<1<<b
    print(k,'dim',len(ker),'D complements',z,flush=True)
    assert len(basis(u^lin(ax.J,u)^(1<<i) for i,u in enumerate(ax.J)))==b
    # M candidates. Every correction supported on a pair of A columns must vanish on C.
    one,two,alt=ax.mclasses()
    assert set(one)==set(ax.X) and len(two)==math.comb(255,2) and not alt
    h=len(null(z,b))
    print(k,'M',len(one),len(two),len(alt),flush=True)
    for y in range(1,1<<b):
        if any(par(j&y) for j in z):
            assert len(basis(lin(ax.Vres[i*b:],y) for i in range(a)))==a
    top=0
    for u in ax.X:
        for v in ax.X:
            if u>=v:continue
            cols=[lin(ax.Vres,outer(x,1<<j,b)) for x in (u,v) for j in range(b)]
            d=elim((w<<(2*b))|(1<<i) for i,w in enumerate(cols))
            for i,w in d.items():
                if i<2*b:
                    assert all(not par(j&w) and not par(j&(w>>b)) for j in z)
            top=max(top,2*b-len(basis(cols)))
    print(k,'max V correction dim',top,flush=True)
if __name__=='__main__':
    if len(sys.argv)==1:report()
    else:
        for k in sys.argv[1:]:validate(k)
