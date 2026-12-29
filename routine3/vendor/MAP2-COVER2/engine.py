from inventory import *
import ctypes as ct, time
lib=ct.CDLL(str(D/'compute.dll'))
U64=ct.c_uint64
lib.masks.argtypes=[ct.c_int,ct.c_void_p,ct.c_int,ct.c_int,ct.c_void_p,ct.c_void_p]
lib.stabilizers.argtypes=[ct.c_int,ct.c_void_p,ct.c_int,ct.c_void_p]
lib.masks.restype=lib.stabilizers.restype=None
def scan(n,b,l):
    L=(n+63)//64
    assert 0<L<=8 and b and -1<=l<=len(b) and (l>=0 or len(b)<=40)
    x=b''.join(y.to_bytes(L*8,'little') for y in b)
    c=(U64*(n+1))()
    z=ct.create_string_buffer(8*L*(n+1))
    lib.masks(L,x,len(b),l,z,c)
    assert sum(c)==(1<<(len(b)-1) if l<0 else comb(len(b),l))
    return {i:int.from_bytes(z[8*L*i:8*L*(i+1)],'little') for i,v in enumerate(c) if v}
def histogram(n,g):
    L=(n+63)//64
    assert 0<L<=8 and 0<len(g)<=32
    x=b''.join(((y&((1<<n)-1))|((y>>n)<<(64*L))).to_bytes(16*L,'little') for y in g)
    c=(U64*(n+1))()
    lib.stabilizers(L,x,len(g),c)
    a=list(c)
    assert sum(a)==1<<len(g) and a[0]==1
    return a
def direct(n,g):
    A=histogram(n,g)
    r=len(g)
    first=next(i for i in range(1,n+1) if A[i])
    if r==n:return first,A[first],first
    for j in range(1,n+1):
        t=coefs(n,A,j)
        assert t%(1<<r)==0 and t>>r>=A[j]
        if t>>r>A[j]:return j,(t>>r)-A[j],first
    raise AssertionError
def syst(p,order):
    b=p[:]
    coords=[]
    for pos in order:
        mask=1<<pos
        i=len(coords)
        j=next((k for k in range(i,len(b)) if b[k]&mask),None)
        if j is None:continue
        b[i],b[j]=b[j],b[i]
        v=b[i]
        b=[y^v if y&mask else y for y in b]
        b[i]=v
        coords.append(pos)
        if i+1==len(p):break
    assert len(coords)==len(p)
    mask=vec(coords)
    assert all(a&mask==1<<j for a,j in zip(b,coords))
    return b,coords
def minus_ones(n,p):
    q=[x for x in p if not (x&1)]
    rest=[x for x in p if x&1]
    return q+[rest[0]^x for x in rest[1:]]+[(1<<n)-1]
def receipt(code):
    f=D/'parents'/(code+'.txt')
    n,g=load(f)
    h,p=validate(n,g,n-len(g))
    return n,g,h,p
def inventory():
    base=read(D/'inventory.csv')
    if (D/'extra.csv').exists():base+=read(D/'extra.csv')
    return {r['parent_id']:r for r in base if r['parent_id']!='C6-t256'}
if __name__=='__main__':
    start=time.time()
    for tag in ('VOL164','CRICK255','OMAR78','CB-w-2044','CB-e-62305'):
        n,g,h,p=receipt(tag)
        print(tag,direct(n,g),round(time.time()-start,3))
        if len(p)<32:
            w=scan(n,minus_ones(n,p),-1)
            print('enum',len(p),sorted(set(w)|{n-j for j in w}),round(time.time()-start,3))
        for l in range(1,min(5,len(p)+1)):
            test=scan(n,p,l)
            assert all(x.bit_count()==k and not any(dot(v,x) for v in h) for k,x in test.items())
            if l<=2:assert set(test)=={add(y).bit_count() for y in itertools.combinations(p,l)}
    print('OK')
