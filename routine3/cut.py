from pauli import *
import ctypes as ct
D=Path(__file__).resolve().parent/'vendor'/'MAP2-COVER2'
U64=ct.c_uint64
lib=ct.CDLL(str(D/'compute.dll'))
lib.masks.argtypes=[ct.c_int,ct.c_void_p,ct.c_int,ct.c_int,ct.c_void_p,ct.c_void_p]
lib.masks.restype=None
L=ct.CDLL(str(D/'radius.dll'))
L.six.argtypes=[ct.c_int,ct.c_void_p]
L.seven.argtypes=[ct.c_int,ct.c_int,ct.c_void_p]
short=ct.CDLL(str(D/'shortlow.dll'))
short.test.argtypes=[ct.c_int,ct.c_int,ct.c_void_p]
from math import comb
def flip(n,x):return (x>>n)|((x&((1<<n)-1))<<n)

# MAP2-COVER2\engine.py
def scan(n,b,l):
    L=(n+63)//64
    assert 0<L<=8 and b and -1<=l<=len(b) and (l>=0 or len(b)<=40)
    x=b''.join(y.to_bytes(L*8,'little') for y in b)
    c=(U64*(n+1))()
    z=ct.create_string_buffer(8*L*(n+1))
    lib.masks(L,x,len(b),l,z,c)
    assert sum(c)==(1<<(len(b)-1) if l<0 else comb(len(b),l))
    return {i:int.from_bytes(z[8*L*i:8*L*(i+1)],'little') for i,v in enumerate(c) if v}

# MAP2-COVER2\small.py
def group(n,g,p):
    fixed=sorted(x.bit_length()-1 for x in p if x.bit_count()==1)
    free=vec(fixed)
    b=basis(y&~free for y in p)
    assert (len(b)+len(fixed)==len(p))
    if b:
        j=next(bits(((1<<n)-1)^free))
        q=[x for x in b if x>>j&1]
        b=sorted([x for x in b if not (x>>j&1)]+[q[0]^v for v in q[1:]])+[((1<<n)-1)^free]
    return b,fixed
def fill(n,b,fixed,rep):
    full=(1<<n)-1-vec(fixed)
    out={}
    for x in rep.values():
        for y in (x,full^x):
            out.setdefault(y.bit_count(),y)
    t=dict(out)
    for j in range(1,len(fixed)+1):
        a=vec(fixed[:j])
        for v,y in out.items():t.setdefault(v+j,y|a)
    assert 0 in t and n in t and all(n-j in t for j in t)
    return t
def check_masks(n,h,w):
    for j,y in w.items():
        assert 0<=y<1<<n and y.bit_count()==j and all(not dot(x,y) for x in h),(n,j,hex(y))

# MAP2-COVER2\verify_child.py
def independent(g):
    out=[];p={}
    for a in g:
        x=a
        while x:
            i=x.bit_length()-1
            if i not in p:
                p[i]=x;out.append(a);break
            x^=p[i]
    return out
def check_rows(n,c):
    assert len(c)==rank(c)<=n and max(c)<1<<(2*n)
    assert all(not dot(flip(n,x),y) for x,y in itertools.combinations(c,2))
def checksum(n,c):
    return hashlib.sha256(b''.join(x.to_bytes((2*n+7)//8,'little') for x in c)).hexdigest()
def low(n,g,d):
    assert len(g)<64
    q=[]
    for i in range(n):
        a=vec(j for j,x in enumerate(g) if x>>(i+n)&1)
        b=vec(j for j,x in enumerate(g) if x>>i&1)
        q.extend([a,b,a^b])
    c=(U64*len(q))(*q)
    if d<6:return short.test(n,d,c)==0
    if d==6:return L.six(n,c)==0
    assert d==7
    return L.seven(n,len(g),c)==0

# MAP2-COVER2\inventory.py
def stable(n,g):
    v=sorted(basis(g))
    for i,x in enumerate(v):
        f=1<<(x.bit_length()-1)
        for j in range(i+1,len(v)):
            if v[j]&f:v[j]^=x
    return tuple(v)
