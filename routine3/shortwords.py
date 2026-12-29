"""Bounded adapter to MAP2-ONECHECK/join.cpp. No work files, no threads."""
from common import *
import ctypes as ct

U=ct.c_uint64

@lru_cache(None)
def native():
    f=A/'bounded_join.dll'
    assert digest(f.read_bytes())==json.loads((ROOT/'join_hashes.json').read_bytes())[f.name]
    lib=ct.CDLL(str(f))
    lib.short_words.argtypes=[ct.c_int,ct.c_int,ct.POINTER(U),U,ct.POINTER(U),ct.POINTER(U)]
    lib.short_words.restype=ct.c_int
    return lib

def unpack(n,a):
    v=0
    while a:
        word=a&1023
        i=word>>2
        assert i<n and word&3
        v|=((word&1)|(((word>>1)&1)<<n))<<i
        a>>=10
    return v

def words(n,g,w,cap=80000):
    if not 1<=w<=min(n,8) or n>256 or len(g)>64:return [],False
    size=sum(math.comb(n,i)*3**i for i in range(1,w//2+1))
    probes=sum(math.comb(s,w//2+1)*3**(w//2+1) for s in [n//2,n-n//2]) if w%2 else 0
    if size>26_000_000 or probes>75_000_000:return [],False
    assert 1<=cap<=200000
    col=(U*(3*n))(*(s for entry in add.v.paulis(n,g) for s,_ in entry))
    out=(U*(2*cap))()
    info=(U*3)()
    code=native().short_words(n,w,col,cap,out,info)
    assert code in (0,1) and info[0]<=cap
    if not code:assert info[1]==probes and info[2]==size+1
    else:assert info[0]==cap
    E=set()
    b=z.elim(g)
    G=list(map(lambda x:z.swap(x,n),g))
    for j in range(info[0]):
        v=unpack(n,out[2*j])|unpack(n,out[2*j+1])
        assert 0<z.wt(v,n)<=w and all(not z.par(x&v) for x in G)
        if z.red(b,v):E.add(v)
    return sorted(E),code==0
