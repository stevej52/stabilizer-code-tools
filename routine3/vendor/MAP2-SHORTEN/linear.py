"""Binary Pauli and puncture-space operations. Python 3.12 -B, failures are fatal."""
import sys,os,ctypes,hashlib,json,csv,itertools,collections
from pathlib import Path
if not __debug__: raise ValueError("Run without -O")
if os.name=="nt":
    kernel=ctypes.windll.kernel32
    assert kernel.SetPriorityClass(ctypes.c_void_p(-1),0x4000)
    assert kernel.GetPriorityClass(ctypes.c_void_p(-1))==0x4000
HERE=Path(__file__).resolve().parent
F=HERE.parent
C=F/'CAND6'
P=F/'PUBLIC1'
import os
MAP=Path(os.environ.get('ROUTINE3_MAP_DIR', str(Path(__file__).resolve().parent/'map')))
OLD=MAP.parent/'map'
def read(p):
    with p.open('r',encoding='utf-8-sig',newline='') as file:return list(csv.DictReader(file))
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def bits(x):
    while x:
        b=x&-x
        yield b.bit_length()-1
        x^=b
def vec(ix):return sum(1<<i for i in ix)
def add(xs):
    a=0
    for x in xs:a^=x
    return a
def basis(rows):
    piv={}
    for a in rows:
        while a:
            j=a.bit_length()-1
            if j not in piv:
                piv[j]=a
                break
            a^=piv[j]
    return list(piv.values())
def rank(rows):return len(basis(rows))
def perp(rows,n):
    b=sorted(basis(rows))
    assert not b or b[-1]<1<<n
    used={a.bit_length()-1 for a in b}
    for i in sorted(set(range(n))-used):
        v=1<<i
        for a in b:
            if (v&a).bit_count()&1:v|=1<<(a.bit_length()-1)
        yield v
def dot(a,b):return (a&b).bit_count()&1
def decode(lines):
    n=len(lines[0])
    assert all(len(s)==n and set(s)<=set('IXZY') for s in lines)
    return n,[vec(i for i,a in enumerate(s) if a in 'XY')|(vec(i for i,a in enumerate(s) if a in 'ZY')<<n) for s in lines]
def load(p):return decode(p.read_text().splitlines())
def letters(n,x):
    return ''.join('IXZY'[((x>>i)&1)+2*((x>>(i+n))&1)] for i in range(n))
def wt(n,x):return (((x>>n)|x)&((1<<n)-1)).bit_count()
def check(n,rows):
    assert rows and max(rows)<1<<(2*n)
    m=(1<<n)-1
    prod=[((a&(b>>n))^(b&(a>>n)))&m for a,b in itertools.combinations(rows,2)]
    assert all(x.bit_count()%2==0 for x in prod)
    return basis(prod)
def validate(n,rows,k):
    assert len(rows)==rank(rows)==n-k
    h=check(n,rows)
    p=list(perp(h,n))
    assert len(p)==n-len(h)==rank(p)
    assert not any(dot(x,y) for x in p for y in h)
    assert rank(p+[2**n-1])==len(p)
    return h,p
def restrict(n,rows,mask):
    ix=list(bits(mask))
    return len(ix),[vec(j for j,i in enumerate(ix) if x>>i&1) | (vec(j for j,i in enumerate(ix) if x>>(n+i)&1)<<len(ix)) for x in rows]
def spectrum(p):
    out={0:0}
    v=0
    for i in range(1,1<<len(p)):
        v^=p[(i&-i).bit_length()-1]
        out.setdefault(v.bit_count(),v)
    return out
def control():
    n,g=load(C/'rebuilt'/'n256_k214_c_e86.txt')
    assert n==256
    h,p=validate(n,g,214)
    assert len(p)==103
    cut=F/'CUT256'
    w=next(t for t in read(OLD/'COVER.csv') if t['n']=='224' and t['k']=='182' and t['by']=='CUT256')
    assert w['d']=='8'
    R=int(json.loads((cut/'masks.json').read_text())['e86']['32'],16)
    assert R.bit_count()==32 and not any(dot(x,R) for x in h)
    q,a=restrict(n,g,(2**n-1)^R)
    validate(q,a,182)
    b=load(cut/w['witness_file'])[1]
    assert q==224 and rank(a+b)==rank(b)==42
    no=next(t for t in read(OLD/'TABLE-SOURCES-STATUS.csv') if t['n']=='167' and t['k']=='125')
    assert '256/214/8=no' in no['sources_tested'].split(';')
    assert rank(h+[2**n-1])==len(h) and all(not(x.bit_count()&1) for x in p)
    assert 167%2==1
    print('PASS 256/214/8, dim P=103. COVER 224/182/8 matches witness row space, delete',hex(R))
    print('PASS TABLE-SOURCES-STATUS 167/125/8 excluded by all-ones in product span')
if __name__=='__main__':control()
