"""Shared input checks, provenance and output conventions."""
from pathlib import Path
import csv, io, json, hashlib, time, math, re, itertools, os
from functools import lru_cache
import limits
import binary as z
import cut
import addition as add
import repair as cx

ROOT=Path(__file__).resolve().parent
C,A,X=[ROOT/'vendor'/('MAP2-'+s) for s in ('COVER2','ONECHECK','CONX')]
MAP=Path(os.environ.get('ROUTINE3_MAP_DIR', str(Path(__file__).resolve().parent/'map')))  # folder holding MAP.csv (edition 2 of the map); --map overrides
REACHED='reached'
ABSENT='proved absent'
UNKNOWN='undecided'
def require(ok,msg):
    if not ok:
        raise ValueError(msg)

def digest(data):
    return hashlib.sha256(data).hexdigest()

def put(path,data):
    path.write_text(json.dumps(data,indent=2,ensure_ascii=True)+'\n',encoding='utf8')

def records(blob):
    return list(csv.DictReader(io.StringIO(blob.decode('utf-8-sig'),newline='')))

@lru_cache(None)
def manifest():
    return json.loads((ROOT/'SOURCES.json').read_bytes())

def frozen(path):
    data=path.read_bytes()
    require(digest(data)==manifest()[path.relative_to(ROOT).as_posix()][1],f'Changed evidence {path}')
    return data

def proof(path):
    return json.loads(frozen(path))

def lines(n,g):
    return [z.pauli(x,n) for x in g]

def asbytes(n,g):
    return ''.join(s+'\n' for s in lines(n,g)).encode('ascii')

def decode(data,n):
    txt=data.decode('utf-8-sig').splitlines()
    rows=[''.join(s.split()).upper() for s in txt if s.strip()]
    require(len(rows)<=2048 and all(len(s)==n and not set(s)-set("IXYZ") for s in rows),
            f'Expected up to 2048 rows of {n} Pauli letters (I X Y Z)')
    return [z.pack(s) for s in rows]

def validate(n,k,g,independent=True):
    require(all(0<=v<1<<(2*n) for v in g),'Check out of range')
    b=cut.independent(g)
    require(len(b)==n-k,f'Expected rank {n-k}, measured {len(b)}')
    require(not independent or len(b)==len(g),'Dependent parent or child')
    require(not any(z.gram(b,n)),'Checks do not commute')
    return b

def candidate(path,n,k,d):
    require(1<=n<=512 and 0<=k<=n and 1<=d<=n,'Require 1 <= n <= 512, 0 <= k <= n, 1 <= d <= n')
    require(path.stat().st_size <= 2097152,'Input exceeds 2 MiB')
    data=path.read_bytes()
    rows=decode(data,n)
    b=validate(n,k,rows,False)
    return b,dict(file=str(path.resolve()),sha256=digest(data),n=n,k=k,claimed_d=d,
                  rank=len(b),commuting=True,rows=len(rows),distance='claim only, candidate distance is a later test')

def same_span(g,h):
    return len(z.basis(g))==len(z.basis(h))==len(z.basis(g+h))

def contained(g,h):
    return len(z.basis(h))==len(z.basis(g+h))

def stamp(n,g):
    return digest(asbytes(n,cut.stable(n,g)))

def logical(n,g,x):
    return not any(z.sym(x,y,n) for y in g) and bool(z.red(z.elim(g),x))

def active(n,g):
    p=z.elim(g)
    pad=[]
    for i,(x,y) in enumerate(z.columns(g,n)):
        if not x or not y or x==y:
            if any(not z.red(p,u<<i) for u in (1,1<<n,1+(1<<n))):
                pad.append(i)
    if not pad:return n,g,[]
    h=cut.independent(z.restrict(g,n,z.low(n)^sum(1<<i for i in pad)))
    validate(n-len(pad),n-len(g),h)
    return n-len(pad),h,pad

def reduce_dimension(n,g,k):
    # Add a commuting basis vector outside the check space. No logical
    # below the old lower bound can appear in the smaller code.
    h=g[:]
    if len(h)>n-k:raise ValueError('Insufficient raw dimension')
    if len(h)<n-k:
        for v in z.null([z.swap(x,n) for x in h],2*n):
            if not any(z.sym(x,v,n) for x in h) and z.red(z.elim(h),v):
                h.append(v)
                if len(h)==n-k:break
        # A fixed basis can run out of usable elements after a new constraint.
        while len(h)<n-k:
            p=z.elim(h)
            h.append(next(v for v in z.null([z.swap(x,n) for x in h],2*n) if z.red(p,v)))
    return validate(n,k,h)

def word_id(row):
    return (int(row['n']),int(row['k']),int(row['d']))

def table_rows(path):
    return records(frozen(path))

@lru_cache(None)
def catalog():
    b=(ROOT/'catalog.json').read_bytes()
    require(digest(b)==(ROOT/'catalog.sha256').read_text().strip(),'Parent catalog changed')
    return json.loads(b)

@lru_cache(None)
def conx():
    return proof(X/'parents.json')

@lru_cache(None)
def oldx():
    return {(word_id(r),r['matrix_id'],int(r['e'])):r for r in table_rows(X/'CONX.csv') if r['part']=='X'}

@lru_cache(None)
def olda():
    return {r['parent_id']:r for r in table_rows(A/'ONECHECK.csv')}

def read_parent(p):
    n=p['n']
    if p['file']:
        data=frozen(ROOT/p['file'])
        g=decode(data,n)
    else:
        g=add.parse(ROOT/'fixtures/table125.html',125,113,3)[0]
        require(digest(frozen(ROOT/'fixtures/table125.html'))==proof(A/'controls.json')['sha256'],'125 source')
    validate(n,p['k'],g)
    require(stamp(n,g)==p['span'],'Parent span mismatch')
    return g

def answer(verdict,why,**kw):
    return dict(verdict=verdict,reason=why,**kw)

class Context:
    def __init__(self,t,g,folder,seconds,deep=False):
        self.t=t
        self.g=g
        self.folder=folder
        self.stop=time.perf_counter()+seconds
        self.deep=deep
        self.cache={}
        self.saved={}
    def remaining(self):
        return self.stop-time.perf_counter()
    def save(self,tag,p,raw,h,evidence,**route):
        n,k,d=self.t
        validate(n,k,h)
        require(contained(raw,h),'Child omits a required check')
        require(p['k']>0 and k>0,'k=0 distances require a separate state test')
        base=re.sub('[^A-Za-z0-9_.-]','_',tag)
        path=self.folder/(base+'.txt')
        payload=asbytes(n,h)
        if path.exists():require(path.read_bytes()==payload,'Conflicting child file')
        path.write_bytes(payload)
        require(decode(path.read_bytes(),n)==h,'Child readback failed')
        meta=dict(target=self.t,parent=p['id'],parent_span=p['span'],source=p['source'],
                  parent_parameters=[p['n'],p['k'],p['d']],child=path.name,
                  sha256=digest(payload),rank=len(h),raw_rank=len(raw),raw_k=n-len(raw),
                  commuting=True,raw_in_final=True,claimed_lower=d,proof=evidence,
                  same_span_as_candidate=same_span(h,self.g),**route)
        put(path.with_suffix('.json'),meta)
        return answer(REACHED,evidence,child=path.name,route=path.with_suffix('.json').name,
                      same_span_as_candidate=meta['same_span_as_candidate'])
