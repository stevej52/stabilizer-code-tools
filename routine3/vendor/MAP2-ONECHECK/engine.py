from catalog import *
import struct,subprocess,time
from functools import lru_cache
from collections import Counter
from operator import xor
from functools import reduce as fold
from math import comb
for sub in ['work','lists','proofs','checks','children']:Path(sub).mkdir(exist_ok=True)
def canonical(g):
    b=v.span(g)
    for i in sorted(b):
        for j in b:
            if j>i and (b[j]>>i)&1:b[j]^=b[i]
    return tuple(b[i] for i in sorted(b))
def key(g):return hashlib.sha256(str(g).encode()).hexdigest()[:22]
def cols(n,g):return [v.vec(j for j,a in enumerate(g) if a>>i&1) for i in range(n)]
def dual(a,b):
    # Decompose each A syndrome into a part in span(B) and a quotient.
    vals={}
    for j in b+a:
        x=j
        for i in sorted(vals,reverse=True):
            if x>>i&1:x^=vals[i]
        if x:vals[x.bit_length()-1]=x
    dim=v.rank(b)
    def coord(x):
        z=0
        for i in sorted(vals,reverse=True):
            if x>>i&1:x^=vals[i];z|=1<<order[i]
        assert not x
        return z
    order={i:t for t,i in enumerate(vals)}
    p=list(map(coord,a))
    u=list(map(coord,b))
    assert max(u)<1<<dim and dim<=64
    return [x>>dim for x in p],[x&v.low(dim) for x in p],u
def run(n,w,q,arr,args=()):
    k=key([n,w,q,arr,args])
    dest='work/'+k+'.dat'
    info=dest+'.json'
    if not Path(info).exists():
        assert max(arr)<1<<64
        start=time.monotonic()
        cmd=[str(root/'join.exe'),dest,*map(str,args)]
        out=subprocess.check_output(cmd,text=True,input=f'{n} {w} {q}\n'+' '.join(map(str,arr))+'\n',creationflags=subprocess.BELOW_NORMAL_PRIORITY_CLASS)
        entries,probes,count=map(int,out.split())
        assert Path(dest).stat().st_size==16*count
        save(info,dict(n=n,w=w,q=q,f=dest,extra=args,entries=entries,probes=probes,count=count,seconds=round(time.monotonic()-start,3)))
        print(n,w,q,args[1:],entries,probes,count,round(time.monotonic()-start,2),flush=True)
    return load(info)
def pairs(r):return struct.iter_unpack('<QQ',Path(r['f']).read_bytes())
def decode(x,n):
    r=0
    while x:
        t=x&1023
        r|=((t&1)+((t>>1&1)<<n))<<(t>>2)
        x>>=10
    return r
def getfull(n,h,w,cert):
    r=run(n,w,3,[x for p in v.paulis(n,h) for x,_ in p]);cert.append(r)
    return {decode(x,n)|decode(y,n) for x,y in pairs(r)}
def rotate(x,n):
    z=x>>n
    return z|(((x^z)&v.low(n))<<n)
def scale(n,h):return v.rank(h+[rotate(x,n) for x in h])==len(h)
def inflate(u,c,n):return (u if c&1 else 0)|((u<<n) if c&2 else 0)
def shape(n,g):
    p=v.paulis(n,g)
    return [[s[k][0] for s in p] for k in range(3)]
def mixed(n,h,w,cert,skip_pure=False):
    cyclic3=scale(n,h)
    E=set()
    syn=shape(n,h)
    for f in range(1 if cyclic3 else 3):
        a,b=1+f,1+(f+1)%3
        if not skip_pure:
            P=canonical(v.vec(i for i,x in enumerate(syn[f]) if x>>j&1) for j in range(len(h)))
            mw=w-(w%2 if parity(n,list(P)) else 0)
            r=run(n,mw,1,cols(n,P));cert.append(r)
            E.update(inflate(decode(x,n)|decode(y,n),a,n) for x,y in pairs(r))
        q,A,B=dual(syn[f],syn[b-1])
        limit=2*w//3
        ax=run(n,limit,1,q);cert.append(ax)
        sizes=Counter((decode(x,n)|decode(y,n)).bit_count() for x,y in pairs(ax))
        for m in sorted(sizes):
            assert m>0 and w-m<=6,(n,m,w,sizes)
            end=w-m
            rr=run(n,w,1,B+A,(ax['f'],m,m,(m+1)//2,min(5,end)));cert.append(rr)
            if end==6:
                rr2=run(n,w,1,B+A,(ax['f'],m,m,6,6));cert.append(rr2)
                for x,y in pairs(rr2):
                    u=z=0
                    for i in range(m):
                        bit=1<<((x>>(8*i))&255)
                        u|=bit
                        if x>>(48+i)&1:z|=bit
                    z|=decode(y,n)
                    E.add(inflate(u,a,n)^inflate(z,b,n))
            for x,y in pairs(rr):
                u=z=0
                for i in range(m):
                    bit=1<<((x>>(8*i))&255)
                    u|=bit
                    if y>>i&1:z|=bit
                z|=decode(y>>8,n)
                E.add(inflate(u,a,n)^inflate(z,b,n))
    if cyclic3:
        E.update([rotate(x,n) for x in E])
        E.update([rotate(x,n) for x in E])
    return E
def writebits(path,n,ee):
    width=(2*n+7)//8
    with Path(path).open('wb') as f:
        for x in sorted(ee):f.write(x.to_bytes(width,'little'))
def readbits(path,n):
    width=(2*n+7)//8
    data=Path(path).read_bytes()
    assert len(data)%width==0
    return [int.from_bytes(data[i:i+width],'little') for i in range(0,len(data),width)]
def controls():
    assert load('controls.json')['child_d']==4
    for name in ('random','positive'):
        g=[v.pack(t) for t in Path('control-'+name+'.txt').read_text().split()]
        for h in ([g] if name=='random' else [g[:-1],g]):
            e,p=small(125,h)
            E=getfull(125,h,3,[])
            assert set(e)==E
            if h==g and name=='positive':
                z={x^y for vals in p.values() for (i,j,x),(l,m,y) in it.combinations(vals,2) if j<l}
                assert z==getfull(125,h,4,[])
    print('native controls OK')
def trial(n,k,w):
    g,d,desc,fp=ct(n,k)
    m,h,keep=strip(n,g,k)
    cert=[]
    E=mixed(m,h,w,cert)
    assert all(v.orth(h,swap(m,x)) for x in E)
    print('RESULT',n,k,Counter(wt(m,x) for x in E),flush=True)
    writebits(f'work/test_{n}_{k}.bin',m,E)
    save(f'work/test_{n}_{k}.json',cert)
if __name__=='__main__':
    if len(sys.argv)==1:controls()
    else:trial(*map(int,sys.argv[1:]))
