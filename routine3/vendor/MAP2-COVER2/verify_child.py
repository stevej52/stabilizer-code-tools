"""Direct tests on restricted rows, including all low-distance children."""
from small import *
from parents import field
from dist import syndromes
from functools import lru_cache
L=ct.CDLL(str(D/'radius.dll'))
L.six.argtypes=[ct.c_int,ct.c_void_p]
L.seven.argtypes=[ct.c_int,ct.c_int,ct.c_void_p]
SL=ct.CDLL(str(D/'states.dll'))
SL.state.argtypes=[ct.c_int,ct.c_int,ct.c_void_p,ct.c_int,ct.c_void_p,ct.c_void_p,ct.c_void_p]
short=ct.CDLL(str(D/'shortlow.dll'))
short.test.argtypes=[ct.c_int,ct.c_int,ct.c_void_p]
def state_min(n,g):
    assert len(g)==n<=64
    if any(wt(n,x)==1 for x in g):return 1
    def chart(sites):
        pos=[j for i in sites for j in (i,i+n)]
        a,p=syst(g,pos+list(range(2*n)))
        v=dict(zip(p,a))
        q=[v.get(j,0) for j in pos]
        z=[0]
        for j,x in v.items():
            if j not in pos:z.extend([y^x for y in z])
        return q,z,len(sites)
    def buf(x):
        return b''.join(((y&((1<<n)-1))|((y>>n)<<64)).to_bytes(16,'little') for y in x)
    rng=random.Random(1013+n)
    for s in range(70):
        perm=rng.sample(range(n),n)
        # Avoid expanding a large kernel before testing its rank.
        if rank([x&vec(j for i in perm[:n//2] for j in (i,i+n)) for x in g])<n-3:continue
        halves=[chart(perm[:n//2]),chart(perm[n//2:])]
        if max(len(z) for q,z,m in halves)<=4:break
    best=100
    for level in range(1,9):
        for q,z,m in halves:
            out=(U64*2)();count=U64()
            v=SL.state(m,level,buf(q),len(z),buf(z),out,ct.byref(count))
            h=[1]+[0]*level
            for j in range(m):
                t=(1<<sum(bool(x) for x in q[2*j:2*j+2]))-1
                for l in range(level,0,-1):h[l]+=h[l-1]*t
            assert count.value==sum(h)*len(z)
            if v<best:
                y=int(out[0])|(int(out[1])<<n)
                assert wt(n,y)==v and rank(g+[y])==n
                best=v
        if best<=2*level+2:return best
    raise AssertionError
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
@lru_cache(None)
def tab():return J(T/'parents-b.json')
@lru_cache(None)
def extra_tabs():return J(D/'extra_tables.json')
def loc(tag):
    if tag.startswith('CT-'):
        t=tab()[tag[3:].replace('-','/')]
    elif tag.startswith('TAB-'):
        t=dict(extra_tabs()[tag],n=int(tag.split('-')[1]))
    else:return
    if not re.search(r'\[1\]:\s*\[\[256, (214, 8|222, 7|230, 6|198, 11|206, 10)\]\]',t['construction']):return
    if 'Punctur' in t['construction'] or 'punctur' in t['construction']:return
    rows=re.findall(r'Shortening of \[1\] at\s*\{([^}]*)\}',t['construction'])
    assert len(rows)<=1
    cut={int(i)-1 for i in re.findall(r'\d+',rows[0])} if rows else set()
    pts=[i for i in range(256) if i not in cut]
    if not len(pts)<=t['n']:return
    return pts
E,mul,powr,tr=field(8,0x11d)
def moment(n,labels,start,d,gamma):
    assert len(set(labels))==len(labels) and len(labels)<=n and (not start or 0 not in labels)
    out=[]
    for j in range(start,start+d-1):
        a=[powr(x,j) if j else 1 for x in labels]
        b=[mul(v,gamma) for v in a]
        out+=[vec(i for i,x in enumerate(b) if x>>z&1)|(vec(i for i,x in enumerate(a) if x>>z&1)<<n) for z in range(8)]
    return basis(out)
@lru_cache(None)
def roots_for(tag):
    n,g,h,P=receipt(tag)
    r=inventory_cached()[tag];d=int(r['d'])
    if tag=='CB-e-52616':
        # Triple alphabet at the same positions as verify_parents.split_proof.
        e,m,p,_=field(12,0x1053)
        u=(1,678,459)
        symbols={add(m(x,v) for x,v in zip(s,u)) for s in itertools.product([0,1,e[1365],e[2730]],repeat=3)}
        assert len(symbols)==64 and len({e[63*t] for t in range(65)})==65
        q=[]
        for j in range(29,37):
            z=[m(e[63*j*t%4095],p(m(a,x),8)) for a in (1,e[1365]) for t in range(65) for x in u]
            q+=[flip(195,vec(i for i,x in enumerate(z) if x>>l&1)) for l in range(12)]
        q=basis(q)
        assert rank(g+q)==len(g)==len(q)
        return 'GF4096 triple moments 29-36',q
    if tag in ('EDEL511-D6','EDEL512-D8'):
        e,m,p,tr1=field(9,0x211)
        assert len(set(e))==511 and not 0 in e and e[73] not in (0,1)
        start=int(n==511)
        q=[]
        for j in range(start,start+d-1):
            a=[p(x,j) if j else 1 for x in range(start,512)]
            b=[m(x,e[73]) for x in a]
            q+=[vec(i for i,x in enumerate(a) if x>>z&1)|(vec(i for i,x in enumerate(b) if x>>z&1)<<n) for z in range(9)]
        if n==511:
            assert rank(g+q)==len(g)
            return 'GF512 moments 1-5',basis(q)
        a=[(1<<512)-1]
        for t in [1,3,5]:
            a.extend(vec(i for i in range(512) if p(i,t)>>j&1) for j in range(9))
        assert rank(g+a[:19]+[v<<512 for v in a[:19]])==len(g)
        assert all(rank(b)==rank(b+a)==28 for b in [[x&((1<<512)-1) for x in g],[x>>512 for x in g],[(x^(x>>512))&((1<<512)-1) for x in g]])
        return 'GF512 binary projections and parity',a
    if d not in (6,7,8,9,10,11,13) or n<190 or 'GAL' in tag:return
    pts=loc(tag)
    if pts is not None:
        labels=[(E+[0])[j] for j in pts];first=0
    elif n==256 and d in (7,8):
        labels=list(range(256));first=0
    elif n in (255,256) and d in (9,13):
        labels=E;first=1
    elif n==255 and d==8:
        labels=E;first=7
    else:return
    for lab in (labels,E+[0] if n==256 and not first else labels):
        for gamma in (214,215):
            q=moment(n,lab,first,d,gamma)
            if rank(g+q)==len(g):
                return f'GF256 moments {first}-{first+d-2}, coefficient {gamma}',q
@lru_cache(None)
def inventory_cached():return inventory()
def direct_high(tag,N,n,c,y,d):
    if d==8 and 'GAL' in tag:
        from proofs import direct_binary
        direct_binary(n,c,list(bits(y)))
        return 'three binary projections on retained sites'
    z=roots_for(tag)
    if not z:return
    method,q=z
    a,v=restrict(N,q,y)
    if tag=='EDEL512-D8':
        mask=(1<<n)-1
        assert rank(c+v[:19]+[x<<n for x in v[:19]])==len(c)
        for B in [[x&mask for x in c],[x>>n for x in c],[(x^(x>>n))&mask for x in c]]:
            assert rank(B+v)==rank(B)
        return method
    assert a==n and rank(v+c)==len(c)
    fixed=list(map(int,inventory_cached()[tag]['fixed'].split()))
    for i in fixed:
        if not y>>i&1:continue
        j=(y&((1<<i)-1)).bit_count()
        assert any(rank(c+[t])==len(c) for t in (1<<j,1<<(n+j),(1<<j)|(1<<(n+j))))
    return method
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
def evaluate(tag,N,g,y,d):
    n,raw=restrict(N,g,y)
    c=independent(raw)
    r=len(c)
    check_rows(n,c)
    assert rank(raw)==r
    k=n-r
    method='parent logical bound';proof='inherited';v=d;cnt='';stab=''
    extra=tag.startswith('TAB-')
    if r<=26 and (not extra or r<=20 or n==N or n==r):
        v,cnt,stab=direct(n,c)
        method='stabilizer histogram and MacWilliams' if k else 'state stabilizer minimum'
        proof='exact'
    elif k==0:
        v=stab=state_min(n,c)
        proof='exact';method='state minimum by two pivot sets'
    elif d<=6:
        high=direct_high(tag,N,n,c,y,d) if d==6 else None
        if high:
            method=high;proof='direct bound'
        else:
            fixed=vec(int(i) for i in inventory_cached()[tag]['fixed'].split())
            a=vec(j for j,i in enumerate(bits(y)) if (fixed>>i)&1)
            u,b=n,c
            if a:
                u,z=restrict(n,c,((1<<n)-1)^a)
                b=independent(z)
                assert len(b)==u-k
                check_rows(u,b)
            if low(u,b,d):
                method={3:'single syndromes',4:'singles and pairs',5:'all radius-two syndromes',6:'all radius-two syndromes and triple comparisons'}[d]+(' on verified active factor' if a else '')
                proof='direct bound'
            elif len(b)<=27:
                v,cnt,stab=direct(u,b)
                proof='exact';method='active stabilizer histogram and MacWilliams'
            else:raise ValueError((tag,n,k,u,len(b),d))
    elif d>6:
        method_high=direct_high(tag,N,n,c,y,d)
        if method_high:
            method=method_high;proof='direct bound'
            if 'GAL' in tag and N==255 and n>=176:
                from proofs import gal_y
                a=gal_y(N-len(g),g,((1<<N)-1)^y)
                if a:
                    _,[z]=restrict(N,[a],y)
                    if harmful(n,c,z,8):
                        proof='exact'
                        method+=' and logical '+letters(n,z)
        elif d==7 and n<N and r<=36 and n<=175 and low(n,c,7):
            method='all radius-three syndromes';proof='direct bound'
    if k>0:assert v>=d,(tag,N,n,k,v,d)
    assert d not in (5,6) or proof!='inherited'
    return dict(n=n,mask=hex(y),rank=r,k=k,d=v,proof=proof,method=method,count=cnt,min_stabilizer=stab,row_sha256=checksum(n,c))
CACHE=D/'distances'
def calculate(tag,path,checkmode=False):
    a=inventory_cached()[tag]
    f=D/a['matrix_file']
    N,g=load(f);assert digest(f)==a['sha256']
    data=J(path)
    assert data['parent']==tag and data['n']==N
    dest=CACHE/(tag+'.json')
    old=J(dest) if dest.exists() and not checkmode else {}
    rows={}
    for j,x in data['reps'].items():
        if j=='0':continue
        if j in old and old[j]['mask']==x and not ('GAL' in tag and N==255 and int(j)>=176):
            rows[j]=old[j]
        else:
            rows[j]=evaluate(tag,N,g,int(x,16),int(a['d']))
        assert rows[j]['n']==int(j)
    save(dest,rows)
    return len(rows)
def run():
    CACHE.mkdir(exist_ok=True)
    t0=time.monotonic()
    count=0
    part=sys.argv[1]
    folder=D/'final_weights' if 'final' in sys.argv else W
    for t,r in inventory_cached().items():
        if 'added' in sys.argv and not (t.startswith('TAB-') or t.startswith('EDEL') or t.startswith('B-Volokitin') or t.startswith('TURGUT')):continue
        if 'part0' in sys.argv and int(r['d'])==4:continue
        if 'part1' in sys.argv and int(r['d'])!=4:continue
        group='low' if int(r['d'])<=6 else 'high'
        if part not in ('all',group):continue
        j=calculate(t,folder/(t+'.json'),'verify' in sys.argv)
        count+=j
        if j>60 or count%500==0:print(t,j,count,round(time.monotonic()-t0,1),flush=True)
    print(part,'passed',count,'elapsed',round(time.monotonic()-t0,2),flush=True)
if __name__=='__main__':run()
