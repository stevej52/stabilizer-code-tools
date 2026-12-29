from engine import *
W=D/'weights'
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
def check_masks(n,h,w):
    for j,y in w.items():
        assert 0<=y<1<<n and y.bit_count()==j and all(not dot(x,y) for x in h),(n,j,hex(y))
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
def package(tag,n,h,w,used,excluded=None):
    check_masks(n,h,w)
    assert set(w).isdisjoint(set(excluded or []))
    return dict(parent=tag,n=n,reps={str(j):hex(w[j]) for j in sorted(w)},method=used,absent=sorted(set(excluded or [])))
def exact(tag):
    n,g,h,p=receipt(tag)
    b,f=group(n,g,p)
    method=f'All 2^{len(b)-1} active masks up to complement, then all {len(f)+1} counts of free sites'
    r=scan(n,b,-1) if b else {0:0}
    w=fill(n,b,f,r)
    if len(p)<=13:assert set(spectrum(p))==set(w)
    return package(tag,n,h,w,method,set(range(n+1))-set(w))
def run():
    start=time.time()
    W.mkdir(exist_ok=True)
    arr={r['parent_id']:r for r in read(D/'inventory.csv')}
    count=0
    for tag in sorted(arr,key=lambda t:int(arr[t]['dim_P'])):
        r=arr[tag]
        q=int(r['dim_P'])-len(r['fixed'].split())
        if q>33:continue
        dest=W/(tag+'.json')
        if dest.exists() and 'verify' not in sys.argv:continue
        c=exact(tag)
        save(dest,c)
        count+=1
        if count%200==0 or q>=27:print(count,tag,q,len(c['reps']),round(time.time()-start,2),flush=True)
    print('small done',count,flush=True)
if __name__=='__main__':run()
