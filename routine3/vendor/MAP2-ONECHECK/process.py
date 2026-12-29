"""Proof-producing parent loop. See RESULT.md for the algorithms."""
from engine import *
rt=roots()
def witness(n,h,e):
    assert v.orth(h,swap(n,e)) and v.rank(h+[e])==len(h)+1
def contradiction(n,h,ee):
    # Row provenance of an odd relation in N(S)/S.
    b={}
    for i,x in enumerate(h+ee):
        z=x;mask=1<<i
        while z:
            t=z.bit_length()-1
            if t not in b:b[t]=(z,mask);break
            p,m=b[t]
            z^=p;mask^=m
        if not z and (mask>>len(h)).bit_count()%2:
            support=list(v.bits(mask>>len(h)))
            assert v.rank(h+[fold(xor,(ee[j] for j in support))])==len(h)
            # For each possible absorption in this relation, find a survivor.
            exc=[]
            for j in support:
                e=ee[j]
                a=next((u for u,f in enumerate(ee) if u!=j and not v.dot(swap(n,e),f) and v.rank(h+[e,f])==len(h)+2),None)
                if a is None:return None
                exc.append(a)
            for j in set(support+exc):witness(n,h,ee[j])
            return dict(odd_indices=support,blockers=exc)
    return None
def select(name,n,h,w,j,path,N,indices,mode='bits',cap=16384,trials=384):
    assert len(indices)==N and sorted(x for x in indices if x>=0)==list(range(n))
    lines=[f'{N} {n} {len(h)} {w} {j} {cap} {trials} 28122026',' '.join(map(str,indices))]+[v.letters(n,x) for x in h]
    output=f'lists/{name}.bin'
    args=[str(root/'select.exe'),path,output,mode]
    raw=subprocess.check_output(args,input='\n'.join(lines)+'\n',text=True,creationflags=subprocess.BELOW_NORMAL_PRIORITY_CLASS).splitlines()
    counts,stabs=[list(map(int,t.split())) for t in raw[:2]]
    assert len(counts)==w==len(stabs)
    t,*ans=raw[2].split()
    return dict(logical=counts,stabilizers=stabs,trials=int(t),extra=ans,prefix=output)
def freeze(name,m,h,w,tech):
    dest=f'work/{name}.bin'; meta=dest+'.json'
    if Path(meta).exists():
        data=load(meta)
        assert data['rows']==key(canonical(h)) and data['max_w']==w
        return dest
    proof=[]
    if tech=='mixed':E=mixed(m,h,w,proof)
    elif tech=='all':E=getfull(m,h,w,proof)
    else:raise ValueError(tech)
    writebits(dest,m,E)
    save(meta,dict(certificate=proof,tech=tech,rows=key(canonical(h)),max_w=w,count=len(E)))
    return dest
def master(name,n,k,m,h,desc,w):
    if name in ['E284','E357','E370','E396','E451']:
        assert m==n and cyclic(n,h)
        return 'work/'+name+'_anchor.dat',n,list(range(n)),'anchor'
    pp=projection(desc,m,h,rt)
    if pp and pp[1] in (214,222):
        N,K,diff,keep=pp
        assert not diff
        assert w=={214:8,222:7}[K]
        mp={t:i for i,t in enumerate(v.bits(keep))}
        src='work/root222.bin' if K==222 else load('work/root214.json')[1]['f']
        return (src,N,[mp.get(i,-1) for i in range(N)],'bits' if K==222 else 'pure')
    who=(n,k)
    if re.fullmatch('T[0-9]+_[0-9]+',name):
        alias={(118,59):(118,60),(126,83):(126,84),(75,44):(75,46),(75,45):(75,46),(125,67):(125,68),(254,211):(254,212),(255,221):(255,223),(255,222):(255,223),(255,216):(255,223),(255,217):(255,223),(255,218):(255,223)}
        who=alias.get(who,who)
        a,b=who
        z,g,_=strip(a,ct(a,b)[0],b)
        assert m==z and v.rank(h+g)==len(h)
        if who in [(118,60),(118,61),(126,84),(126,85),(125,68),(125,66)]:
            assert Path(f'work/test_{a}_{b}.json').is_file()
            return (f'work/test_{a}_{b}.bin',m,list(range(m)),'bits')
        if who==(255,223) and w==7:
            who=(n,k)
            g=h
        cache='T'+cell(*who)
    else:g=h;cache=name
    if n==169:
        assert Path(f'work/test_{n}_{k}.json').is_file()
        return (f'work/test_{n}_{k}.bin',m,list(range(m)),'bits')
    method='all' if (w<=6 or m<=80 or len(axis(m,g)[0])==0) else 'mixed'
    if m>210 and w==6 and n!=255:method='all'
    path=freeze(cache,m,g,w,method)
    return path,m,list(range(m)),'bits'
def solveparent(name,target,g,d,source,desc,info=None):
    n,k,D=target
    pk=n-len(g);j=pk-k
    assert 1<=j<=3 and d<D
    m,h,keep=strip(n,g,pk)
    save_g('checks/'+name+'.txt',n,g)
    w=D-1
    data=master(name,n,pk,m,h,desc,w)
    src,N,idx,mode=data
    ans=select(name,m,h,w,j,*data,trials=1 if j==1 else 384)
    counts=ans['logical'];ee=readbits(ans['prefix'],m)
    stored=sum(counts) if mode!='anchor' else sum(c*i for i,c in enumerate(counts,1))//m
    assert len(set(ee))==len(ee)==min(16384,stored)
    assert all(wt(m,x)<=w and x for x in ee)
    actual=next((i+1 for i,t in enumerate(counts) if t),None)
    assert actual is None or actual>=d,(name,counts,d)
    example=next((v.letters(m,x) for x in ee if wt(m,x)==actual),None)
    if example:witness(m,h,v.pack(example))
    extra=None
    if j==1 and ee:extra=contradiction(m,h,ee)
    if extra and ans['extra']:raise ValueError(name)
    verdict='proved absent' if extra else 'undecided'
    proof=dict(id=name,target=target,parent=[n,pk,d],source=source,construction=desc,external=info,sha=v.sha(Path('checks/'+name+'.txt')),commuting=True,rank=len(g),active=m,fixed=list(v.bits(v.low(n)^keep)),active_checks=[v.letters(m,x) for x in h],enumeration=data,**ans,measured=actual,example=example,odd=extra,verdict=verdict)
    save('proofs/'+name+'.json',proof)
    print(name,'to',target,actual,sum(counts),verdict,'solution?' if ans['extra'] else '',flush=True)
def runone(target,j):
    n,k,D=target
    nm='T'+cell(n,k+j)
    if Path('proofs/'+nm+'.json').exists():return
    g,d,desc,fp=ct(n,k+j)
    solveparent(nm,target,g,d,str(fp),desc,dict(url=url(n,k+j),sha256=v.sha(fp)))
def batch(mode):
    for i,t in enumerate(J['holds']):
        for j in [1,2,3]:
            n,k,D=t
            if mode=='first' and i>=4:continue
            if mode=='today' and (i<4 or i>=13 or n in [125,169,255]):continue
            if mode=='root' and (i<13 or '[[256, 222, ' not in ct(n,k+j)[2]):continue
            if mode=='high' and (i<13 or '[[256, 214, ' not in ct(n,k+j)[2]):continue
            if mode=='other' and (i<13 or n in [221,222,223,254,255] or '[[256, 2' in ct(n,k+j)[2]):continue
            if mode.isdigit() and int(mode)!=n:continue
            runone(t,j)
if __name__=='__main__':
    assert load('controls.json')['negative']=='inconsistent'
    batch(sys.argv[1])
