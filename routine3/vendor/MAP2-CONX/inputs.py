from binary import *
import re, subprocess, collections
pri=[(118,58,12),(126,82,9),(75,43,8),(218,176,8),(45,10,10),(75,52,6),(117,92,6),(125,65,12),(147,126,5),(153,132,5),(169,97,13),(189,168,5),(255,220,7),(138,92,9)]
def capture():
    f1=mp/'SHORTEN-TARGETS.csv'
    f2=mp/'CANDIDATES-ON-HOLD.csv'
    part=[r for r in readcsv(f1) if r['already_tested']=='not tested' and r['parent_id'].startswith('CB-')]
    assert len(part)==45 and len(set((r['hold_n'],r['hold_k']) for r in part))==26
    holds=[(int(r['n']),int(r['k']),int(r['ours_d'])) for r in readcsv(f2) if r['private']!='yes']
    print('listed outside file',set(pri)-set(holds))
    places=pri+sorted(set(holds)-set(pri),key=lambda t:(t[0]-t[1],t))
    print(len(places),places)
    dump('scope.json',dict(files={str(p):digest(p) for p in (f1,f2)},short=part,targets=places))
def eligible(n,k,d):
    return [x for x in json.loads(Path('scope.json').read_text())['targets'] if n>=x[0] and n-k<=x[0]-x[1] and d>=x[2]]
def old():
    targets={r['parent_id']:r for r in readcsv(prev/'TARGETS.csv')}
    early=json.loads((prev/'parents.json').read_text())
    later=json.loads((prev/'later-parents.json').read_text())
    dic={}
    for fn in ('matrices.txt','later-matrices.txt'):
        for chunk in (prev/fn).read_text().split('>')[1:]:
            key,*S=chunk.strip().splitlines()
            n=len(S[0])
            k=n-len(S)
            a=early[key] if key in early else later[str(n)]
            mat_hash=hashlib.sha256(('\n'.join(S)+'\n').encode()).hexdigest()
            assert a['matrix_sha256']==mat_hash
            d=int(a['distance'].split()[1]) if key in early else a['exact']
            r=targets[key]
            assert (n,k,d)==tuple(int(r[c]) for c in ['parent_n','parent_k','parent_d'])
            R=list(map(pack,S))
            q=pack(a['logical'])
            assert wt(q,n)==d and red(elim(R),q) and not any(sym(q,y,n) for y in R)
            dic[key]=dict(n=n,k=k,d=d,S=S,source=r['public_address'],ref=r['recipe'],file=str(prev/fn),sha=mat_hash,pure=a.get('pure_distance'),links=[])
    assert len(dic)==38
    return dic
def pages():
    oldwave=root.parents[1]/'2026-12-26'/'quantum-wave'
    dirs=[root,oldwave/'GAPS',oldwave/'LEDGER',oldwave/'VERIFY-PUBLIC']
    args=['rg','-j','1','-i','-l','--no-ignore','-g','*.{html,htm,txt,php,html.txt}', '--max-filesize','5M','stabilizer matrix',*map(str,dirs)]
    files=subprocess.check_output(args,text=True,encoding='utf-8').splitlines()
    print('sources',len(files),flush=True)
    return sorted(files,key=lambda x:('CAND6' not in x,len(x),x))
def collect():
    dic=old()
    cache={}
    summary=collections.Counter()
    skip=[]
    for fn in pages():
        s=Path(fn).read_text(encoding='utf8',errors='replace')
        p=re.search(r'Construction of a \[\[\s*(\d+),\s*(\d+),\s*(\d+)\]\]\s*quantum code',s,re.I)
        if not p:continue
        n,k,d=map(int,p.groups())
        if 'GF(2^2)' not in s and '<SUB>2</SUB>' not in s:continue
        summary[n,k,d]+=1
        if not eligible(n,k,d):continue
        m=re.split(r'stabilizer matrix\s*:',s,flags=re.I)[-1]
        S=[]
        for x,z in re.findall(r'\[([01\s]+)\|([01\s]+)\]',m):
            x=''.join(x.split())
            z=''.join(z.split())
            if len(x)==len(z)==n:S.append(pauli(int(x[::-1],2)|(int(z[::-1],2)<<n),n))
        if len(S)!=n-k:
            skip.append([fn,n,k,d,len(S)])
            continue
        h=hashlib.sha256(('\n'.join(S)+'\n').encode()).hexdigest()
        if (n,k,d,h) not in cache:
            key=f'CT{n}_{k}'
            i=1
            while key in dic:
                i+=1
                key=f'CT{n}_{k}v{i}'
            cache[n,k,d,h]=key
            dic[key]=dict(n=n,k=k,d=d,S=S,source=f'https://www.codetables.de/QECC.php?q=4&n={n}&k={k}',file=fn,sha=h,links=[],ref='printed stabilizer',pure=None)
        dic[cache[n,k,d,h]]['links'].append(fn)
    print('cells',len(summary),'distinct matrices',len(cache),'failed',len(skip),skip[:3])
    dump('cache.json',dict(cells=[[n,k,d,c] for (n,k,d),c in sorted(summary.items())],failed=skip))
    for key,x in dic.items():
        n=x['n']
        R=list(map(pack,x['S']))
        assert all(len(s)==n for s in x['S']) and len(basis(R))==n-x['k'] and not any(gram(R,n)),key
        P=null(patterns(R,n),n)
        x['dim']=len(P)
        x['even']=all(not par(u) for u in P)
        x['gf4']=all(not red(elim(R),((r>>n)|(((r&low(n))^(r>>n))<<n))) for r in R)
        x['fixed']=sum(len(basis(t))<2 for t in columns(R,n))
        x['pairs']=eligible(n,x['k'],x['d'])
        print(key,x['d'],x['dim'],'F' if x['gf4'] else '-',x['fixed'],len(x['pairs']),[n-a for a,b,c in x['pairs']])
    dump('parents.json',dic)
if __name__=='__main__':
    if not Path('scope.json').exists():capture()
    collect()
