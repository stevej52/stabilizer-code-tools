"""Collect local matrices and distances. No remote reads. One id per check span in a given site order."""
from controls import *
from math import comb
from dist import word
import re
R=F/'MAP2-REBUILD'
C=F/'CAND6'
B=F/'MAP2-SHORTEN2-B'
T=F/'MAP2-SHORTEN3'
U=F/'CUT256'
def J(p):return json.loads(p.read_bytes())
def save(path,j):
    s=json.dumps(j,separators=(',',':'))+'\n'
    if 'verify' in sys.argv:assert path.read_text()==s,path
    else:path.write_text(s)
def table(path,rows):
    import io
    o=io.StringIO(newline='')
    w=csv.DictWriter(o,fieldnames=list(rows[0]),lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
    b=o.getvalue().encode('utf-8')
    if 'verify' in sys.argv:assert path.read_bytes()==b,path
    else:path.write_bytes(b)
def stable(n,g):
    v=sorted(basis(g))
    for i,x in enumerate(v):
        f=1<<(x.bit_length()-1)
        for j in range(i+1,len(v)):
            if v[j]&f:v[j]^=x
    return tuple(v)
def storefile(path,b):
    if 'verify' in sys.argv:assert path.read_bytes()==b,path
    else:path.write_bytes(b)
def coefs(n,A,j):
    return sum(a*sum((-1)**i*3**(j-i)*comb(l,i)*comb(n-l,j-i) for i in range(j+1)) for l,a in enumerate(A) if a)
def macverify(n,r,A,d,b=None):
    assert len(A)==n+1 and sum(A)==1<<r and A[0]==1 and min(A)>=0
    for j in range(d+1):
        t=coefs(n,A,j)
        assert not (t% (1<<r))
        if r==n:assert (t>>r)==A[j] and (A[j]>0)==(j in (0,d))
        else:assert t>>r>=A[j] and ((t>>r)>A[j])==(j==d)
        if b:assert b[j]==t>>r
    return next(i for i,x in enumerate(A) if x and i)
def get_data():
    assert (D/'controls.json').exists()
    assert digest(D/'frozen.csv')=='112b98a899de04a4883cb0059ce6e7bef2dbcb553a229f069b8756cc43fbb95d'
    (D/'parents').mkdir(exist_ok=True)
    E=read(F/'PUBLIC1/EVIDENCE.csv')
    frozen={(int(x['n']),int(x['k'])):int(x['table_lower'] or 0) for x in read(D/'frozen.csv')}
    ids={};aliases=[];parents={};openrows=[]
    def addp(pid,n,k,d,g,source,date,origin,proof,how,ref='',logical=''):
        assert pid not in parents and 0<=k<n and d>=3,(pid,n,k,d)
        assert rank(g)==n-k,(pid,n,k,d,rank(g))
        if len(g)!=n-k:g=basis(g)
        if logical:
            y=decode([logical])[1][0]
            assert len(logical)==n and harmful(n,g,y,d),pid
        sig=n,stable(n,g)
        if sig in ids:
            alt=ids[sig]
            assert parents[alt]['d']>=d,(pid,d,alt,parents[alt]['d'])
            aliases.append(dict(alias=pid,parent_id=alt,n=n,k=k,d=d,source=source,date=date,origin=origin,reference=ref))
            return
        ids[sig]=pid
        h,p=validate(n,g,k)
        file='parents/'+pid+'.txt'
        storefile(D/file,('\n'.join(letters(n,y) for y in g)+'\n').encode('ascii'))
        fixed=list(bits(add(x for x in p if x.bit_count()==1)))
        assert len(fixed)==sum(not any(x>>i&1 for x in h) for i in range(n))
        parents[pid]=dict(parent_id=pid,n=n,k=k,d=d,rank=n-k,commuting='yes',dim_P=len(p),fixed=' '.join(map(str,fixed)),source=source,date=date,
            matrix_origin=origin,reference=ref,matrix_file=file,sha256=digest(D/file),distance_proof=proof,how_known=how)
    ta={x['parent']:x for x in read(A/'TARGETS.csv')}
    for row in read(A/'PARENTS.csv'):
        tag=row['parent'];v=ta[tag];src=v['source'];f=A/row['matrix_file']
        assert digest(f)==row['sha256']
        n,g=load(f);k,d=int(row['k']),int(row['d'])
        if v['evidence_line']:
            e=E[int(v['evidence_line'])-2]
            assert [int(e[x]) for x in ('n','k','d')]==[n,k,d] and e['kind']=='stated',(tag,e)
            date=e['date']
        else:
            assert tag=='TWD257'
            src='Tang, Wang and Ding, arXiv 2106.07840 Example 11, classical + Hermitian construction'
            date='2021'
        addp(tag,n,k,d,g,src,date,str(f)+' via '+v['local_source']+' '+v['construction'],row['distance_proof'],'MAP2-SHORTEN2-A/parent_proofs.json and PROOF.md',row['public_reference'])
    assert len(parents)==33
    import galindo,four,trace160
    for k in (213,212):
        g=galindo.build(k)[0]
        addp('GALINDO255' if k==213 else 'GALINDO255-212',255,k,8,g,'Galindo, Hernando and Sastriques-Guardiola','2026-12','MAP2-SHORTEN/galindo.py rebuilt from paper Sections 4.1-4.6, Table 2','binary projection and consecutive powers, logical','recomputed here, MAP2-SHORTEN/PROOF.md','arXiv 2612.11065v1')
    for n,(k,d,*_) in four.zlx.items():
        g=four.zbuild(n)[0]
        addp(f'ZLX26-{n}-{k}-{d}',n,k,d,g,'Zhang, Li and Xing','2026','MAP2-SHORTEN/four.py corrected polynomials, p. 040303-10','direct radius three and anchored radius seven when d=8, logical','MAP2-SHORTEN/extras.out and PROOF.md','doi:10.1088/1674-1056/ae067b')
    assert len(parents)==38
    print('Mandatory 38 ready',flush=True)
    addp('GAL160',160,96,12,trace160.trace160()[0],'Galindo et al.','2022','MAP2-SHORTEN/trace160.py from Section 3.2.1','11 consecutive powers, lower bound','recomputed here, MAP2-SHORTEN/PROOF.md','arXiv 2208.06187v2')
    for x in read(C/'qa.csv'):
        if x['status']!='accepted':continue
        j=x['id'];tag='qa'+j
        fn,=(C/'rebuilt').glob('*_c_'+tag+'.txt')
        n,g=load(fn);k,d=int(x['k']),int(x['d'])
        q=J(C/'proofs'/(fn.stem+('_6' if j=='11' else '')+'.json'))
        assert digest(fn)==q['sha256'] and q.get('d',q.get('d_at_least'))==d
        addp('QA-S'+j if j!='21' else 'QA245',n,k,d,g,'QArena submission '+j,x['time'],str(fn),'CORE spectrum or direct threshold','CAND6/proofs/'+fn.stem+'*.json, CAND6/RESULT.md',x['url'])
    for tag in ('q341','t186k164','t186k163','t187k164','t255k211','volo184','volo207','volo210','omar207','omar210','omar217','omar218','omar25','girard212','patel223','turgut223'):
        fn,=(C/'rebuilt').glob('*_c_'+tag+'.txt')
        n,g=load(fn);k=n-rank(g)
        z=[J(p) for p in (C/'proofs').glob(fn.stem+'*.json')]
        assert z and all(r['sha256']==digest(fn) for r in z)
        d=max(v.get('d') or v.get('d_at_least') or 0 for v in z)
        if tag=='q341':
            src='QArena submission 16';date='2026-12-24';ref='https://qarena.ai/b/codetable/s/16, CAND6/SOURCES.md'
        elif tag.startswith('t') and not tag.startswith('turgut'):
            src='Grassl table';date='accessed 2026-12-28';ref=f'https://www.codetables.de/QECC.php?q=4&n={n}&k={k}'
            assert frozen[n,k]<=d
        else:
            src=tag.rstrip('0123456789')
            u=next((x for x in E if x['kind']=='stated' and (x['n'],x['k'],x['d'])==(str(n),str(k),str(d)) and x['source'].lower().startswith(src[:3])),None)
            date=u['date'] if u else 'accessed 2026-12-28'
            ref=u['ref'] if u else 'CAND6/SOURCES.md, '+tag
        addp('C6-'+tag,n,k,d,g,src,date,str(fn),'CORE or MITM exact/threshold','CAND6/proofs/'+fn.stem+'*.json',ref)
    print('CAND6 ready',len(parents),flush=True)
    db=J(T/'distances-b.json')
    for key,z in J(T/'parents-b.json').items():
        a=db[key];n,g=decode(z['rows']);k=z['k'];d=z['d']
        assert a['parent_sha256']==z['sha256'] and a['logical_distance']>=d and digest(Path(z['path']))==z['sha256']
        addp('CT-'+key.replace('/','-'),n,k,d,g,'Grassl table','accessed 2026-12-28',z['path']+' via MAP2-SHORTEN3/parents-b.json '+key,a['certificate']['method'],'MAP2-SHORTEN3/distances-b.json',z['url'],a.get('logical') or '')
    for f in sorted(S.glob('table*_*.json')):
        z=J(f);n=z['n'];k=z['k'];d=z['d']
        g=[int(x,16) for x in z['xz']]
        addp(f'GS-{n}-{k}',n,k,d,g,'Grassl table',z['read_at'],str(f),'stated lower bound, purity audit where applicable','MAP2-SHORTEN/PROOF.md, cached construction page',z['url'])
    print('Tables ready',len(parents),flush=True)
    proofs=J(B/'parents.json')
    entries={x['parent_id']:x for x in read(B/'TARGETS.csv')}
    for block in (B/'matrices.txt').read_text().strip().split('>')[1:]:
        name,*rows=block.strip().splitlines();z=proofs[name];r=entries[name]
        n,g=decode(rows);k=int(r['parent_k']);d=int(r['parent_d'])
        assert z['rank']==n-k and z['commuting'] and str(d) in z['distance']
        addp('B-'+name,n,k,d,g,r['source'],'accessed 2026-12-28','MAP2-SHORTEN2-B/matrices.txt >'+name+' via '+r['matrix'],z['method'],'MAP2-SHORTEN2-B/parents.json',r['public_address'],z.get('logical') or '')
    print('B ready',len(parents),flush=True)
    for i,r in enumerate(read(R/'MATRIX-CHECKS.csv'),2):
        f=R/r['normalized_matrix'];n,g=load(f);k=int(r['k']);d=int(r['d_claim'])
        assert r['normalized_sha256']==digest(f) and n==int(r['n']) and rank(g)==n-k
        if (n,k,d)==(244,222,5) and r['source']=='QArena':
            openrows.append(dict(record=i,source=r['source'],n=n,k=k,d=d,dim_P='',weights='',reason='QA244 explicitly excluded',matrix=str(f)))
            continue
        if r['verdict']!='verified here':
            h=check(n,g);p=list(perp(h,n))
            assert len(p)<=2
            openrows.append(dict(record=i,source=r['source'],n=n,k=k,d=d,dim_P=len(p),weights=' '.join(map(str,sorted(spectrum(p)))),reason='distance unverified, '+r['reason'],matrix=str(f)))
            continue
        t=J(R/r['proof'])
        assert (t['n'],t['k'],t['rank'],t['d'],t['sha256'])==(n,k,n-k,d,r['normalized_sha256'])
        macverify(n,n-k,t['A'],d,t['B'])
        dates=sorted({E[int(j)-2]['date'] for j in r['evidence_records'].split('|') if j})
        addp(f'R{i:04}',n,k,d,g,r['source'],' | '.join(dates) or 'accessed 2026-12-28',str(f)+' from '+r['file']+' '+r['member'],'MacWilliams recomputed through d from archived CORE histogram','MAP2-REBUILD/'+r['proof'],f'MAP2-REBUILD/MATRIX-CHECKS.csv record {i}, PUBLIC1/EVIDENCE.csv '+r['evidence_records'])
    print(len(parents),'distinct',len(aliases),'aliases',len(openrows),'screened separately')
    table(D/'inventory.csv',list(parents.values()))
    table(D/'ALIASES.csv',aliases)
    table(D/'SCREEN.csv',openrows)
if __name__=='__main__':get_data()
