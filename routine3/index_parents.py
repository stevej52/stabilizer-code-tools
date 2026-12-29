"""Build a catalog of distinct Pauli spans, keeping each publication and receipt."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from common import *
E=ROOT/'vendor/MAP2-ENGINE-ALL'
V=ROOT/'vendor/MAP2-SHORTEN3'
def build():
    out={}
    def add_one(tag,n,k,d,f,g,source):
        validate(n,k,g)
        sig=stamp(n,g)
        if sig in out:
            p=out[sig]
            assert (n,k)==(p['n'],p['k']) and same_span(g,read_parent(p))
            if d>p['d']:
                p['d']=d
                p['source']=source
            p['aliases'].append(tag)
        else:
            p=dict(id=tag,n=n,k=k,d=d,r=n-k,span=sig,source=source,aliases=[tag],
                   file=f.relative_to(ROOT).as_posix() if f else '',x=[],a=[])
            out[sig]=p
        return p
    for r in table_rows(C/'PARENTS.csv'):
        n,k,d=word_id(r);tag=r['parent_id']
        f=C/r['matrix_file']
        b=frozen(f)
        assert digest(b)==r['sha256'] and r['commuting']=='yes' and n-k==int(r['rank'])
        g=decode(b,n)
        p=add_one(tag,n,k,d,f,g,r['source']+' | '+r['reference']+' | '+r['how_known'])
        assert 'c' not in p
        w=proof(C/r['weight_file'])
        dd=proof(C/r['distance_file'])
        assert w['parent']==tag and w['n']==n
        assert set(dd)==set(w['reps'])-{'0'}
        assert not set(map(int,dd)).intersection(w['absent'])
        assert n-len(dd)-len(w['absent'])==int(r['missing_count'])
        for j,t in dd.items():
            assert t['n']==int(j) and t['mask']==w['reps'][j] and t['k']==int(j)-t['rank']
        p['c']=dict(tag=tag,d=d,dim=int(r['dim_P']),weights=r['weight_file'],
                    dist=r['distance_file'],why=r['weight_evidence'],
                    proof=r['distance_proof'],missing=r['missing'],
                    available=hex(sum(1<<int(j) for j in dd)),
                    stronger={j:t['d'] for j,t in dd.items() if t['k'] and t['d']>d and t['proof']=='exact'},
                    drops={j:t['rank'] for j,t in dd.items() if t['rank']<n-k})
        if r['full_check'].startswith(('GF256 moments','all radius-two syndromes','GF512 moments')):
            p['pure_hint']=r['full_check']
    print('COVER2',len(out),flush=True)
    ds=proof(V/'distances-b.json')
    raw=proof(V/'parents-b.json')
    for tag,q in conx().items():
        n,k,d=q['n'],q['k'],q['d']
        g=list(map(z.pack,q['S']))
        validate(n,k,g)
        assert digest(asbytes(n,g))==q['sha']
        p=out[stamp(n,g)]
        assert p['d']>=d and same_span(g,read_parent(p))
        p['x'].append(tag)
        if tag not in p['aliases']:p['aliases'].append(tag)
        name=f'{n}/{k}/{d}'
        if tag.startswith('CT') and name in ds:
            assert ds[name]['parent_sha256']==raw[name]['sha256']
            assert q['S']==raw[name]['rows']
            assert ds[ds[name]['active']]['pure_distance']>=d
            p['active_pure']=[d,'MAP2-SHORTEN3/distances-b.json '+name]
        elif tag.startswith('CT') and tag in ['CT128_68','CT128_103']:
            bigger=conx()['CT128_70' if tag.endswith('68') else 'CT128_105']
            assert contained(list(map(z.pack,bigger['S'])),g)
            assert ds[f"128/{bigger['k']}/{d}"]['pure_distance']>=d
            assert bigger['S']==raw[f"128/{bigger['k']}/{d}"]['rows']
            p['active_pure']=[d,'contains the pure table parent in MAP2-SHORTEN3']
        elif not tag.startswith('CT') and q['pure']>=d:
            p['active_pure']=[d,'MAP2-CONX parents.json pure bound from MAP2-SHORTEN2-B']
    print('CONX',sum(len(p['x']) for p in out.values()),flush=True)
    for tag,r in olda().items():
        q=proof(A/r['details'])
        n,k,d=q['parent']
        f=A/r['parent_file']
        b=frozen(f)
        assert digest(b)==q['sha'] and q['rank']==n-k and q['commuting']
        assert q['measured']==int(r['measured_d'])>=d and q['target']==list(word_id(r))
        p=add_one(tag,n,k,q['measured'],f,decode(b,n),'MAP2-ONECHECK/'+r['details']+' | '+q['source'])
        p['a'].append(tag)
    g=add.parse(ROOT/'fixtures/table125.html',125,113,3)[0]
    assert digest(frozen(ROOT/'fixtures/table125.html'))==proof(A/'controls.json')['sha256']
    add_one('T125_113',125,113,3,None,g,'CodeTables 125/113 | MAP2-ONECHECK controls.json')['control125']=True
    print('with ONECHECK',len(out),flush=True)
    for r in table_rows(E/'PARENTS-AUDIT.csv'):
        n,k,d=int(r['n']),int(r['k']),int(r['exact_d'])
        f=E/'parents'/(r['matrix']+'.txt')
        buf=frozen(f)
        assert digest(buf)==r['matrix_sha256'] and r['commute']=='yes'
        p=add_one(r['parent_id'],n,k,d,f,decode(buf,n),'MAP2-ENGINE-ALL | '+r['source'])
        p['engine']=dict(tag=r['parent_id'],w={},d=d,dim=int(r['puncture_dimension']))
        if r['pure']=='yes':p['active_pure']=[d,'MAP2-ENGINE-ALL/PARENTS-AUDIT.csv']
        for t in table_rows(E/'ROWS.csv'):
            if t['parent_id']!=r['parent_id']:continue
            assert t['verdict']=='confirmed directly'
            name=Path(t['witness_file']).name
            assert manifest()['vendor/MAP2-ENGINE-ALL/wit/'+name][1]==t['witness_sha256']
            p['engine']['w'][t['kept']]=name
    assert len({p['id'] for p in out.values()})==len(out)
    items=sorted(out.values(),key=lambda p:(p['r'],-p['d'],p['n'],p['id']))
    assert sum(len(p.get('c',{}).get('stronger',{})) for p in items)==37
    put(ROOT/'catalog.json',items)
    (ROOT/'catalog.sha256').write_text(digest((ROOT/'catalog.json').read_bytes())+'\n')
    print('distinct',len(items),'engine',sum('engine' in p for p in items),limits.usage())
if __name__=='__main__':build()
