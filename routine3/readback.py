"""Verify child files independently of the writer's basis choice. No writes."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from common import *
import checks as v
from shortening import direct
import argparse

def verify(meta_path,dist=False):
    data=json.loads(meta_path.read_bytes())
    n,k,d=data['target']
    p=next(a for a in catalog() if a['span']==data['parent_span'])
    assert p['id']==data['parent']
    assert [p['n'],p['k'],p['d']]==data['parent_parameters']
    child=meta_path.with_suffix('.txt')
    assert data['child']==child.name and digest(child.read_bytes())==data['sha256']
    def parse(text,dim):
        assert all(len(s)==dim and set(s)<=set('IXZY') for s in text)
        return [v.pack(s) for s in text]
    def iso(g,N,r):
        assert len(g)==v.rank(g)==r and all(v.orth(g,add.swap(N,y)) for y in g)
    def equal(g,h):
        assert v.rank(g+h)==v.rank(g)==v.rank(h)
    N=p['n']
    if p['file']:G=parse(frozen(ROOT/p['file']).decode('ascii').splitlines(),N)
    else:G=add.parse(ROOT/'fixtures/table125.html',125,113,3)[0]
    H=parse(child.read_text(encoding='ascii').splitlines(),n)
    iso(G,N,p['r'])
    iso(H,n,n-k)
    assert data['rank']==len(H)
    if 'kept' in data:
        S=data['kept']
        assert len(S)==len(set(S))==n and sorted(S+data['removed'])==list(range(N))
        mask=v.vec(S)
        assert all(not v.dot(mask,y) for y in v.products(N,G))
        raw=parse(data['restricted_rows'],n)
        equal(v.restrict(N,G,mask),raw)
        assert p['d']>=d or direct(n,raw,d)
    elif 'repair_sites' in data:
        deleted=data['deleted']
        e=len(data['repair_sites'])
        m=n-e
        assert e in (1,2) and data['repair_sites']==list(range(m,n))
        assert len(deleted)==len(set(deleted))==N-m and all(0<=i<N for i in deleted)
        checks=v.restrict(N,G,v.low(N)^v.vec(deleted))
        gram=[v.vec(i for i,x in enumerate(checks) if v.dot(add.swap(m,y),x)) for y in checks]
        assert v.rank(gram)==2*e==data['gram_rank']
        raw=parse(data['repaired_rows'],n)
        equal(checks,v.restrict(n,raw,v.low(m)))
        assert v.rank(checks)==len(raw)
    else:
        raw=G
        assert n==N
    iso(raw,n,data['raw_rank'])
    assert n-len(raw)==data['raw_k']
    added=parse(data.get('appended',[]),n)
    assert len(raw)+len(added)==len(H)
    equal(raw+added,H)
    if dist:
        if 'repair_sites' in data:
            assert direct(n,raw,d) or (d==5 and not cx.lowchild(raw,n,d))
        if d<=5:
            if d==5:
                assert not cx.lowchild(H,n,5)
            elif d==4:
                assert not add.small(n,H)[0]
            else:
                assert d==1 or direct(n,H,d) or not any(add.wt(n,x)<d for x in add.small(n,H)[0])
        elif d<=7:
            if not direct(n,H,d):
                assert 'kept' in data and p['d']>=d
        else:
            raise ValueError('Deep readback only supports d through seven')
    if 'logical_at_d' in data:
        y=v.pack(data['logical_at_d'])
        assert add.wt(n,y)==d and v.orth(H,add.swap(n,y)) and v.rank(H+[y])==len(H)+1
    return child.name

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('runs',nargs='+',type=Path)
    parser.add_argument('--distance',action='store_true')
    a=parser.parse_args()
    count=0
    for folder in a.runs:
        result=json.loads((folder/'summary.json').read_bytes())
        assert result['status']=='finished'
        data=list(csv.DictReader((folder/'routes.csv').open(encoding='utf8',newline='')))
        hits=[r for r in data if r['verdict']==REACHED and r['child']]
        for row in hits:
            assert row['route']==Path(row['route']).name
            name=verify(folder/row['route'],a.distance)
            assert name==row['child']
            count+=1
        assert {p.name for p in folder.glob('*.txt')}=={r['child'] for r in hits}
        print(folder,len(hits),'children passed',flush=True)
    print('Verified',count,limits.usage())
if __name__=='__main__':main()
