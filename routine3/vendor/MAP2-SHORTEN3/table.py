"""Read exact table pages, preserving their unsimplified binary check matrices."""
from verify import *
import re,sys
QW=CF.parents[1]/'2026-12-26/quantum-wave'
SOURCE=MAP/'TABLE-PAIRS-UNTESTED.csv'
ORDER=['118/58/12','126/82/9','75/43/8','218/176/8','125/65/12','75/52/6','117/92/6']
def priority(pair):
    h='/'.join(pair['hold_'+c] for c in 'nkd')
    return ORDER.index(h) if h in ORDER else len(ORDER)
def loadpairs():
    pairs=read(SOURCE)
    assert len(pairs)==125
    assert len({(r['hold_n'],r['hold_k'],r['hold_d']) for r in pairs})==42
    assert len({(r['parent_cell'],r['hold_n'],r['hold_k']) for r in pairs})==125
    for j,r in enumerate(pairs,2):r['source_line']=j
    return sorted(pairs,key=priority)
def source(n,k):
    paths=[QW/f'GAPS/site/{n}_{k}.html',QW/f'PROPAGATE/s2/pages/n{n}_k{k}.html',SRC/f't{n}_{k}.html',
           CF/f'G-118/sources/codetables_qecc/qecc_n{n}_k{k}.html',CF/f'G-FOUR/sources/codetables_qecc/qecc_n{n}_k{k}.html',
           CF/f'G-HOLES/grassl_cache/g{n}-{k}.html',ROOT/f'pages/{n}_{k}.txt']
    return next((f for f in paths if f.is_file()),None)
def parse(f,n,k,d):
    page=f.read_bytes().decode('latin1')
    label=f'Construction of a [[{n},{k},{d}]]'
    assert label in page,(f,page[:900])
    before,marker,after=page.partition('stabilizer matrix:')
    assert marker and label in before
    g=[]
    for a,b in re.findall(r'\[\s*([01\s]+)\|([01\s]+)\]',after):
        x,z=[''.join(s.split()) for s in (a,b)]
        assert len(x)==len(z)==n
        g.append(int(x[::-1],2)+(int(z[::-1],2)<<n))
    assert len(g)==n-k,(f,len(g))
    return g,before[before.index(label):].strip()
def table():
    pairs=loadpairs()
    docs={}
    for pair in pairs:
        cell=pair['parent_cell']
        if cell in docs:continue
        n,k,d=map(int,cell.split('/'))
        url=f'https://www.codetables.de/QECC.php?q=4&n={n}&k={k}'
        assert pair['page_address']==url
        f=source(n,k)
        if not f:
            print('MISSING',cell,url)
            docs[cell]=None
            continue
        g,construction=parse(f,n,k,d)
        h,p=analyze(n,g,k)
        ts=[n-int(r['hold_n']) for r in pairs if r['parent_cell']==cell]
        ev=all(x.bit_count()%2==0 for x in p)
        fixed=[i for i,c in enumerate(paulis(n,g)) if any(s==0 for s,_ in c)]
        docs[cell]=dict(n=n,k=k,d=d,url=url,path=str(f),sha256=sha(f),construction=construction,rows=[letters(n,x) for x in g],commuting=True,rank=rank(g),product_rank=len(h),pdim=len(p),even=ev,fixed=fixed)
        print(cell,'dim',len(p),'even' if ev else 'both','fixed',len(fixed),'remove',ts)
    print('source',sha(SOURCE),'pages',len(docs),'missing',list(k for k,v in docs.items() if not v))
    if all(docs.values()):
        save('parents-b.json',docs)
        save('input-pairs.json',dict(sha256=sha(SOURCE),pairs=pairs))
if __name__=='__main__':table()
