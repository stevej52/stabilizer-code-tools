"""Independent checks of bindings and proof inputs, plus end-to-end accounting."""
from verify_result import *
from quad import quotient
from comm import coefficients
def classify(r):
    nm=r['id'];pr=[]
    if r['odd']:pr.append('odd')
    if Path('groups/'+nm+'.json').exists():pr.append('groups')
    if Path('quadratic/'+nm+'.json').exists():pr.append('halves')
    for suffix,kind in [('_pure','axes'),('_comm','comm'),('','lift')]:
        p=Path('lift/'+nm+suffix+'.json')
        if p.exists() and load(p)['proof']:pr.append(kind)
    if Path('cubic/'+nm+'.json').exists() and load('cubic/'+nm+'.json')['proof']:pr.append('cubic')
    return pr or ['bounded']
def bindings(nm):
    name=nm.stem
    info=load(nm)
    if not info['proof']:return
    suff=next((a for a in ['_pure','_comm'] if name.endswith(a)),'')
    base=name.removesuffix(suff)
    r=load('proofs/'+base+'.json')
    n=r['active'];h=list(map(v.pack,r['active_checks']))
    G=[swap(n,x) for x in h]
    words=readbits(nm.with_suffix('.bin') if suff!='_comm' or info['own_words'] else nm.parent/(base+'.bin'),n)
    k,z=quotient(h,words)
    assert len(z)==len(words)==info['L'] and k==info['k']
    assert all(0<wt(n,x)<r['target'][2] and v.orth(G,x) for x in words)
    assert all(y for i,y in z)
    c=nm.with_suffix('.coords').read_bytes()
    extra=int(suff=='_comm')
    assert struct.unpack('<ii',c[:8])==(k,len(z)+extra)
    q=(k+7)//8
    assert c[8:8+len(z)*q]==b''.join(y.to_bytes(q,'little') for _,y in z)
    if extra:
        d,ys,op=coefficients(n,h,words)
        assert c[8+len(z)*q:]==bytes(q)+op
    if suff=='_pure':
        assert all(x>>n==0 for x in words)
        if 'orthonormal' in info:
            u=list(map(lambda v:int(v,16),info['orthonormal']))
            assert all(v.dot(a,b)==int(i==j) for i,a in enumerate(u) for j,b in enumerate(u))
            assert len(u)==k and k%2
            assert all(v.orth(G,x) and v.orth(G,x<<n) for x in u)
            assert info['rank']==k*(k-1)//2+1 and info['separated']
            for t in [2,3]:
                assert v.rank(h+[inflate(x,t,n) for x in words[:k+200]])==len(h)+k
                assert all(v.orth(G,inflate(x,t,n)) for x in words)
    if not extra:
        assert info['separated']
        if not info['inconsistent'] and 'orthonormal' not in info:
            assert info['rank']==info['m'] and k>2 and k==2*r['parent'][1]
            assert all(wt(n,x)%2 for x in words) and not any(wt(n,x)%2 for x in h)
    assert nm.with_suffix('.labels').stat().st_size==8*(len(z)+extra)
    print('bound',name,k,len(z),flush=True)
def audit():
    assert len(J['holds'])==90 and len(J['cells'])==270
    assert len(list(Path('proofs').glob('*.json')))==284
    for a,(n,k,d) in J['cells'].items():
        row=load('proofs/T'+a+'.json')
        assert row['parent']==[n,k,d] and row['target'] in J['holds']
    for a in load('external.json')['found']:
        nm=a['src']+'_'+cell(a['n'],a['k'])
        assert Path('checks/'+nm+'.txt').read_text().split()==a['matrix']
    sp=load('short-proof.json')
    assert len(sp['decisions'])==45 and len(sp['parents'])==6
    assert all(r['verdict']=='proved absent' for r in sp['decisions'])
    for p in sorted(Path('lift').glob('*.json')):bindings(p)
    for suff in ('quadratic','cubic'):
        for p in Path(suff).glob('*.json'):
            r=load('proofs/'+p.name);n=r['active']
            h=list(map(v.pack,r['active_checks']))
            g=[swap(n,x) for x in h]
            ee=readbits(r['prefix'],n)
            assert all(v.orth(g,x) and wt(n,x)<r['target'][2] for x in ee)
            k,rr=quotient(h,ee)
            assert k==2*r['parent'][1] and len(rr)==load(p).get('distinct',load(p).get('L'))
            if suff=='cubic' and load(p)['even']:
                assert all(wt(n,x)%2 for x in ee) and all(wt(n,x)%2==0 for x in h)
    allrows=[load(p) for p in sorted(Path('proofs').glob('*.json'))]
    assert all(x['target'] in J['holds'] for x in allrows)
    assert all(x['screen']['logical'] and sum(x['screen']['logical'])>0 for x in allrows if x['extra'])
    print('coverage',Counter(classify(r)[0] for r in allrows),flush=True)
    print('decisions',Counter((r['parent'][1]-r['target'][1],classify(r)[0]!='bounded') for r in allrows),flush=True)
if __name__=='__main__':audit()
