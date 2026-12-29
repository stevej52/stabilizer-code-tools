"""Assemble the decisions without changing the map. Reports are emitted as text."""
from bound import *
from collections import Counter,defaultdict
from pathlib import Path
import sys,io
S=json.load(open('scope.json'))
P=json.load(open('parents.json'))
samples=json.load(open('sample.json'))
assert len(samples)==69 and all(v['tested'][0]==1000000 and v['tested'][2]==0 for v in samples.values())
assert json.load(open('controls.json'))['positive']['distance']['lower']==5
absent='proved absent';maybe='undecided';yes='reached'
def neg(s,rank='excluded',file=''):return absent,rank,s,file
def unsure(s,rank='undecided',file=''):return maybe,rank,s,file
def reach(k,h,e):
    file=f'checks/{k}_{h}_e{e}.json'
    x=json.load(open(file))
    assert x['final_proof']['lower']==x['final_proof']['upper']==7
    assert x['raw_proof']['lower']==x['raw_proof']['upper']==7
    return yes,'attained','Half-space deletion. Independent commuting checks appended for target dimension. All child syndromes through weight 3 distinct and logical of weight 7.',file
def q6(k,x,n,e,t):
    N=x['n'];g=N-n
    if N==86:
        return neg('All 1398101 GF4 points and all 4775 equal-residue pairs. No weight 12 or 13 in their 512-word fibers. The undeformed kernel also excludes those weights.')
    if n==117:
        if N==128 or e==1:
            return neg('128 core: AB minimum 16, odd defect projection classified, all exceptional 13-site masks ruled out by the 19 cosets. Allow all fixed-site choices. See Six.')
        return neg('128 core: every surviving option would toggle a retained point of a 16-mask. The repeated syndrome gives a logical of weight at most three. See Six and extra14/15.','only duplicate possible')
    assert N>=82
    f=f'{k}_{g}.json'
    b=json.load(open(f))
    modes=['one'] if e==1 else ['one','virtual','duplicate']
    docs=[Path(f'screen-{k}-{i}.json') for i in range(1,e+1)]
    if all(p.exists() and not json.load(open(p))['failures'] for p in docs):
        positives=[j for j in modes if j in b and b[j]['found']]
        if positives:
            fn=f'checks/{k}_{n}_e{e}_{positives[0]}.json'
            assert Path(fn).exists()
            return neg('Exact affine pivot enumeration. Screen6 finds two disjoint four-site errors for every required plane syndrome. Repetitions give weight <=3. '+', '.join(p.name for p in docs),'attained, all children fail',fn)
    for mode in modes:
        if mode in b and b[mode]['found']:
            fn=f'checks/{k}_{n}_e{e}_{mode}.json'
            w=json.load(open(fn))
            assert all(v['upper']<6 for v in w['repairs'])
            return unsure(f'{f}: rank hit at {mode} trial {b[mode]["trials"]}. All {len(w["repairs"])} repairs of this deletion fail (logical <=5). Other deletions not excluded.','attained, tested child fails',fn)
    assert all(b[m]['trials']==b[m]['full'] for m in modes)
    return neg(f'{f}: exact axis split and affine pivots. '+', '.join(f'{m} {b[m]["full"]} trials' for m in modes))
def choose(k,x,target,e,t,b):
    n,c,d=target;N=x['n'];g=N-n
    if b:return neg('Projection: '+b)
    if k in ['CT88_56','CT226_182']:
        return neg('LP(15,8)=450560/29 < 2^14. GF4 active core has even projected binary rank <=16. Smaller active t separately excluded.')
    if d==6:return q6(k,x,n,e,t)
    if k=='CT241_193':
        return neg('Cyclic triple moments. Two closure rounds leave dimension 240. A deletion and its complement cannot both have at least three sites.')
    if k=='CB195_147':
        return neg('Three-block triple moments. Remaining dimension 576 after two rounds. Distance from any union of blocks must be <=2.')
    if k in ['CB255_207','CT255_207','CB255_183']:
        lo=85 if k!='CB255_183' else 111
        if g+2*e<lo:return neg(f'BCH moment classification: deletion differs in {e} toggles from a kernel word of weight {g}..{g+2*e}. Minimum nonzero {lo}.')
        f=f'checks/{k}_{n}_e{e}_duplicate.json'
        assert Path(f).exists()
        return neg('Rank attained. BCH toggle theorem requires a repeated retained column. Parent check minimum >=112 excludes degeneracy. Every repair has distance <=3.','attained, all children fail',f)
    if k=='CT224_182':return neg('Embedded in 256/214. Adding back the documented 32 deleted positions to T preserves its defect. Odd total gap impossible by even kernel parity.')
    if k in ['CT256_214','CB256_214','CB256_213','CB256_212','CT256_213','CT256_212']:
        if g==28 and e==2:
            f=f'checks/{k}_{n}_e{e}_duplicate.json'
            assert Path(f).exists()
            return neg('Rank attained only via a weight-32 mask and two repetitions. Check minimum >=64 excludes degeneracy. Every repair has distance <=3.','attained, all children fail',f)
        if N-x['k']==42 and g%2:return neg('BCH toggles preserve the parity of the gap. Full puncture space is even.')
        return neg(f'256/214 base defect <= {e} would need an even commuting mask in [{g},{g+2*e}]. CUT256 excludes the entire interval.')
    if k.startswith(('CB256_','CT256_')) and d==7:
        if k.endswith('_222') and (n==221 or n==222 and e==2):return reach(k,n,e)
        if n==222 and e==1:return neg('35 deleted, hence odd constant moment. Base rank <=1 forces an ordinary point. Required 34 or 36 mask excluded by CUT256.')
        if k.endswith('221') and n==222 and e==2:
            f=f'checks/{k}_{n}_e2_tests.json'
            assert len(json.load(open(f))['failed'])==10
            return unsure('A rank hit using half1.json. All ten repairs of this mask fail distance seven. Other masks open.','attained, tested child fails',f)
        return unsure('High exponent-5 columns or additional checks remain. See Seven. This row concerns the direct parent and e only.')
    if k.startswith('GAL'):
        # If ordinary reduction gives a doubly even mask, w=32 is the only
        # positive extended weight <48. The exceptional W forms require a separate test.
        sizes={u+(u%2) for u in range(t-e,t+e+1)}
        if k=='GAL213' and n==228 and t==29 and e==2:
            return neg('Only extended weight 32 survives the regular test. It forces two retained toggles with equal or zero corrections. A logical has weight at most four. Exceptional forms fail by incidence. See gal228.py.','only duplicate or exceptional failure')
        if 32 not in sizes and max(sizes)<48 and (k=='GAL212' or e==1 or t<=40):
            if e==2 and k=='GAL213':
                return neg('Axis reduction rules out every regular class. Exceptional W classes must leave a logical of weight <=7 by the incidence bound.','regular excluded, exceptional fails')
            return neg('Axis reduction leaves an extended kernel weight in '+str(sorted(sizes))+'. None is 32 or >=48.')
        return unsure('Axis reduction screens the regular classes. Remaining weights or exceptional directions open. See Galindo.')
    if k.startswith('Volokitin'):
        if e==1:
            key=N if N in (155,164) else N-1
            limit=10 if key==155 else 13
            f=Path(f'vol{key}.json')
            if f.exists():
                y=json.load(open(f))
                hits=[int(s.split()[1]) for s in y['outputs'] if s.startswith('hit')]
                files=[f'volplus{key}.json']+(['volzero164.json'] if key==164 else [])
                count=y['trials']
                for v in files:
                    doc=json.load(open(v))
                    count+=doc['expect']
                    hits.extend(int(s.split()[1]) for part in doc['out'] for s in part if s.startswith('hit'))
                if t<=limit and not any(t-x['fixed']<=j<=t for j in hits):
                    return neg(f'All {key}-core projective orbits via {count} pivot trials to {limit}. Zero defect excluded by core mask minimum.')
                if any(t-x['fixed']<=j<=t for j in hits):
                    print('vol rank candidate',k,n,e,t,hits,file=sys.stderr)
        return unsure('Longer Volokitin deletion or rank four. Bounded scan. See Volokitin.')
    if k=='CT255_211':
        if e==1:
            assert all(s.startswith(('part','hit 0 ')) for s in json.load(open('bch211.json'))['out'])
            return neg('BCH211 rank-one classification and 15117312 pivot trials. No nonzero regular or exceptional mask through 44.')
        return unsure('Cyclic BCH with different zeros. The 255/207 proof does not apply.')
    raise ValueError((k,target,e,t))
def row(k,x,target,e,t,b,part='X',alias=None):
    n,c,d=target
    name=alias or k
    if e:
        v,rank,reason,file=choose(k,x,target,e,t,b)
        id=f'{k}-{n}-{e}'
        if id in samples and v==maybe:
            a,r,y=samples[id]['tested']
            reason+=f' Rank scan {a} trials, {r} passed first 8 rows, {y} hits.'
        if v==maybe:assert id in samples or file,(k,x['n'],target,e,t)
    else:
        v=absent;rank='excluded';file=''
        if k=='CB195_147':reason='Dimension three. All eight masks weigh 0, 65, 130 or 195.'
        elif k=='CB255_207':reason='Exact MAP2-SHORTEN2-B spectrum. Nonzero minimum 85.'
        elif t%2:reason='Every basis mask on the subcode is even.'
        elif t<8:reason='Active deletion shorter than verified pure distance.'
        elif x['d']==7:reason='CUT256 excludes 34 for 256/222. Subcode kernel is contained.'
        else:reason=f'CUT256 excludes {t} for 256/214. Subcode kernel is contained.'+(' Independent 61-dimensional computation in project.out.' if t==46 else '')
    w=dict(part=part,n=n,k=c,d=d,parent_id=name,matrix_id=k,parent_n=x['n'],parent_k=x['k'],parent_d=x['d'],e=e,t=t,verdict=v,defect_test=rank,argument=reason,deleted='',added='',raw_k='',child_k='',distance='',check_file='',evidence=file,source=x['source'],matrix_file=x['file'],pauli_sha256=x['sha'])
    if file:
        doc=json.load(open(file))
        if 'deleted' in doc:
            w.update(deleted=' '.join(map(str,doc['deleted'])),added=' '.join(map(str,doc['added'])),raw_k=doc.get('raw_k',doc.get('k','')))
            assert len(doc['deleted'])==t and len(doc['added'])==e
        if v==yes:w.update(child_k=doc['final_k'],distance='exact 7',check_file=file.replace('.json','.txt'))
        else:w['distance']='failed example'
    if v==maybe and d==6 and k=='CT106_83':
        w['argument']+=' Also see screen-CT106_83-1.json for the ordinary-point cases.'
        p=json.load(open('progress106.json'))
        assert p['leaders']==210 and p['assignments']==268083789120 and not p['failures']
        w['argument']+=' Virtual classes 210/440 screened in 268083789120 pivot trials (progress106.json).'
    return w
def records():
    out=[]
    for a in S['short']:
        k=f"CB{a['parent_n']}_{a['parent_k']}"
        x=P[k];target=list(map(int,(a['hold_n'],a['hold_k'],a['hold_d'])))
        assert a['parent_id'][3:] in x['ref'] and a['hold_kind']=='derived'
        t=int(a['sites_removed'])
        assert t==x['n']-target[0] and x['n']-x['k']<=target[0]-target[1]
        assert x['n']!=256 or x['even']
        out.append(row(k,x,target,0,t,'','shorten',a['parent_id']))
    for k,x,h,e,t,b in cases():out.append(row(k,x,h,e,t,b))
    assert len(out)==len(set((z['matrix_id'],z['n'],z['k'],z['d'],z['e']) for z in out))==589
    return out
def cover(L):
    out=[]
    for z in L:
        if z['verdict']==yes:
            out.append(dict(n=z['n'],k=z['k'],d=7,parent_id=z['parent_id'],chain=f"Construction X delete {z['t']} repair {z['e']} then append 2 checks",proof='exact',witness_file=z['evidence'],by='MAP2-CONX'))
    out.append(dict(n=223,k=187,d=7,parent_id='CB256_222',chain='Construction X delete 36 repair 1 to 221/187/7 then extend by 2 fixed X sites',proof='exact',witness_file='checks/extension223.json',by='MAP2-CONX'))
    return out
def table(L):
    f=io.StringIO(newline='')
    w=csv.DictWriter(f,list(L[0]),lineterminator='\n')
    w.writeheader();w.writerows(L)
    return f.getvalue()
def stats(L):
    print(Counter((x['part'],x['verdict']) for x in L))
    print(Counter(x['defect_test'] for x in L))
    for h in S['targets'][:14]:
        print(h,Counter(x['verdict'] for x in L if x['part']=='X' and x['n']==h[0] and x['k']==h[1]))
    U=defaultdict(list)
    for x in L:
        if x['verdict']==maybe:U[x['matrix_id']].append((x['n'],x['e']))
    print(dict(U))
    print('files',len(table(L)),len(table(cover(L))))
if __name__=='__main__':
    L=records()
    if len(sys.argv)==1:stats(L)
    else:print(table(L if sys.argv[1]=='all' else cover(L)),end='')
