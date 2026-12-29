from child import *
from family import matrix,subset
import subprocess,sys
def coset_checks(Q,n,goal):
    V=Q.copy()
    rng=random.Random(n+604)
    while len(V)<goal:
        S=null([swap(x,n) for x in V],2*n)
        v=lin(S,rng.getrandbits(len(S)))
        if red(elim(V),v):V.append(v)
    assert not any(gram(V,n)) and len(basis(V))==goal
    return V
def direct(Q,n):
    data=[str(n)]+[f'{z} {x}' for x,z in columns(Q,n)]
    res=subprocess.check_output(['seven.exe'],input=('\n'.join(data)+'\n').encode()).decode().splitlines()
    print(n,len(Q),res,flush=True)
    if res[0].startswith('collision'):return dict(collision=res[0],lower=None)
    cnt=int(res[0].split()[1])
    assert cnt==sum(3**i*math.comb(n,i) for i in range(4))
    out=dict(unique_through_three=cnt,lower=7)
    if res[1].startswith('logical'):
        nums=list(map(int,res[1].split()[1:]))
        s=['I']*n
        for j,t in zip(nums[::2],nums[1::2]):s[j]='XZY'[t]
        v=pack(s)
        assert wt(v,n)==7 and not any(sym(v,u,n) for u in Q) and red(elim(Q),v)
        out.update(upper=7,logical=pauli(v,n))
    return out
def canonical(R):
    E=elim(R)
    for i in sorted(E):E[i]=red({j:v for j,v in E.items() if j<i},E[i])
    return [E[j] for j in sorted(E)]
def build(k,v,e):
    T=json.load(open('half'+str(v)+'.json'))['mask']
    if v!=e and k.endswith('_222'):
        assert v==1 and e==2
        T|=1<<next(bits(low(256)^T))
    m=256-T.bit_count()
    R=matrix(k)
    S=restrict(R,256,low(256)^T)
    H=canonical(S)
    assert len(H)==len(R) and len(basis(gram(H,m)))==2*e
    Q,n=repair(H,m)
    F=coset_checks(Q,n,36)
    assert n in [221,222]
    return R,S,H,Q,F,T,n,m
def go(k,v,e):
    R,S,H,Q,V,T,n,m=build(k,v,e)
    name=f'checks/{k}_{n}_e{e}'
    p=dict(parent=k,parent_N=256,sha256=parents[k]['sha'],source=parents[k]['source'],target=[n,n-36,7],deleted=list(bits(T)),added=list(range(m,n)),e=e,rank=2*e,restricted_rank=len(H),raw_k=n-len(Q),raw=[pauli(u,n) for u in Q],final_k=n-36,final=[pauli(u,n) for u in V])
    for label,Z in [('raw_proof',Q),('final_proof',V)]:
        if k=='CT256_222':
            q=json.load(open(name.replace('CT','CB')+'.json'))
            assert p['raw']==q['raw'] and p['final']==q['final']
            p[label]=q[label]
            p['identical_checks_to']=name.replace('CT','CB')+'.json'
        else:p[label]=direct(Z,n)
        if not p[label]['lower']:break
    dump(name+'.json',p)
    if 'final_proof' in p and p['final_proof']['lower']==7:
        Path(name+'.txt').write_text('\n'.join(p['final'])+'\n')
        print('proved',name,flush=True)
if __name__=='__main__':
    for v,e in [(1,1),(2,2),(1,2)]:
        for k in ['CB256_222','CT256_222']:go(k,v,e)
    for k in ['CB256_221','CT256_221']:go(k,1,2)
