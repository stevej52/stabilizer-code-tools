from quartic import *
from project import tofield,tosites
P=json.load(open('parents.json'))
def matrix(k):return list(map(pack,P[k]['S']))
def subset(key,sub):
    r=elim(matrix(sub))
    assert all(not red(r,u) for u in matrix(key)),(key,sub)
def checkmin():
    blocks=[[trace(e,j) for j in range(8)] for e in [1,3,5,7]]
    def fields(A):return [sum(1<<F[i] for i in bits(a)) for a in A]
    for key,expect in [('CB255_207',32),('CB256_214',25),('CB256_222',25)]:
        n=P[key]['n']
        R=matrix(key)
        proj=blocks[0]+blocks[1]+blocks[2]+(blocks[3] if n==255 else [low(256)])
        B=[tofield(v&low(n)) for v in R]
        assert len(basis(B+proj))==len(basis(B))==expect
        A=[tofield(v) for v in basis(R) if v<1<<n]
        if n==255:assert len(basis(A+blocks[0]+blocks[1]))==len(A)==16
        assert len(basis(R+[swap(v,n)^((v>>n)<<n) for v in R]))==len(R)
    assert math.gcd(7,255)==1
    rows=[' '.join(str((v>>(i*64))&low(64)) for i in range(4)) for B in blocks for v in span(B)]
    out=subprocess.check_output(['minimum.exe'],input=('\n'.join(rows)+'\n').encode()).decode()
    ans=[int(r.split()[1]) for r in out.splitlines()]
    print('binary minima',ans)
    assert min(ans[1],(3*ans[3]+1)//2)>88
    assert min(ans[2],64)>60
    return ans
def checkcut():
    records={}
    for k,tag,q in [('CB256_214','e86',214),('CB256_222','e85',222)]:
        checks=[int(a,16) for a in json.load(open(root/f'CAND6/rebuilt/{tag}.json'))['checks']]
        p=json.load(open(root/f'CAND6/perm-g{q}.json'))['at_grassl_site_take_edel']
        assert sorted(p)==list(range(256))
        H=patterns(matrix(k),256)
        def field(u):return sum(1<<p[j] for j in bits(u))
        assert len(basis(list(map(field,H))+checks))==len(basis(checks))==len(basis(H))
        r={int(x['w']):x['decision'] for x in readcsv(root/'CUT256/SIZES.csv') if x['checks']==str(256-q)}
        assert all(r[w]=='none' for w in range(16,48 if q==214 else 38,2) if w!=32)
        print(k,'projection',len(basis(checks)),r[32],r[38])
        records[k]=r
        for a in ['CB','CT']:
            for b in range(q-2,q+1):subset(k,a+f'256_{b}')
    subset('CB255_207','CT255_207')
    subset('CT255_207','CB255_207')
    return records
def verify_zeros():
    specs=[('CB255_207',1109,[1,2,3,5,6,7]),('CB255_183',1106,[1,2,3,5,6,7,9,10,11]),('CB256_214',1138,[1,2,0,3,5,6]),('CB256_222',1139,[1,2,0,3,5])]
    data=(root/'PUBLIC1/sources/public/cert-algebraic_witnesses.jsonl').read_text(encoding='utf8').splitlines()
    for m,(k,id,A) in enumerate(specs):
        cert=json.loads(data[id-1])
        n=P[k]['n']
        Z=cert['Z_0' if n==256 else 'Z']
        assert sorted({j*4**i%255 for j in A for i in range(4)})==Z
        R=matrix(k)
        span_eq=elim(swap(v,n) for v in R)
        assert 2*len(Z)==len(span_eq)
        for a in Z:
            for bit in range(8):
                g=0
                for i in range(n):
                    if i==255 and a:continue
                    g|=((F[i*a%255]>>bit)&1)<<i
                    g|=((F[(i*a+85)%255]>>bit)&1)<<(i+n)
                assert not red(span_eq,g)
        out=subprocess.check_output(['moments.exe',*map(str,A)]).decode().replace('\r','')
        assert out==Path(f'moment{m}.out').read_text()
        print(k,out.splitlines()[-1])
def checkgal():
    x=old()
    B=[sum(1<<j for j in range(256) if j&i==i) for i in range(256) if i.bit_count()<=3]+[trace(27,j) for j in range(8)]
    v=elim(B)
    for k in ['GAL213','GAL212']:
        H=patterns(matrix(k),255)
        G=null(H,255)
        Q=[sum(1<<F[-i%255] for i in bits(z))|par(z) for z in G]
        assert all(not red(v,z) and not z.bit_count()%4 and all(not par(z&y) for y in Q) for z in Q)
if __name__=='__main__':
    verify_zeros()
    checkgal()
    dump('family.json',dict(minima=checkmin(),CUT256=checkcut()))
