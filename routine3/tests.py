"""Offline guard and boundary tests. No candidate search."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from common import *
from extensions import enumerate_short,search,verify_odd
from shortening import eligible,shorten,spectrum
from mapcheck import lookup
from construction import patterns_for
from routine3 import targets, runstage
from readback import verify
import unittest,random

class Guards(unittest.TestCase):
    def setUp(self):
        self.work=ROOT/'test-data'/self._testMethodName
        self.work.mkdir(parents=True,exist_ok=True)
    def test_input(self):
        for s,n in [(b'ZII\n',2),(b'IX\nZZ\n',2),(b'ZZ\nZZ\n',2),(b'ZI\n0X\n',2)]:
            with self.assertRaises(ValueError):validate(n,0,decode(s,n),False)
        assert len(validate(2,1,decode(b'z z\nZZ\n',2),False))==1
        f=ROOT/'fixtures/118_58_12.txt'
        for t in [(118,59,12),(117,58,12),(118,58,0),(118,119,12)]:
            with self.assertRaises(ValueError):candidate(f,*t)
    def test_random_control(self):
        g=decode(frozen(A/'control-random.txt'),125)
        validate(125,113,g)
        ee,pairs=add.small(125,g)
        assert len(ee)==proof(A/'controls.json')['negative_errors']==2045
        assert add.solve(125,g,ee) is None
        rec=add.contradiction(125,g,ee)
        assert rec
        verify_odd(125,g,ee,rec,4)
    def test_copied_join(self):
        from shortwords import words
        from certificates import readwords
        g=list(map(z.pack,['XZZXI','IXZZX','XIXZZ','ZXIXZ']))
        for w in range(1,6):
            ee,exact=words(5,g,w)
            assert exact and ee==[x for x in range(1,1024) if z.wt(x,5)<=w and logical(5,g,x)]
        for name in ['positive','random']:
            g=decode(frozen(A/f'control-{name}.txt'),125)
            if name=='positive':g=g[:-1]
            ee,complete=words(125,g,3)
            assert complete and set(ee)==set(add.small(125,g)[0])
            short,complete=words(125,g,3,5)
            assert not complete and len(short)==5 and set(short)<=set(ee)
        for name in ['T117_93','T75_45']:
            row=olda()[name]
            q=proof(A/row['details'])
            n=q['active']
            g=list(map(z.pack,q['active_checks']))
            ee,complete=words(n,g,int(row['d'])-1)
            assert complete and len(ee)==int(row['active_short_logicals'])
            assert set(ee)==set(readwords(A/q['prefix'],n))
    def test_tiny_logicals(self):
        # Check the 5-qubit stabilizer and a subspace by all 4^5 Paulis.
        for rows in [['XZZXI','IXZZX','XIXZZ','ZXIXZ'],['XZZXI','IXZZX']]:
            g=list(map(z.pack,rows))
            for d in (2,3,4,5):
                ee,exact=enumerate_short(5,g,d,Context((5,1,d),[],self.work,10))
                assert exact and set(ee)=={x for x in range(1,1024) if z.wt(x,5)<d and logical(5,g,x)}
    def test_absorb(self):
        # One syndrome bit cannot detect all three weight-two X products.
        # Whichever one is absorbed, another commuting class survives.
        g=[z.pack('ZZZ')]
        ee=[z.pack(s) for s in ('XXI','IXX','XIX')]
        h,no,tries=search(3,g,1,ee,Context((3,1,3),[],self.work,30),True)
        assert h is None and no
        # Anticommuting X,Z,Y on one site can instead be absorbed/detected.
        ee=[z.pack(s) for s in ('XII','ZII','YII')]
        h,no,tries=search(3,[],1,ee,Context((3,2,2),[],self.work,30),True)
        assert h and all(not logical(3,h,v) for v in ee)
    def test_add_many(self):
        # Positive subcode control for j=1,2,3 on the standard even-length code.
        g=[z.pack('XXXXXX'),z.pack('ZZZZZZ')]
        for j in [1,2,3]:
            out=reduce_dimension(6,g,4-j)
            assert contained(g,out) and len(out)==2+j
            assert not any(logical(6,out,v) for col in cx.single(out,6) for syn,v in col)
    def test_gram_screen(self):
        rng=random.Random(20261228)
        for tag in ['GALINDO255','TWD257','VOL164']:
            p=next(p for p in catalog() if p['id']==tag)
            N=p['n'];g=read_parent(p);small=patterns_for(g,N)
            for m in [1,2,3,4,12]:
                S=rng.sample(range(N),m)
                r=cut.add(small[i] for i in S)
                rank=len(z.basis((r>>(8*i))&255 for i in range(8)))
                g0=z.restrict(g,N,sum(1<<i for i in S))
                assert rank%2==0 and rank<=len(z.basis(z.gram(g0,m)))
    def test_partial(self):
        p=next(p for p in catalog() if p['id']=='CRICK255')
        ctx=Context((227,205,5),[],self.work,20)
        assert eligible(p,ctx.t) and shorten(ctx,p)['verdict']==UNKNOWN
        assert shorten(Context((240,218,5),[],self.work,20),p)['verdict']==ABSENT
    def test_stronger(self):
        p=next(p for p in catalog() if p['id']=='VOL164')
        ctx=Context((41,21,6),[],self.work,20)
        assert p['d']==5 and eligible(p,ctx.t)
        out=shorten(ctx,p)
        assert out['verdict']==REACHED
        verify(self.work/out['route'],True)
    def test_evidence(self):
        # Artificial map rows exercise guard behavior, never treated as real evidence.
        path=self.work/'mock.csv'
        head='n k table_lower public_d derived_d public_d_source public_parent screen_warning_d upper_used ours_d ours_status verdict'.split()
        def test(n0=0,k0=0,value=0,s='synthetic',skip=False):
            with path.open('w',encoding='utf8',newline='') as h:
                writer=csv.DictWriter(h,fieldnames=head)
                writer.writeheader()
                for n,k in [(118,58),(117,58),(119,58),(118,59)]:
                    if skip and n==119:continue
                    writer.writerow(dict(n=n,k=k,public_d=value if (n,k)==(n0,k0) else 10,
                                         public_d_source=s if (n,k)==(n0,k0) else 'test',
                                         ours_d=13,ours_status='possibly new, on hold',screen_warning_d=13,upper_used=14))
            return lookup(Context((118,58,12),[],self.work,10),path)['verdict']
        assert test()==ABSENT
        assert test(skip=True)==UNKNOWN
        assert test(119,58,12)==ABSENT and test(119,58,13)==REACHED
        assert test(117,58,12)==REACHED and test(118,59,12)==REACHED
        assert test(118,58,12,'source unclear')==UNKNOWN
    def test_skips(self):
        t=(118,58,12)
        result,rows=runstage(Context(t,[],self.work,-1),'cut',False)
        assert result['verdict']==UNKNOWN and result['skipped']==len(rows)==6
        assert all(r['verdict']==UNKNOWN for r in rows)
        assert len(targets((125,112,4),'add'))==3
    def test_no_verdict_by_parameters(self):
        g=decode(frozen(ROOT/'fixtures/133_112_5.txt'),133)
        p=next(p for p in catalog() if p['id']=='VOL164')
        out=shorten(Context((133,112,5),g,self.work,20),p)
        assert out['verdict']==REACHED and not out['same_span_as_candidate']
        verify(self.work/out['route'])
if __name__=='__main__':
    result=unittest.main(exit=False,verbosity=2)
    print(limits.usage())
    sys.exit(0 if result.result.wasSuccessful() else 1)
