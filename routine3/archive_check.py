"""Offline consistency sweep. Replays stored negative decisions on the catalog rows."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from common import *
import collections, traceback
from certificates import replay, binding
from construction import construct,eligible_x
from shortening import shorten,eligible
from routine3 import targets
def main():
    parents=catalog()
    cases={t:p for p in parents for t in p['aliases']}
    report=collections.Counter()
    failures=[]
    for tag,r in olda().items():
        try:
            p=cases[tag]
            ctx=Context(word_id(r),[],ROOT,90)
            assert p['n']==ctx.t[0] and p['k']==ctx.t[1]+int(r['j'])
            out=replay(ctx,p,read_parent(p),tag)
            assert out['verdict']==r['verdict']
            report['add '+r['verdict']]+=1
        except Exception: failures.append((tag,traceback.format_exc(limit=3)))
    print(report,'errors',len(failures),limits.usage(),flush=True)
    for (t,tag,e),r in oldx().items():
        try:
            p=cases[tag]
            assert eligible_x(p,t)
            if r['verdict']==ABSENT:
                ctx=Context(t,[],ROOT,90)
                out=construct(ctx,p,e)
                assert out['verdict']==ABSENT,(t,tag,e,out)
                report['x '+out['verification']]+=1
            else:
                report['x present in scope '+r['verdict']]+=1
        except Exception:failures.append(((t,tag,e),traceback.format_exc(limit=3)))
    for r in table_rows(X/'CONX.csv'):
        if r['part']!='shorten':continue
        try:
            p=cases[r['matrix_id']]
            t=word_id(r)
            assert eligible(p,t)
            out=shorten(Context(t,[],ROOT,90),p)
            assert out['verdict']==r['verdict']==ABSENT
            report['CertBounds cut']+=1
        except Exception:failures.append((r['matrix_id'],traceback.format_exc(limit=3)))
    print(report,'errors',len(failures),limits.usage(),flush=True)
    for err in failures[:6]:print(err)
    if not failures:
        assert report['add proved absent']==170 and report['add undecided']==114
        assert report['CertBounds cut']==45
        assert sum(n for k,n in report.items() if k.startswith('x ') and 'present in' not in k)==488
    put(ROOT/'archive_check.json',dict(counts=report,failures=failures,resources=limits.usage()))
    assert not failures
if __name__=='__main__':main()
