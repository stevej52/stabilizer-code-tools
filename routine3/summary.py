"""Collect the eight final receipts. Read only the verified_* control runs."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from common import *
from controls import CASES,verify
from readback import verify as read_child

def write(name,rows):
    with (ROOT/name).open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
def main():
    results=[]
    leaders=[]
    files=0
    for case in CASES:
        t,stage,alias=case
        n,k,d=t
        name='verified_'+'_'.join(map(str,t))
        folder=ROOT/'runs'/name
        checked=verify(case,folder)
        r=json.loads((folder/'summary.json').read_bytes())
        assert r['status']=='finished' and r['recheck'] and not r['errors']
        steps=r['steps']
        assert all(a in steps for a in ('map','cut','add','x'))
        for path in folder.glob('*.txt'):
            assert read_child(path.with_suffix('.json'))==path.name
            files+=1
        def ref(fname):return (folder/fname).relative_to(ROOT).as_posix()
        results.append(dict(n=n,k=k,d=d,verdict=r['verdict'],
            map=steps['map']['verdict'],cut=steps['cut']['verdict'],add=steps['add']['verdict'],
            construction_x=steps['x']['verdict'],seconds=r['resources']['elapsed_s'],
            peak_MiB=r['resources']['job_peak_MiB'],control=alias or 'earlier exclusions',
            control_children=' | '.join(ref(f) for f in checked.get('children',[])),
            undecided_add=' '.join(checked.get('undecided_add',[])),summary=ref('summary.json'),routes=ref('routes.csv')))
        if not stage:
            for step in ('cut','add','x'):
                rows=json.loads((folder/(step+'.json')).read_bytes())
                for i,q in enumerate(rows):
                    assert not q.get('skipped') and not q.get('error')
                    leaders.append(dict(n=n,k=k,d=d,step=step,parent=q['parent'],
                            aliases=' '.join(q['aliases']),parent_n=q['parent_n'],parent_k=q['parent_k'],
                            parent_d=q['parent_d'],amount=q['amount'],verdict=q['verdict'],
                            evidence=q.get('verification',''),reason=q['reason'],file=ref(step+'.json'),
                            index_0_based=i))
    assert files==49 and len(leaders)==96
    assert sum(r['verdict']==ABSENT for r in leaders)==91
    assert sum(r['verdict']==UNKNOWN for r in leaders)==5
    write('CONTROLS.csv',results)
    write('LEADERS.csv',leaders)
    print('8 controls, 49 child files, 96 leader tests, 91 excluded and 5 undecided',limits.usage())
if __name__=='__main__':main()
