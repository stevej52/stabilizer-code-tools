"""Launch a fresh capped process per control. Keep outputs immutable by using a new prefix."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from common import *
import argparse, subprocess

CASES=[((133,112,5),'cut','VOL164'),((173,151,5),'cut','CRICK255'),((221,185,7),'x','CT256_222'),
       ((125,112,4),'add','T125_113'),((118,58,12),'',''),((126,82,9),'',''),((75,43,8),'',''),((218,176,8),'','')]
def verify(case,folder):
    t,stage,alias=case
    def load(name):return json.loads((folder/name).read_bytes())
    receipt=load('summary.json')
    assert receipt['status']=='finished' and not receipt['errors']
    assert receipt['catalog_sha256']==(ROOT/'catalog.sha256').read_text().strip()
    for s,result in receipt['steps'].items():
        assert not result.get('skipped')
    if stage:
        assert receipt['steps'][stage]['verdict']==REACHED
        trials=load(stage+'.json')
        got=[r for r in trials if alias in r['aliases'] and r['verdict']==REACHED]
        assert got,(alias,trials[:1])
        if stage=='x':assert {r['amount'] for r in got}=={1,2}
        for r in got:
            meta=load(r['route']);data=(folder/r['child']).read_bytes()
            assert meta['sha256']==digest(data) and meta['target']==list(t)
            validate(t[0],t[1],decode(data,t[0]))
        return dict(reproduced=alias,children=[r['child'] for r in got])
    s=receipt['steps']
    assert s['map']['verdict']==s['cut']['verdict']==ABSENT
    assert s['add']['verdict']==UNKNOWN
    assert s['x']['verdict']==ABSENT
    cuts=load('cut.json')
    assert len(cuts)=={118:6,126:6,75:10,218:6}[t[0]]
    assert all(r['verdict']==ABSENT for r in cuts)
    adds=load('add.json')
    prior={tag:r['verdict'] for tag,r in olda().items() if word_id(r)==t}
    assert len(adds)==len(prior)==3
    for tag,state in prior.items():
        match=[r for r in adds if tag in r['aliases']]
        assert len(match)==1 and match[0]['verdict']==state,(tag,match)
    repairs=load('x.json')
    assert len(repairs)=={118:12,126:12,75:20,218:12}[t[0]]
    assert all(r['verdict']==ABSENT for r in repairs)
    prev={(tag,e) for (u,tag,e),row in oldx().items() if u==t and row['verdict']==ABSENT}
    for tag,e in prev:
        match=[r for r in repairs if tag in r['aliases'] and r['amount']==e]
        assert len(match)==1 and match[0]['verdict']==ABSENT,(tag,e,match)
    assert len(prev)=={118:12,126:12,75:16,218:8}[t[0]]
    return dict(cuts=len(cuts),prior_x_absent=len(prev),catalog_x_absent=len(repairs),
                prior_add_absent=sum(v==ABSENT for v in prior.values()),
                undecided_add=[tag for tag,v in prior.items() if v==UNKNOWN],
                undecided_x=[(r['parent'],r['amount']) for r in repairs if r['verdict']==UNKNOWN])

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('prefix')
    ap.add_argument('--verify',action='store_true')
    ap.add_argument('--quick',action='store_true')
    ap.add_argument('--full',action='store_true',help='exercise all four stages on positive controls too')
    args=ap.parse_args()
    assert re.fullmatch('[A-Za-z0-9_-]{1,40}',args.prefix)
    summary=[]
    for case in CASES:
        t,stage,alias=case
        code='_'.join(map(str,t))
        name=args.prefix+'_'+code
        folder=ROOT/'runs'/name
        if not args.verify:
            fixture=ROOT/'fixtures'/(code+'.txt')
            frozen(fixture)
            cmd=[sys.executable,'-I','-B',str(ROOT/'routine3.py'),str(fixture),*map(str,t),'--all','--name',name]
            if stage and not args.full:cmd+=['--step',stage]
            if not args.quick:cmd+=['--recheck']
            subprocess.run(cmd,check=True,cwd=ROOT,creationflags=subprocess.BELOW_NORMAL_PRIORITY_CLASS,timeout=590)
        checked=verify(case,folder)
        receipt=json.loads((folder/'summary.json').read_bytes())
        print('PASS',t,checked,flush=True)
        summary.append(dict(target=t,run=name,steps=list(receipt['steps']),**checked,**receipt['resources']))
    assert sum(r.get('prior_x_absent',0) for r in summary)==48
    assert sum(r.get('catalog_x_absent',0) for r in summary)==56
    assert sum(r.get('prior_add_absent',0) for r in summary)==7
    assert sum(r.get('cuts',0) for r in summary)==28
    path=ROOT/'runs'/(args.prefix+'.json')
    if args.verify:assert json.loads(path.read_bytes())==json.loads(json.dumps(summary))
    else:put(path,summary)
    print('ALL PASS',limits.usage())

if __name__=='__main__':main()
