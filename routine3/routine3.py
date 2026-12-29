"""ROUTINE3 candidate screen. Use python -I -B routine3.py --help (Windows, 64-bit Python 3.10+)."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from common import *
from mapcheck import lookup
from shortening import shorten,eligible
from extensions import extend
from construction import construct,eligible_x
import argparse, datetime, collections, subprocess, traceback

STEPS=('map','cut','add','x')

def targets(t,step):
    n,k,d=t
    if step=='cut':
        seq=[(p,0) for p in catalog() if eligible(p,t)]
    elif step=='add':
        seq=[(p,p['k']-k) for p in catalog() if p['n']==n and 1<=p['k']-k<=3]
        for j in range(1,min(3,n-k)+1):
            if not any(num==j for p,num in seq):
                seq.append((None,j))
    elif step=='x':
        seq=[(p,e) for p in catalog() if eligible_x(p,t) for e in (1,2)]
        # The previous successes are cheap deterministic reproductions.
        seq.sort(key=lambda pair: not any(oldx().get((t,name,pair[1]),{}).get('verdict')==REACHED
                                         for name in pair[0]['x']))
    else:raise ValueError(step)
    return seq

def pending(p,j,stage):
    return dict(parent=p['id'] if p else 'matrix unavailable',
                parent_n=p['n'] if p else None,parent_k=p['k'] if p else None,
                parent_d=p['d'] if p else None,aliases=p['aliases'] if p else [],
                span=p['span'] if p else None,step=stage,amount=j)

def runstage(ctx,stage,all_parents):
    start=time.perf_counter()
    jobs=targets(ctx.t,stage)
    rows=[]
    hit=None
    for p,j in jobs:
        desc=pending(p,j,stage)
        before=time.perf_counter()
        if hit and not all_parents:
            out=answer(UNKNOWN,'Stopped after first reach',skipped=True)
        elif ctx.remaining()<=0:
            out=answer(UNKNOWN,'Time budget exhausted',skipped=True)
        elif not p:
            out=answer(UNKNOWN,f'No verified matrix on hand for {ctx.t[0]}/{ctx.t[1]+j}')
        else:
            try:
                if stage=='cut':out=shorten(ctx,p)
                elif stage=='add':out=extend(ctx,p)
                else:out=construct(ctx,p,j)
            except subprocess.TimeoutExpired:
                out=answer(UNKNOWN,'Proof replay exceeded budget')
            except (ValueError, AssertionError, OSError, KeyError, IndexError, subprocess.CalledProcessError) as exc:
                out=answer(UNKNOWN,'Evidence or computation failed. See error field',
                           error=traceback.format_exc(limit=5))
        assert out['verdict'] in (ABSENT,UNKNOWN,REACHED)
        if out['verdict']==REACHED and not hit:hit=out
        rows.append(dict(**desc,**out,elapsed_s=round(time.perf_counter()-before,4)))
    counts=collections.Counter(r['verdict'] for r in rows if not r.get('skipped'))
    skipped=sum(bool(r.get('skipped')) for r in rows)
    result=dict(counts=dict(counts),eligible=len(rows),skipped=skipped,
                errors=sum('error' in r for r in rows),file=stage+'.json',
                elapsed_s=round(time.perf_counter()-start,4))
    if hit:result.update(hit)
    elif counts[UNKNOWN] or skipped or ctx.t[1]==0:
        result.update(answer(UNKNOWN,'At least one route unproved, unavailable or out of scope'))
    else:
        result.update(answer(ABSENT,'All eligible catalog routes excluded' if rows else 'No eligible parent in catalog'))
    put(ctx.folder/(stage+'.json'),rows)
    return result,rows

def selected_output(label):
    if label:
        require(bool(re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]{0,99}',label)) and not label.endswith('.'),
                'Use a fresh run name of up to 100 simple characters')
    else:label=datetime.datetime.now().strftime('%Y%m%d-%H%M%S-%f')
    path=ROOT/'runs'/label
    require(path.resolve().is_relative_to(ROOT),'Unsafe result path')
    path.mkdir(parents=True,exist_ok=False)
    return path

def main(args):
    t=(args.n,args.k,args.d)
    g,inp=candidate(args.matrix,*t)
    folder=selected_output(args.name)
    ctx=Context(t,g,folder,args.seconds,args.recheck)
    receipt=dict(candidate=inp,steps={},catalog_sha256=(ROOT/'catalog.sha256').read_text().strip(),
        catalog_size=len(catalog()),complete_scope='fixed local matrix catalog and direct routes only',
        run=folder.name,recheck=args.recheck,seconds_budget=args.seconds)
    rows=[]
    print('Output',folder,flush=True)
    stages=[args.step] if args.step else STEPS
    hit=None
    for stage in stages:
        start=time.perf_counter()
        if hit and not args.all:
            result=answer(UNKNOWN,'Not run. Earlier step reached the place',skipped=True)
        elif stage=='map':
            result=lookup(ctx,args.map)
            result['elapsed_s']=round(time.perf_counter()-start,4)
            rows.append(dict(step=stage,**result))
        else:
            result,trials=runstage(ctx,stage,args.all)
            rows.extend(trials)
        if result['verdict']==REACHED and not hit:hit=stage
        receipt['steps'][stage]=result
        if result.get('skipped') is True:
            print(stage,'skipped after',hit,'reached',flush=True)
        else:
            print(stage,result['verdict'],result.get('counts',''),result.get('child',''),
                  result.get('elapsed_s',''),'s',flush=True)
            if result.get('matrix_note'):print(' ',result['matrix_note'],flush=True)
            if result.get('errors'):print(' Evidence errors in',result['file'],flush=True)
        put(folder/'summary.json',dict(receipt,status='in progress'))
    with (folder/'routes.csv').open('w',encoding='utf8',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=['step','parent','parent_n','parent_k','parent_d','amount',
                    'verdict','reason','child','route','verification','skipped','elapsed_s','error'],
                    extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)
    errors=sum('error' in r for r in rows)
    if hit:verdict=REACHED
    elif any(r['verdict']==UNKNOWN for r in receipt['steps'].values()):verdict=UNKNOWN
    else:verdict=ABSENT
    receipt.update(status='finished',verdict=verdict,first_reached=hit,errors=errors,
                   scope='only '+args.step if args.step else 'map and three catalog tests',
                   interpretation='Parameter screen only. No candidate distance or novelty certification.',
                   resources=limits.usage())
    put(folder/'summary.json',receipt)
    print(receipt['scope'],verdict,receipt['resources'],flush=True)
    print('Parameter screen only. Candidate distance is not certified.',flush=True)
    return 2 if errors else 0

def parse():
    p=argparse.ArgumentParser(description='Screen a binary stabilizer parameter claim using local evidence.')
    p.add_argument('matrix',type=Path,help='text checks, one row of I X Y Z per line')
    for name in ('n','k','d'):p.add_argument(name,type=int)
    p.add_argument('--step',choices=STEPS,help='run one step alone')
    p.add_argument('--all',action='store_true',help='diagnostic only: continue after a hit, including other parents')
    p.add_argument('--recheck',action='store_true',help='also recompute quadratic halves and commutation labels')
    p.add_argument('--name',help='unique output folder name under runs/')
    p.add_argument('--map',type=Path,default=MAP/'MAP.csv',help='local edition-2 MAP.csv')
    p.add_argument('--seconds',type=float,default=480,help='cooperative budget, default 480 seconds')
    args=p.parse_args()
    if not 0<args.seconds<=540:p.error('--seconds must be in (0,540]')
    return args

if __name__=='__main__':
    try:sys.exit(main(parse()))
    except (ValueError,OSError,AssertionError) as e:
        print('No decision:',type(e).__name__,str(e),file=sys.stderr)
        sys.exit(2)
