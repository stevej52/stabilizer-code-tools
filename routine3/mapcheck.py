"""Step 0. Read the current map snapshot, never incorporate held values as public bounds."""
from common import *

def neighbors(n,k):
    yield n,k,'at target',0
    if k>0 and k<n:yield n,k+1,'subcode to target',0
    if k>0 and k<n:yield n-1,k,'append a fixed site to reach target (reverse loses one distance)',0
    if k>0:yield n+1,k,'delete a site to reach target (reverse appends a fixed site)',-1
    # Outgoing subcode and conditional pure rules are informational.
    if k>1:yield n,k-1,'subcode from target',None
    if k>=1 and n>k+1:yield n-1,k+1,'pure deletion from target',None
    if k>=1:yield n+1,k-1,'conditional pure deletion to target',None

def nval(s):
    return int(s) if s else 0

def best(r):
    return max(nval(r[key]) for key in ('table_lower','public_d','derived_d'))

def uncert(s):
    return bool(re.search(r'\b(unclear|unverified source|source unknown|source missing|disputed)\b',s.lower()))

def known_matrix(ctx,row):
    """Dereference a stored witness. No search for new supports or added-check detectors."""
    from shortening import eligible,shorten
    from construction import previous_child
    n,k,d=ctx.t
    if k==0:return None
    parents=catalog()
    named=lambda p:any(a in row['source'] for a in p['aliases'])
    same=[p for p in parents if p['n']==n and p['k']>=k and p['d']>=d]
    if same:
        sig=stamp(n,ctx.g)
        p=min(same,key=lambda a:(a['span']!=sig,a['k']!=k,not named(a),a['k']))
        g=read_parent(p)
        h=reduce_dimension(n,g,k)
        return ctx.save('map_'+p['id'],p,g,h,'Direct catalog matrix or standard subcode',
                        appended=lines(n,h[len(g):]))
    known=[p for p in parents if eligible(p,ctx.t) and
           int(p.get('c',{}).get('available','0'),16)>>n&1]
    if known:
        p=min(known,key=lambda a:not named(a))
        item=shorten(ctx,p,archived=True)
        if item['verdict']==REACHED:return item
    for (t,tag,e),old in oldx().items():
        if old['verdict']==REACHED and t[:2]==(n,k) and t[2]>=d:
            p=next(p for p in parents if tag in p['x'])
            return previous_child(ctx,p,read_parent(p),e,archived=True)
    return None

def lookup(ctx,path):
    n,k,d=ctx.t
    data=path.read_bytes()
    rows=records(data)
    table={(int(r['n']),int(r['k'])):r for r in rows}
    require(len(table)==len(rows),'Duplicate coordinates in MAP.csv')
    evidence=[]
    routes=[]
    unclear=[]
    missing=[]
    for a,b,rule,offset in neighbors(n,k):
        if not (1<=a and 0<=b<=a):continue
        if a>256:
            evidence.append(dict(n=a,k=b,step=rule,status='outside edition 2'))
            if a==n and b==k:missing.append([a,b])
            continue
        r=table.get((a,b))
        if not r:
            if offset is not None:missing.append([a,b])
            continue
        fields=('table_lower','public_d','derived_d','public_d_source','public_parent',
                'screen_warning_d','upper_used','ours_d','ours_status','verdict')
        entry={key:r[key] for key in fields}
        entry.update(n=a,k=b,step=rule,map_lower=best(r),toward_target=None if offset is None else best(r)+offset)
        evidence.append(entry)
        if offset is None:continue
        if 'unclear' in (r.get('ours_status','')+' '+r.get('verdict','')).lower():
            unclear.append([a,b,'status'])
        for field,source in [('table_lower','codetables.de frozen table'),
                             ('public_d',r['public_d_source']),('derived_d',r['public_parent'])]:
            value=nval(r[field])
            if not value:continue
            if not source.strip() or uncert(source):
                unclear.append([a,b,field])
            elif value+offset>=d:
                routes.append(dict(n=a,k=b,field=field,bound=value,implied=value+offset,source=source,step=rule))
    item=table.get((n,k),dict.fromkeys(('table_lower','public_d','derived_d','upper_used',
                                       'ours_d','ours_status','screen_warning_d'),''))
    info=dict(map_file=str(path),map_sha256=digest(data),target=ctx.t,neighbors=evidence,
              valid_routes=routes,unclear=unclear,missing=missing,
              above_upper=bool(item['upper_used'] and d>int(item['upper_used'])),
              held=item['ours_status'],warnings=item['screen_warning_d'])
    put(ctx.folder/'map.json',info)
    if routes:
        row=max(routes,key=lambda a:a['implied'])
        result=answer(REACHED,row['step']+' | '+row['source'],route='map.json',bound=row['implied'])
        # A bibliographic entry need not carry a matrix. Only attach a file
        # that can actually be built from a verified parent.
        found=known_matrix(ctx,row)
        if found:
            result['map_reason']=result['reason']
            result.update(found)
            result['map_route']='map.json'
        else:
            result['matrix_note']='Parameter evidence in map.json. No direct catalog matrix attached.'
    elif missing or unclear or info['above_upper'] or k==0:
        result=answer(UNKNOWN,'Missing or unclear evidence, state convention, or upper-bound conflict',route='map.json')
    else:
        result=answer(ABSENT,'No sufficient entry in this map or its unconditional one-step predecessors',route='map.json')
    result.update(public_or_derived=best(item),ours=item['ours_d'],ours_status=item['ours_status'],
                  screen_warning_d=item['screen_warning_d'],above_upper=info['above_upper'])
    return result
