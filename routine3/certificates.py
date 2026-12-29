"""Bind ONECHECK exclusions to this exact logical quotient."""
from common import *
import random, struct, subprocess

def binding(p,tag,g,ctx):
    row=olda()[tag]
    q=proof(A/row['details'])
    b=frozen(A/row['parent_file'])
    n=p['n']
    assert digest(b)==q['sha'] and same_span(decode(b,n),g)
    m,h,pad=active(n,g)
    a=list(map(z.pack,q['active_checks']))
    assert pad==q['fixed'] and q['active']==m and same_span(h,a)
    assert q['target']==list(word_id(row)) and tuple(q['parent'][:2])==(n,p['k'])
    assert int(row['j'])==p['k']-ctx.t[1] and int(row['d'])<=ctx.t[2]
    return row,q,m,a

def readwords(path,n):
    data=frozen(path)
    w=(2*n+7)//8
    assert len(data)%w==0
    return [int.from_bytes(data[i:i+w],'little') for i in range(0,len(data),w)]

def verify_words(n,g,ee,d):
    b=z.elim(g)
    G=[z.swap(x,n) for x in g]
    for x in ee:
        assert x<1<<(2*n) and 0<z.wt(x,n)<d and all(not z.par(y&x) for y in G) and z.red(b,x)

def verify_odd(m,h,ee,rec,d):
    a=rec['odd_indices']
    assert len(a)%2==1 and len(a)==len(rec['blockers'])
    verify_words(m,h,[ee[i] for i in set(a+rec['blockers'])],d)
    assert not z.red(z.elim(h),cut.add(ee[j] for j in a))
    for i,j in zip(a,rec['blockers']):
        assert not z.sym(ee[i],ee[j],m) and len(z.basis(h+[ee[i],ee[j]]))==len(h)+2

def verify_groups(m,h,groups,j,d):
    assert len(groups)==1<<j
    p=z.elim(h)
    seen=set()
    for group in groups:
        assert len(group)==(1<<j)+1
        new=set()
        for x,y in itertools.combinations(map(z.pack,group),2):
            e=x^y
            assert 0<z.wt(e,m)<d and logical(m,h,e)
            v=z.red(p,e)
            assert v and v not in seen
            new.add(v)
        seen.update(new)

def halves(m,h,ee):
    k,rows=add.quotient(h,ee)
    random.Random(20261228).shuffle(rows)
    result=[add.half([y for idx,y in rows[i::2]],k) for i in range(2)]
    return dict(seed=20261228,rank=k,distinct=len(rows),halves=result)

def parity(ctx,m,h,d,cert):
    q=proof(cert)
    stem=cert.with_suffix('')
    words=readwords(stem.with_suffix('.bin') if q['own_words'] else
                    stem.with_name(stem.name.removesuffix('_comm')+'.bin'),m)
    verify_words(m,h,words,d)
    k,coords,op=add.coefficients(m,h,words)
    assert k==q['k'] and len(coords)==q['L'] and q['proof']
    stream=struct.pack('<ii',k,len(words)+1)+b''.join(x.to_bytes((k+7)//8,'little') for x in coords+[0])+op
    assert frozen(stem.with_suffix('.coords'))==stream
    assert len(frozen(stem.with_suffix('.labels')))==8*(len(words)+1)
    exe=A/'labelcheck.exe'
    frozen(exe)
    result=subprocess.run([str(exe),str(stem)],cwd=ROOT,check=True,capture_output=True,
                          text=True,timeout=max(.1,ctx.remaining()),creationflags=subprocess.BELOW_NORMAL_PRIORITY_CLASS)
    assert 'verified' in result.stdout and str(len(words))+' labels' in result.stdout
    return result.stdout.strip()

def replay(ctx,p,g,tag):
    row,q,m,h=binding(p,tag,g,ctx)
    kind=row['method']
    d=int(row['d'])
    cert=A/row['certificate']
    info=dict(method=kind,proof='MAP2-ONECHECK/'+row['certificate'],matrix=tag,
              checks_added=int(row['j']),active=m,original_target=q['target'])
    if kind=='bounded':
        return answer(UNKNOWN,'Earlier bounded search left this extension open',matrix=tag,
                      prior_tries=int(row['trials']),proof='MAP2-ONECHECK/'+row['details'])
    assert row['verdict']==ABSENT
    saved=proof(cert)
    how='replayed'
    if kind=='odd':
        ee=readwords(A/q.get('odd_file',q['prefix']),m)
        verify_odd(m,h,ee,q['odd'],d)
    elif kind=='groups':
        verify_groups(m,h,saved,int(row['j']),d)
    elif kind=='halves' and ctx.deep:
        ee=readwords(A/q['prefix'],m)
        verify_words(m,h,ee,d)
        result=halves(m,h,ee)
        assert result==saved and all(s['proof'] for s in result['halves'])
    elif kind=='comm' and ctx.deep:
        info['labels']=parity(ctx,m,h,d,cert)
    else:
        assert kind in ('halves','comm','lift','axes','cubic')
        assert (len(saved['halves'])==2 and all(v['proof'] for v in saved['halves'])) if kind=='halves' else saved['proof']
        how='matrix and certificate bound to MAP2-ONECHECK, prior proof used'
    return answer(ABSENT,row['reason'],verification=how,**info)
