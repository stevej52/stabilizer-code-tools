"""Add the symplectic pairing as a necessary equation on a quadratic detector."""
from larger import *
def coefficients(n,h,E):
    b=v.span(h);basis={};G=[];coords=[]
    for e in E:
        x=reduce(e,b);y=0
        while x:
            j=x.bit_length()-1
            if j not in basis:
                basis[j]=(x,1<<len(G));G.append(x)
            x0,y0=basis[j];y^=y0;x^=x0
        coords.append(y)
    k=len(G)
    assert k==2*(n-len(h)) and len(set(coords))==len(coords) and all(coords)
    gram=[v.vec(j for j,y in enumerate(G) if v.dot(swap(n,x),y)) for x in G]
    table=[x^(1<<(i+k)) for i,x in enumerate(gram)]
    for i in range(k):
        ix=next(j for j in range(i,k) if table[j]>>i&1)
        table[i],table[ix]=table[ix],table[i]
        for j in range(k):
            if i!=j and (table[j]>>i&1):table[j]^=table[i]
    inverse=[x>>k for x in table]
    assert all(fold(xor,(gram[j] for j in v.bits(x)))==1<<i and not (x>>i&1) for i,x in enumerate(inverse))
    return k,coords,bytes(x>>j&1 for i,x in enumerate(inverse) for j in range(i+1))
def comm(name,extra=0):
    r=load('proofs/'+name+'.json')
    n=r['active'];h=list(map(v.pack,r['active_checks']))
    f=folder/(name+'_comm')
    if not extra:
        E=readbits(folder/(name+'.bin'),n)
    else:
        raw=prepare(r,extra)
        _,rows=quotient(h,raw)
        E=[raw[i] for i,_ in rows]
        with f.with_suffix('.bin').open('wb') as stream:
            for x in E:stream.write(x.to_bytes((2*n+7)//8,'little'))
    k,c,op=coefficients(n,h,E)
    source=f.with_suffix('.coords')
    with source.open('wb') as w:
        w.write(struct.pack('<ii',k,len(E)+1))
        for x in c+[0]:w.write(x.to_bytes((k+7)//8,'little'))
        w.write(op)
    print(name,k,len(c),'commutation',flush=True)
    res=subprocess.check_output([str(root/'comm.exe'),str(source),str(f.with_suffix('.labels'))],text=True,creationflags=subprocess.BELOW_NORMAL_PRIORITY_CLASS).split()
    print(name,res,flush=True)
    save(f.with_suffix('.json'),dict(k=k,L=len(c),rank=int(res[3]),proof=bool(int(res[5])),seconds=float(res[-1]),own_words=bool(extra)))
if __name__=='__main__':
    for nm in sys.argv[1:]:
        comm(nm.split(':')[0],int(nm.split(':')[1]) if ':' in nm else 0)
