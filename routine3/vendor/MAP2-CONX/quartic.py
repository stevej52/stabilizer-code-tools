from inputs import *
F=[1]
for i in range(254):
    F.append((F[-1]<<1)^(0x11d if F[-1]&128 else 0))
assert len(set(F))==255
def trace(e,t):
    d=2 if e==85 else 8
    def tr(r):
        a=reduce(xor,(F[r*(1<<j)%255] for j in range(d)))
        assert a<=1
        return a
    return sum(tr(e*i+t)<<x for i,x in enumerate(F))
def validation():
    x=old()['CB256_214']
    P=null(patterns(list(map(pack,x['S'])),256),256)
    Q=[sum(1<<F[i] for i in bits(u&low(255)))|(u>>255) for u in P]
    C=[sum(1<<i for i in range(256) if i&j==j) for j in range(256) if j.bit_count()<=3]
    T=[trace(27,j) for j in range(8)]+[trace(85,0),trace(85,85)]
    assert len(basis(Q+C+T))==len(Q)==len(basis(C+T))==103
    assert all(u.bit_count()%4==0 and all(not par(u&v) for v in Q) for u in C)
    return C
def leaders():
    for t in [-1,0,1,2]:
        for j in [-1,0,85,170]:
            if t==j==-1:continue
            yield (0 if t<0 else trace(27,t))^(0 if j<0 else trace(85,j))
def emit():
    validation()
    for i,q in enumerate(leaders()):
        for a in range(1,256):
            coords=[k for k in range(256) if not k&a&-a]
            g=sum((((q>>k)^(q>>(k^a)))&1)<<j for j,k in enumerate(coords))
            print(i,a,g&low(64),g>>64)
def run():
    args=['derivative.exe']
    out=subprocess.check_output(args,input=subprocess.check_output([__import__('sys').executable,'-B','quartic.py','emit']))
    rows=[list(map(int,l.split())) for l in out.decode().splitlines()]
    dump('quartic.json',rows)
    for i,q in enumerate(leaders()):
        a=[v for j,k,v in rows if j==i]
        assert len(a)==255
        print(i,q.bit_count()%4,collections.Counter(a),sum(a))
if __name__=='__main__':
    import sys
    if len(sys.argv)>1:emit()
    else:run()
