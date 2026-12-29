from six import *
from quartic import F,trace
from functools import lru_cache
def field(z):return sum(1<<F[-i%255] for i in bits(z))|par(z)
def spaces():
    R=[sum(1<<i for i in range(256) if j&i==j) for j in range(256) if j.bit_count()<=3]
    T={j:[trace(j,k*85 if j==85 else k) for k in range(2 if j==85 else 8)] for j in (27,29,43,85)}
    return R,T
def probe(k):
    ax=Axis(k);a,b=ax.a,ax.b;n=255
    M,Y=spaces()
    print(k,'dims',len(M))
    def profile(U):
        V=list(map(field,U))
        print(len(V),len(basis(M+V)),[len(basis(M+V+t)) for t in Y.values()],len(basis(M+V+Y[27]+Y[85])),len(basis(M+V+sum(Y.values(),[]))))
    profile(ax.kernel)
    profile([u for j,u in ax.mv.items() if j<n])
    W=[v for v,t in ax.wfree];G=[t for v,t in ax.wfree]
    profile(ax.kernel+[t for t in G])
    w2=[v for v in span(W) if Wrank(v,b)==2]
    w4=[v for v in span(W) if Wrank(v,b)==4]
    print(len(w2),len(w4))
    for ws in [w2,w4]:
        B=[liftkey(ax,0,0,v) for v in basis(ws)]
        profile(ax.kernel+B)
        print(collections.Counter((field(x).bit_count()%4,not red(elim(M+Y[27]+Y[85]),field(x))) for x in [liftkey(ax,0,0,v) for v in ws]))
    if k.endswith('212'):return
    y0=next(y for y in range(1,1<<b) if all(not lin(ax.Vres[i*b:],y) for i in range(a)))
    print('y0',y0)
    J=lambda y:sum(par(r&y)<<i for i,r in enumerate(ax.J))
    X=ax.X;S=elim(W)
    A=[]
    for x,y in zip(X,ax.Y):
        new=y^y0
        u=lin(ax.W,red(ax.mv,outer(x,y0,b)<<n))
        r=red(S,u^wedge(y,J(y),b)^wedge(new,J(new),b))
        A.append(r)
    print('classes',len(set(A)),A.count(0))
    print('pairs',sum(v==w for v,w in combinations(A,2)))
    # residual V nonzero at M=0. W must be in span of wedges with y0,Jy0
    Y0=[wedge(y,1<<i,b) for y in (y0,J(y0)) for i in range(b)]
    U=elim(W+Y0)
    resid=[red(U,lin(ax.W,red(ax.mv,outer(1<<i,y0,b)<<n))) for i in range(a)]
    print('V=1',len(basis(resid)),len(Y0),len(basis(Y0)),len(U))
if __name__=='__main__':
    for k in sys.argv[1:]:probe(k)
