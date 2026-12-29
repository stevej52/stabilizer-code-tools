from axes import *
import numpy as np
def lower(k):
    ax=Axis(k)
    M=ax.R[:ax.a]+[x&low(255) for x in ax.R[2*ax.a:]]
    assert len(basis(M))==len(M)
    def rows(A):
        return np.frombuffer(b''.join(v.to_bytes(32,'little') for v in span(A)),dtype='uint64').reshape(-1,4)
    v=rows(M[:16])
    g=rows(M[16:])
    best=255
    for i in range(0,len(g),8):
        w=np.bitwise_count(v[None,:,:]^g[i:i+8,None,:]).sum(axis=2,dtype='uint16')
        if not i:w[0,0]=255
        best=min(best,int(w.min()))
    return best
if __name__=='__main__':
    print([(k,lower(k)) for k in ['GAL213','GAL212']])
