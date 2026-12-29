"""Emit the representative restricted checks for one parent and retained length."""
from verify_child import *
def show(t,n):
    source=inventory_cached()[t]
    path=D/source['matrix_file']
    assert digest(path)==source['sha256']
    data=J(D/'final_weights'/(t+'.json'))
    if str(n) not in data['reps'] or n==0:
        if n in data['absent']:raise SystemExit('Proved absent on this matrix')
        raise SystemExit('No nonempty representative recorded for this length')
    x=int(data['reps'][str(n)],16)
    N,g,h,p=receipt(t)
    assert all(not dot(r,x) for r in h)
    j,c=restrict(N,g,x);c=independent(c);check_rows(j,c)
    y=J(CACHE/(t+'.json'))[str(n)]
    assert (j,len(c),checksum(n,c))==(n,y['rank'],y['row_sha256'])
    for a in c:print(letters(n,a))
if __name__=='__main__':show(sys.argv[1],int(sys.argv[2]))
