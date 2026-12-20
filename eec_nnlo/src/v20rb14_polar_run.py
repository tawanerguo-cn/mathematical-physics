"""Bounded single-core checkpoints for the mixed spectator family."""
from v20rb14_polar import *
from v20rb9_run import run

def compile83(T):
    i,e,records=T[0]
    D=defaultdict(lambda:[Q(0)]*5)
    for c,n,m,p,d in records:D[n,m][c]+=Q(p,d)
    assert all(2*v[1]==-3*v[0] and 2*v[2]==v[0] and not(v[3] or v[4])for v in D.values())
    return compile9([(i,e,[r for r in records if r[0]==0])])

def transfer83(*args):
    out=transfer9(*args)
    for c,f in [('FFA',Q(-3,2)),('FAA',Q(1,2))]:
        for z,v in out[83,'FFF'].items():out[83,c][z]=f*v
    return out

def project(ids,compiler=compile9,transfer=transfer9):
    n,m=(176,220) if ids==(497,) else (205,258)
    return run(data_extra(ids),compiler,transfer,'_'.join(map(str,ids)),
               configs=((14,'.018',n),(20,'.012',m)),checks=((n,'1e-11'),(m,'1e-16')),prefix='v20rb14')

if __name__=='__main__':
    import sys
    ids=tuple(map(int,sys.argv[1:]))or(497,)
    if ids==(83,):project(ids,compile83,transfer83)
    else:project(ids)
