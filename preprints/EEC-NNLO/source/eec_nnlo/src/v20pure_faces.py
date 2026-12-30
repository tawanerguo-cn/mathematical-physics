"""Endpoint-only evaluation of PP and PG poles. Interior grid weights
start at nu^4, so one Mellin abscissa must be on an end face."""
from v20pure_grid import *
def reduced_angles(i,k,n,lattice=False):
    if i<6:
        from itertools import permutations
        q=list(permutations(range(3)))[i]
        # r,w=0 leaves one relative azimuth of the triple splitting.
        # l,d=0 leaves one relative azimuth of the two non-collinear gluons.
        pair=[(1,2),(0,1),q[1:],q[:2]][k]
    else:
        h=(i-6)//2
        pair=[(1,2) if h==2 else (0,2),(1,2) if h==1 else (0,1),(1,2),(0,1+i%2)][k]
    if lattice and 0 not in pair:
        a=np.pi*np.arange(2*n)/n;n=2*n
    else:a=np.pi*(np.arange(n)+.5)/n
    zero=np.zeros(n)
    p,q=(a,zero) if 1 in pair else (zero,a)
    return np.ascontiguousarray(np.column_stack([np.cos(p),np.sin(p),np.cos(q),np.sin(q),np.full(n,1/n)]))
def projections(z,i,n,m,h,scale=1.,power=2.,tiny=1.e-24,fast=True,edge=2,reduced=False,anchor=True,smooth=False,lattice=False):
    root=6<=i<10
    rr=[rad(n,g,scale,power,tiny) for g in (2,1,2,1)]
    angles=ang(m)
    if root:
        rr[2]=ordinary(n,edge);rr[2][:,0]=1-rr[2][:,0]
    pgrid=splitp(h,i>=6,0 if smooth else edge if root else 1)
    vals=[]
    for k in [0,2,1,3]:
        if root and k==2:continue
        a=reduced_angles(i,k,m,lattice) if reduced else angles
        e=rr[k][:1].copy()
        if anchor:e[:,2:]=0.
        vals.append(block(z,i+6 if root else i,[e if j==k else r for j,r in enumerate(rr)],a,pgrid,fast))
        if anchor:
            rr[k]=rr[k].copy()
            rr[k][0,1]=0
        else:rr[k]=rr[k][1:]
    return np.array(vals)
def poles(z,n,m,h,rows=range(12),**settings):
    t=time.perf_counter()
    data={};out={}
    for i in rows:
        r=projections(z,i,n,m,h,**settings)
        data[str(i)]=r.tolist()
        key='PP'if i<6 else'PGa'if i<10 else'PGb'
        if key not in out:out[key]=np.zeros(4)
        out[key]+=r.sum(axis=0)[:4]
    return dict(z=z,orders=[n,m,h],settings=settings,parts={k:v.tolist()for k,v in out.items()},
                faces=data,seconds=time.perf_counter()-t)
if __name__=='__main__':
    import sys
    for s in sys.argv[1:]:
        sm=s.startswith('s')
        n,m,h=map(int,s.lstrip('s').split(','))
        d=poles(.5,n,m,h,reduced=True,smooth=sm,scale=0 if sm else 1)
        print(s,d['seconds'],d['parts'],flush=True)
        (ROOT/f'results/v20pure_anchors_{s.replace(",","_")}.json').write_text(json.dumps(d,allow_nan=False,indent=1)+'\n',encoding='utf8')
