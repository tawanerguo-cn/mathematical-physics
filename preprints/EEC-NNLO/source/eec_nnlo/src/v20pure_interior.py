"""One independent all-difference contribution, with a trigonometric endpoint map."""
from v20pure_comp import *
def difference(z,i,n,m,h,scale=-1,power=2,split=-1,tiny=1e-22,fast=True,rot=.5):
    a=ang(m,rot)
    rr=[rad(n,g,scale,power,tiny).copy() for g in (2,1,2,1)]
    for v in rr:v[:,1]=0
    if 6<=i<10:
        rr[2]=ordinary(n,2);rr[2][:,0]=1-rr[2][:,0]
        i+=6
    p=splitp(h,i>=6,split)
    v=block(z,i,rr,a,p,fast)
    assert not np.any(v[:-1])
    return v[-1]
if __name__=='__main__':
    import sys
    for a in sys.argv[1:]:
        z,i,n,m,h=map(float,a.split(','))
        i,n,m,h=map(int,[i,n,m,h]);t=time.perf_counter()
        v=difference(z,i,n,m,h)
        out=dict(z=z,chart=i,n=n,m=m,h=h,interior=v,seconds=time.perf_counter()-t)
        print(out,flush=True)
        export(out,f'v20pure_det_{z}_{i}_{n}_{m}_{h}')
