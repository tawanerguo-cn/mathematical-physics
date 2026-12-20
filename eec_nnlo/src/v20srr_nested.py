"""Sequential conditional shape moments with two boosted axes.

All offsets are deterministic dyadic rationals. The radial log sum is replaced
in the floating point evaluator by a controllable endpoint-focused rule.
"""
from v20srr import *
from math import isqrt,prod
def nodes(N,block=16384,shift=0):
    if not isinstance(N,int)or N<1:raise ValueError
    base=(4*N,4*N,2*N,N,5*N,N)
    size=prod(base)
    # N intervals per angle and per chosen anchor. Component j can only
    # depend on its own index and its prefix, not on any inner coordinate.
    den=1<<41
    alpha=[isqrt(t*den**2)%den for t in (2,3,5,7)]
    for start in range(0,size,block):
        ix=np.arange(start,min(start+block,size),dtype=np.int64)
        q=ix.copy();out=np.empty((len(ix),6))
        for j in range(5,-1,-1):
            i=q%base[j]
            if j>=2:
                a=np.uint64(alpha[j-2])
                # uint64 wrap preserves all 41 used bits.
                val=((np.asarray(q+1+shift,dtype=np.uint64)*a)&np.uint64(den-1)).astype(np.float64)
                u=(val+.5)/den
                out[:,j]=(i+u)/base[j]
            else:
                out[:,j]=(i//2+.5+((i%2)-.5)/np.sqrt(3))/(2*N)
            q//=base[j]
        yield out
def evaluate(z,N=3,n=24,shift=0,block=16384):
    t=time.time();limit=256*np.sqrt(N)
    size=0;raw=np.zeros(4);sums=np.zeros(4);extreme=0;rescued=0;peak=0.
    for v in nodes(N,block,shift):
        a=batch(z,v,n)
        w=4*v[:,0]*v[:,1]
        raw+=a[:,:4].sum(0)
        q=a[:,:4]/w[:,None]
        extreme+=int((abs(q[:,:3])>limit).sum())
        rescued+=int(a[:,4].sum())
        peak=max(peak,float(np.max(abs(q[:,:3]))))
        sums+=(np.clip(q,-limit,limit)*w[:,None]).sum(0)
        size+=len(v)
    assert size==160*N**6
    return dict(z=str(z),order=N,count=size,n=n,shift=shift,finite=component(sums/size),
                unclipped=component(raw/size),peak=peak,clipped=extreme,rescued=rescued,
                phase=sums[3]/size,phase_exact=float(hyp2f1(3,3,8,float(z))/322560),seconds=time.time()-t)
if __name__=='__main__':
    rows=[]
    for z in ('0.5','0.37'):
        for N in (1,2,3,4):
            report=evaluate(z,N)
            print(z,N,report['finite'],report['clipped'],report['seconds'],flush=True)
            rows.append(report)
            (ROOT/'results/v20srr_nested.json').write_text(json.dumps(rows,indent=2)+'\n',encoding='utf-8')
