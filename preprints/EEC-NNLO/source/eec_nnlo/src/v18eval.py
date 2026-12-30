"""Numerical Laurent evaluation of the separated-detector contribution of bare RR."""
import argparse
import v18answer as rr
from mpmath import mp
from multiprocessing import Pool
def run(points,nc,nf):
    mp.dps=48
    for z in points:
        if z!='C_parameter' and not 0<mp.mpf(z)<1:raise ValueError('Require 0<z<1 or C_parameter')
    rr.T=rr.assemble();rr.table=rr.json.loads((rr.root/'results/v18two.json').read_text())
    rr.angles=points
    N=mp.mpf(nc);F=(N*N-1)/(2*N);f=mp.mpf(nf)/2
    W=dict(FFF=F**3,FFA=F**2*N,FAA=F*N**2,FFf=F**2*f,FAf=F*N*f)
    print('Bare RR, 44 separated shapes only. Born, b=-epsilon. Powers -6,...,0.')
    with Pool(4) as pool:
        prev={}
        for n,r,L in [(24,'.024',100),(32,'.016',142)]:
            vals=pool.map(rr.trial,[(n,r,L,j)for j in range(n//2+1)])
            for i,z in enumerate(points):
                results={c:[mp.fsum((1 if j in (0,n//2)else 2)*(v[i][c]*b**k).real for j,(b,v)in enumerate(vals))/n for k in range(6,-1,-1)]for c in W}
                results['weighted']=[mp.fsum(W[c]*results[c][k]for c in W)for k in range(7)]
                if n==32:
                    print(z)
                    for c,V in results.items():
                        dev=max(abs(x-y)/(1+abs(y)) for x,y in zip(V,prev[z][c]))
                        print(c,' '.join(mp.nstr(x,15) for x in V),'circle difference',mp.nstr(dev,4))
                prev[z]=results
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('angles',nargs='+')
    p.add_argument('--nc',type=int,default=3);p.add_argument('--nf',type=int,default=5)
    p.add_argument('--full',action='store_true')
    a=p.parse_args()
    if a.full:raise NotImplementedError('Full C(z) unavailable. This computes one subset of RR.')
    if a.nc<2 or a.nf<0:p.error('Invalid Nc or nf')
    run(a.angles,a.nc,a.nf)
