"""Restore both assignments of the unobserved pair on the half sphere.
The integrated Bqq and Bgg are already invariant under their exchange.
The two distinct Gcross assignments must be summed before folding.
"""
from v20ninesing import guard,path,read,record,SIDES
if __name__=='__main__':guard()
from v20sing_fseries import nodes,angular
from scipy.special import spence
from singlet_born import Gs
import numpy as np
import sys

def soft(z,a,w,t,k):
    H=(1-a)*(1+a);P=a*a
    D=np.sqrt(1-z+z*P);u=(1-w)+D*w;v=D*(1-w)+w
    U=H*D*w/u;V=H*D*(1-w)/v
    S=z*H*H*w*(1-w)/(u*v)
    c=np.sqrt(1-z)/D;s=np.sqrt(z)*a/D
    h=1/((1+t*t)*(1+k*k))
    m=(c*t-s)**2;n=(c+s*t)**2
    ac=U*h*(t*t+k*k);ad=U*h*(1+(t*k)**2)
    bc=V*h*(m+k*k*n);bd=V*h*(n+k*k*m)
    L=np.log(P)
    def f(A,Z):
        y=np.log(A)
        return y*y-np.log(Z)**2-2*spence(Z)-2*y*L
    common=f(S,z*P/(D*D))-L*L
    i=f(ac,ac/U);j=f(ad,ad/U);l=f(bc,bc/V);r=f(bd,bd/V)
    same=Gs(S,ac,ad,bc,bd,P)*(i+r-j-l)/16
    cross=Gs(ac,S,ad,bc,P,bd)*(common-j-l)/8
    other=Gs(ad,S,ac,bd,P,bc)*(common-i-r)/8
    return np.column_stack((same,cross,other))

def folded(row):
    if row.get('folded'):return row
    z=row['z'];s=[]
    for a,w,u,v,W in nodes(row['n'],row['kind'],row['shape']):
        d=np.sqrt(1-z+z*a*a)
        factor=(1-w+d*w)*(d*(1-w)+w)
        base=W*a*((1-a)*(1+a))**5*(w*(1-w))**2/factor**3*(8/np.pi)
        tab=[]
        for t,k,j in angular(a,z,u,v):
            wt=base*(1-k*k)*j/((1+t*t)*(1+k*k)**2)
            tab.append(np.sum(wt[:,None]*soft(z,a,w,t,k),axis=0))
        s.append(tab)
    S=np.sum(s,axis=0)
    first=S[:,:2];direct=np.array(row['sectors'])[:,2:4]
    residual=float(np.max(np.abs(direct-first)))
    assert residual<2e-8,residual
    f,g,r=map(float,np.sum(S,axis=0))
    row.update(folded=True,unfolded_cross=[g,r],GP_first_crosscheck=residual,
        GP_same=f,GP_cross=.5*(g+r),GP=f+.5*(g+r),GP_sectors=S.tolist(),
        columns=['Bqq','Bgg','GP_same','GP_cross_first_assignment','phase'])
    return row

if __name__=='__main__':
    for z in (sys.argv[1:] or ['0.5',*SIDES]):
        for j in range(4):
            p=path(z,'spin',j)
            if p.exists():
                a=folded(read(p))
                record(p,a)
                print(z,j,a['GP'],a['GP_first_crosscheck'],flush=True)
