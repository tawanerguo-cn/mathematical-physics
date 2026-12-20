"""Exact azimuth and exact radial reduction of the fourth soft sector (part 4)."""
import os,sys
os.environ['OPENBLAS_NUM_THREADS']='1'
if __name__=='__main__':
    import v20rfseven_guard as guard
    guard.install(890)
from functools import lru_cache
from mpmath import mp
import numpy as np
from v20ninepair_faces import block,quadrature,angular_data
from v20cmangfff_grid import stage

@lru_cache(None)
def constants(z):
    with mp.workdps(35):
        z=mp.mpf(str(z))
        e=1-z;t=mp.sqrt(z)/(1+mp.sqrt(e));eta=(1+t)/2
        S=(t/eta)**2
        L=-mp.log1p(-S)
        l=mp.log(4*e/z*eta**2*t**2)
        def value(u,kind):
            s=-mp.expm1(-u)
            d=l+mp.log(s/S)
            f=2*mp.log1p(-s*s)-mp.log1p(3*s)
            return (d+f)/(1+s) if kind==0 else d+f/s
        return tuple(float(mp.quad(lambda u:value(u,j), [0,L/2,L])/8) for j in range(2))

def avg(z,r,ya=.61):
    t=np.sqrt(z)/(1+np.sqrt(1-z));eta=(1+t)/2
    S=(t/eta)**2
    y=ya*np.ones_like(r)
    s=S*ya**2
    l,o=angular_data(z,4,r*0,r*0,r,r*0,'corner')
    d,h=angular_data(z,4,r*0,y,r,r*0+np.pi/2,'soft')
    B=o(0,0)[...,0]
    mid=h(0)[...,0]
    A=((1+s)/(1-s)*mid-B/(1-s))*(1-s*s)/s
    np.testing.assert_allclose(d,l+2*np.log(ya)+2*np.log1p(s)-np.log1p(3*s),rtol=2.e-12,atol=2.e-12)
    I,J=constants(z)
    return I*A+J*B

def ex4(z,n,power=1.8):
    t,w=quadrature(n)
    r=t**power
    w=w*power*t**(power-1)*np.pi/2*np.sin(np.pi*r)
    r=np.sin(np.pi*r/2)**2
    f=avg(z,r,.67)
    g=avg(z,r,.32)
    a,b=w@f,w@g
    assert abs(a-b)<1.e-8*(1+abs(a)),(z,n,a,b)
    return float(a)

def numerical(z,n):
    m=n//2+4
    h=max(1,40000//(2*m*n))
    y=sum(block(z,4,n,m,(1.8,1.2,1.8),slice(i,min(n,i+h)),True)for i in range(0,n,h))
    return y[:,0]
def full(z,n):
    def compute():
        weight=6*z*(1-z)
        a=numerical(z,n)
        b=np.array([ex4(z,k)for k in (n,128,192)])
        d=(b[-1]-a[0])*weight
        out=dict(n=n,coefficients=constants(z),old=a.tolist(),new_soft=b.tolist(),weighted_shift=float(d),
                 check_r=abs(float((b[-1]-b[-2])*weight)),combined=float(b[-1]+sum(a[1:])))
        print('face correction',z,n,weight*a[0],weight*b,d,flush=True)
        return out
    return stage(z,f'ex4_{n}',compute)
if __name__=='__main__':
    for q in sys.argv[1:]:
        z,n=q.split(',')
        full(float(z),int(n))
