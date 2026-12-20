"""Independent recoil-sphere checks of the FAf PG scalar masters."""
from v20napg_sum import raw,ROOT
from v20napg import *
import numpy as np
import json
def symbolic():
    p,den=projected(True)
    ca=angular_blocks()
    for u in [(2,3,5,7,11,13,17),(6,1,7,23,5,19,29)]:
        t=tuple(Q(k,31)for k in u)
        f=p(*t)/prod(g(*t)**i for g,i in den)
        assert f==sum(g(*t)/d(*t)/h for (g,d),h in zip(ca,(1,(a-x)(*t),(c-x)(*t),(c-x)(*t)**2)))
    # At y=B the pole is physically absent on the azimuthal circle.
    rr=reduced()
    P0=B*a-r*m*W;P1=P0+(W+B)*B
    h=add(rr[0,0,1],*[ (rr[j,0,1][0]*B,rr[j,0,1][1]*v)for j,v in [(1,P0),(2,P1)]])
    assert not h[0]
def quadrature(t,n=72):
    p,den=projected(True)
    g=list(T.gens())[:2]+[one*Q(k,100)for k in t]
    poly=p.compose(*g)
    def func(P,x,y):
        return sum((np.longdouble(str(h.numerator))/np.longdouble(str(h.denominator))) *x**int(m0[0])*y**int(m0[1]) for m0,h in P.terms())
    A,B,m,W,r=[np.longdouble(k)/100 for k in t]
    Z=m*W/(A*B)
    q,w=np.polynomial.legendre.leggauss(n)
    u=((q+1)/2).astype(np.longdouble)[:,None]
    phi=np.pi*(np.arange(n,dtype=np.longdouble)+.5)/n
    x=r*A*(Z+(1-2*Z)*u+2*np.sqrt(Z*(1-Z)*u*(1-u))*np.cos(phi))
    y=B*(1-r*u)
    o=func(poly,x,y)/prod(func(g0.compose(*g),x,y)**i for g0,i in den)
    d=raw([[A,B,m,W,1-r,r]],np.zeros((3,11)))[0,0]
    h=float(np.sum(o*w[:,None])/(2*n))
    return dict(A_B_m_W_r=t,quadrature=h,closed=float(d),scaled=abs(float(d)-h)/(1+abs(h)))
if __name__=='__main__':
    symbolic()
    records=[quadrature(t)for t in ((32,31,19,18,28),(18,42,28,12,54),(27,41,22,10,65),(45,29,20,6,42))]
    print(records)
    (ROOT/'results/v20napg_check.json').write_text(json.dumps(records,indent=1)+'\n',encoding='utf8')
    assert max(q['scaled']for q in records)<1e-8

