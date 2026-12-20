"""Coefficient of the first eta log(1/eta) correction from the four small caps.
Independent checks in the unexpanded DAK coordinates, including tilted spectator.
"""
import numpy as np,json
from v8b_az import ROOT
from math import sqrt,cos,sin
from numpy.polynomial.legendre import leggauss

def setup(lz=.31,phi=1.3):
    I=np.array([0.,0.,1.]);K=-I
    G=np.array([1.,0.,0.])
    m=np.array([.8,0.,.6]);n=np.array([.8,0.,-.6])
    L=np.array([sqrt(1-lz**2)*cos(phi),sqrt(1-lz**2)*sin(phi),lz])
    # E_G=4/3, E_L=3/10, sqrt(S)=1/3 before common rescaling
    return dict(I=I,K=K,G=G,m=m,n=n,L=L)
def x(A,B):
    return np.sum((A-B)**2,axis=-1)/4
def B(d,j):
    def e(a,b):
        u,v=d[a],d[b]
        return x(u,v)/(x(j,u)*x(j,v))
    return e('m','n')-e('I','K')-e('m','L')-e('n','L')+e('I','L')+e('K','L')
def J1(h):return 1-6*h+6*h*h
def theory(d):
    I,K,G,m,n,L=(d[k] for k in ('I','K','G','m','n','L'))
    v=2*np.log(x(m,n)*x(I,L)*x(K,L)/(x(I,K)*x(m,L)*x(n,L)))
    H=x(I,L)
    a=x(m,n)/(x(m,L)*x(n,L))-x(I,K)/(x(I,L)*x(K,L))
    b=0.
    for r,s in [(I,1),(K,1),(m,-1),(n,-1)]:
        a+=s/x(r,L)
        b-=s*(I@r-(I@L)*(r@L))/(2*x(r,L))
    return v,np.array([0.,0.,J1(x(I,G))*B(d,G)/8,(J1(H)*a+(12*H-6)*b)/1.8])
def hmap(t,X):
    u=t*X;v=(1-t)*X;b=1-t
    rho=np.sqrt(1+4*t*b*u*v/(1-X))
    a=.5*(1+rho+v*(1+rho-2*b)/(1-v))
    c=.5*(1-rho+u*(1-rho-2*b)/(1-u))
    return a*t+c*(1-t)
def jac(h,X):
    t=h.copy()
    for _ in range(6):
        der=hmap(t+1.e-16j,X).imag/1.e-16
        t=t+(h-hmap(t,X))/der
    return 1/(hmap(t+1.e-16j,X).imag/1.e-16)
def rings(d,y,X):
    z,w=leggauss(10);p=np.arange(80)*2*np.pi/80
    def circle(axis,t):
        e=np.cross(axis,[.83,.7,.17]);e=e/np.linalg.norm(e);f=np.cross(axis,e)
        vec=np.cos(p)[:,None]*e+np.sin(p)[:,None]*f
        return (1-2*t)*axis+2*np.sqrt(t*(1-t))*vec
    ans=[]
    for key,c in [('I',1),('K',1),('G',8),('L',1.8)]:
        r=y*(1.5+z/2)[:,None,None]/c
        if key in ['I','K']:
            j=circle(d[key],hmap(r,X))
            val=B(d,j)
        else:
            j=circle(d[key],r)
            val=B(d,j)*jac(x(d['I'],j),X)
        ans.append(w@val.mean(axis=1)/(2*c))
    return np.array(ans)
def test():
    result=[]
    for lz,phi in [(0.,np.pi/2),(.31,1.3),(-.51,2.1)]:
        d=setup(lz,phi)
        v,k=theory(d)
        from scipy.integrate import quad
        from v8b_az import soft_arc
        rays=[0j,None,.5,2.,sqrt((1-lz)/(1+lz))*np.exp(1j*phi)]
        check=quad(lambda h:soft_arc(h,rays,0,2*np.pi)/(2*np.pi),0,1,points=[.2,.8,(1-lz)/2])[0]
        assert abs(v-check)<1.e-10
        estimates=[]
        for y in [1.e-3,1.e-4,1.e-5,1.e-6,1.e-7]:
            f=lambda h:(rings(d,y,h)-rings(d,y,-h))/(2*h)
            a=(4*f(.001)-f(.002))/3
            estimates.append(dict(y=y,K=a.tolist(),difference=(a-k).tolist()))
        assert np.max(abs(a-k))<5.e-4
        print('lz',lz,'mean',v,'K',k,'direct',a,'err',np.max(abs(a-k)))
        result.append(dict(lz=lz,phi=phi,angular_average=v,by_arcs=check,coefficients=k.tolist(),tests=estimates))
    (ROOT/'results/v8b_caps.json').write_text(json.dumps(result,indent=1)+'\n')
if __name__=='__main__':test()
