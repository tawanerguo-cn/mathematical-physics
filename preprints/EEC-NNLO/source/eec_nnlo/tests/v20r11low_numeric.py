"""Independent real-b Euler, angular and azimuth checks, with no Laurent fits."""
from v20r11low import *
from v20r11low_angular import angular,proj
from v20r11low_bub import az
from v20jpent_check import transformed,evalr,angular_reference
from v20jreik_test import direct_loop,reduced_loop,bubble
from scipy.special import gamma as gam,roots_jacobi
import numpy as np
from math import prod
def test_loop():
    items={(N,A,nu,eta)for N in chains if 3 in N and max(N)>7
           for c,r,(m,k,W,Z,A,nu,eta),q in rows(N)}
    err=[]
    for N,A,nu,eta in sorted(items):
        L=1+nu[0]-A;m=1+nu[1]if len(nu)==3 else 0
        n=1+nu[-1]-A;U=1+eta[0]if 11 in N else 0
        for X,B in (([.31,.42,.27],.23),([.51,.22,.27],.47)):
            B+=max(0,-L,-n,U-L-m)
            X=np.array(X)
            val=reduced_loop(N,A,nu,eta,X,B)
            ref=direct_loop(N,A,nu,eta,X,B)
            err.append((abs(val-ref)/(1+abs(ref)),N,A,nu,eta,B))
    print('loop',len(err),max(err),flush=True)
    assert max(err)[0]<1e-8
def test_angular():
    X=np.array([.31,.42,.27]);B=.127
    err=[]
    for j in range(3):
        # Test extremal powers reached after inserting the unit detector factor.
        table={(m[0]-A,*m[1:])for N in chains if 3 in N
               for c,D in projected(N,2-j)for m,k,W,Z,A,nu,eta in D}
        vec=transformed(j,X,B)
        base=prod(gam(1+B*(1+a))for a in proj(j))/gam(1+B)
        for ns in sorted(table):
            if sum(ns)==-2:ref=bubble(j,ns,X,B)
            elif min(ns)<-1 or max(ns)>2:ref=angular_reference(j,0,ns,X,B)
            else:continue
            T,_=angular(j,0,ns)
            val=base*sum(evalr(z,B)*vec[i]*prod(u**p for u,p in zip((*X,*(1-X)),pw))for (pw,i),z in T.items())
            err.append((abs(val-ref)/(1+abs(ref)),j,ns))
    print('angular',len(err),max(err),flush=True)
    assert max(err)[0]<1e-8
def test_azimuth():
    u=.43;w=.12;B=.17
    v,P=roots_jacobi(128,B-.5,B-.5)
    P/=P.sum()
    z=u+w-2*u*w+2*np.sqrt(u*(1-u)*w*(1-w))*v
    err=[]
    for a,c in ((0,0),(-3,0)):
        def J(f,q):return P@(z**(a*B+f)*(1-z)**(c*B+q))
        V=(J(0,0),(u-w)*J(-1,0),(1-u-w)*J(0,-1))
        for f in range(-3,5):
            for q in range(-2,5):
                ref=J(f,q)
                val=sum(evalr(t,B)*u**i*w**l*(u-w)**m*(1-u-w)**n*V[k]
                        for (i,l,m,n,k),t in az(a,c,f,q).items())
                err.append((abs(val-ref)/(1+abs(ref)),a,c,f,q))
    print('azimuth',len(err),max(err),flush=True)
    assert max(err)[0]<1e-10
if __name__=='__main__':
    test_azimuth()
    test_loop()
    test_angular()
