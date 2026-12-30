"""High precision fallback via remapping four-vectors, not cancelling invariants."""
import numpy as np,ctypes as ct
from mpmath import mp
from itertools import permutations
def density(p,tag):
    def s(u,v):return 2*(u[3]*v[3]-sum(u[i]*v[i]for i in range(3)))
    q=[]
    for row in p:
        v=mp.matrix([mp.mpf(str(t))for t in row])
        scale=v[3]/mp.norm(v[:3])
        for i in range(3):v[i]*=scale
        q.append(v)
    def step(q,trip,power):
        i,j,k=trip;a,b,c=q[i],q[j],q[k]
        A,B,C=s(a,b),s(b,c),s(a,c);S=A+B+C
        if min(A,B,C)<=0:raise ArithmeticError('degenerate mapped edge')
        u,v,w=A/S,B/S,C/S
        if tag==0:
            b0=v/(u+v);r=mp.sqrt(1+4*b0*(1-b0)*u*v/w)
            a0=(1+r+v*(1+r-2*b0)/(u+w))/2
            c0=(1-r+u*(1-r-2*b0)/(v+w))/2
            I=a0*a+b0*b+c0*c
        else:I=a+b-c*A/(B+C)
        q[i]=I;q[k]=a+b+c-I
        return (u+v)**(mp.mpf(1)/power-1)/(mp.pi*power*mp.sqrt(A*B))
    total=0
    for g,h,k in permutations([2,3,4]):
        for last in [(0,k,1),(0,k,g),(1,k,g),(g,k,h),(0,k,h),(1,k,h)]:
            p1=q.copy()
            c=step(p1,last,3 if tag==0 else 4)
            for mid in [(0,h,1),(0,h,g),(1,h,g)]:
                p2=p1.copy()
                b=step(p2,mid,3 if tag==0 else 2)
                total+=c*b*step(p2,(0,g,1),2)
    return float(total/108)
def correct(point,y,lib,tag):
    q=np.zeros((4,5,4),np.longdouble);w=np.zeros((4,2),np.longdouble)
    n=lib.replay_legs(*[ct.c_void_p(z.ctypes.data) for z in [point,q,w]])
    with mp.workdps(65):d=np.array([density(p,tag) for p in q[:n]])
    y[2:9]=[1/d[0],w[0,0]/d[0],d[0],w[0,1]/d[0],w[:n,0].sum()/d.sum(),n,n/d.sum()]
    assert np.isfinite(y).all()
    return y
