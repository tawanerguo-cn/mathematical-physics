"""Mass-dependent RR-A density with no δ-function sampling.

u*D_u includes PP,PG,PS,GS. The SS pair goes in a separate integrable block.
"""
import numpy as np,time,json
from v20ab_grid import gauss,primary,ring
from v20ab_build import ROOT,bind
from v20ab_pp import integrate as PP
def ps(z,u,n,batch,mode=0,virtual=False):
    i,j,l=(n,n,n) if type(n)==int else n
    H=-np.log(u)*.5
    q,w=gauss(i); p,v=gauss(j)
    W=np.outer(w,v).ravel()
    q,p=[r.ravel() for r in np.meshgrid(q,p,indexing='ij')]
    eta=H*q
    E=np.sqrt(u)*np.cosh(eta)
    k=np.sqrt(u)*np.sinh(eta)
    S=-np.expm1(eta-H)*(-np.expm1(-eta-H))
    width=np.sqrt(u*z*(1-z))/E
    # Complete the square for (2E x R)^2=(x(1-2Ez)-S)^2+d^2 x^2.
    d=2*E*width
    f=1-2*E*z
    r=S/(f*f+d*d)
    x0=f*r
    dx=d*r
    lo=np.arcsinh((S/(1-E+k)-x0)/dx)
    hi=np.arcsinh((1-E+k-x0)/dx)
    t=lo+(hi-lo)*p
    x=x0+dx*np.sinh(t)
    h=(x-S)/(2*E*x)
    a=(1-2*h)*E/k
    st=np.sqrt((1-a)*(1+a))
    c=(1-E-x)/k
    K=np.stack([E,k*0,k*0,k],axis=1)
    qa=x[:,None]/2*np.stack([k*0+1,st,k*0,a],axis=1)
    qb=np.array([1,0,0,0])-K-qa
    points=np.stack([qa,qb,K/2,K/2],axis=1)
    weight=2*k*dx*np.cosh(t)*(hi-lo)*H*W/4
    if virtual:
        if virtual=='float':
            from abrr_virt import remainder
            values=[]
            for vec in [(1,1,0),(0,1,1),(1,2,1),(1,2,-1)]:
                X,Y,Z=np.array(vec)/np.linalg.norm(vec)
                q=points.copy()
                e=np.sqrt(u)
                q[:,2]=.5*np.stack([E+k*Z,k*0+e*X,k*0+e*Y,k+E*Z],axis=1)
                q[:,3]=K-q[:,2]
                values.append(remainder(q))
            a,b,d,f=values
            m=1.5*(d+f)-a-b
            T=np.zeros((len(q),3,3))
            T[:,0,0],T[:,1,1],T[:,2,2]=2*a-m,m,2*b-m
            T[:,0,2]=T[:,2,0]=1.5*(d-f)
            if not np.isfinite(T).all():raise ArithmeticError('nonfinite H matrix')
        else:
            from primary_fixed import pol4
            T=pol4(points,u,True)
        return float((u*weight/2)@ring(points[:,:1],K,u,T,z))
    t,w=gauss(l)
    if mode==1:t,w=t*t*(3-2*t),w*6*t*(1-t)
    T,_=primary(points,u,S,k,E,c,t,w,batch)
    Y=weight*ring(points[:,:1],K,u,T,z)
    return float(Y.sum())
def check():
    b=bind(False)
    for u in (.075,.01,.001,.0001,.00001):
        for n in (12,18,24,32):
            start=time.time()
            for m in (0,1):
                print(u,n,m,ps(.5,u,n,b,m),time.time()-start,flush=True)
if __name__=='__main__':check()
