"""Independent physical and regulated tests of the polynomial projection."""
import numpy as np
from scipy.special import roots_legendre
from scipy.stats import qmc
import primary_sub as sub
import abrr_virt as av
from poly_v3 import *
import angle_flow as af

def grid(n,p=5):
    t,w=roots_legendre(n)
    a,b=((1+t)/2)**p,((1-t)/2)**p
    return a/(a+b),b/(a+b),w*2*p*a*b/((1-t*t)*(a+b)**2)
def mom(a,b):
    a,b=np.broadcast_arrays(a,b)
    r=1-b/a
    d=b-a
    flag=abs(r)<.035
    d=np.where(flag,1,d)
    h=[np.log(b/a)/d]
    for j in (1,2):h.append((1/j-a*h[-1])/d)
    for j in range(3):
        t=r[flag]
        h[j]=np.where(flag,0,h[j])
        h[j][flag]=sum(t**k/(k+j+1) for k in range(13))/a[flag]
    return h
def kernel(s,u,b=None,n=76):
    t,q,w=grid(n)
    if b is None:
        a,h,k=mom(t*s[:,None]+q*u[:,None],t*q)
        return [x@w for x in [a,h*q,h*t,k*t*q,k*q*q,k*t*t]]
    v,r,f=t[:,None],q[:,None],w[:,None]
    a=r*b[:,None,None]*t+v*u[:,None,None]*t*q
    d=r*(s[:,None,None]*q+t)+v*u[:,None,None]*t*q
    A,B,_=mom(a,d)
    return [np.sum(r*f*w*y,axis=(1,2)) for y in [A,r*B,r*(A-B),v*q*A,v*t*A]]
def invariants(p):
    return np.array([2*sub.dot(p[:,i],p[:,j]) for i,j in combinations(range(p.shape[1]),2)])
def polyval(P,s):
    a=0.
    for e,c in P.to_dict().items():
        v=float(int(c.p))/int(c.q)
        for p,k in zip(s,e):
            if k:v=v*p**int(k)
        a=a+v
    return a
def direct(p,n=76,trunc=None):
    S,V,W,Y,Z,U=invariants(p)
    A=V+W+U; B=Y+Z+U
    if trunc is not None:
        N,K,R=trunc
        def rec(t):return sum((1-t)**j for j in range(K))
        def log(t):return -sum((1-t)**j/j for j in range(1,R+1))
        def l12(a,b):
            x,w=roots_legendre(R+1);t=(x+1)/2
            g=sum((1-a[:,None]*(1-t)-np.asarray(b)[...,None]*t)**j for j in range(R))
            return [g@(w/2),g@(t*w/2)]
        @lru_cache(None)
        def samples(m):
            x,f=roots_legendre(R+2);x=(1+x)/2;f=f/2
            d=np.indices([len(x)]*(m-1)).reshape(m-1,-1)
            r=1;w=1;v=[]
            for i in d:
                w=w*r*f[i]
                v.append(r*x[i]);r=r*(1-x[i])
            return v+[r],w
        def loop(s,u,b=None):
            c,w=samples(3 if b is None else 4)
            x,y,z=c[:3]
            if b is None:
                F=s[:,None]*(x*y)+u[:,None]*(y*z)+x*z
                pol=[1,z,x,x*z,z*z,x*x]
            else:
                h=c[3];F=s[:,None]*(x*z)+b[:,None]*(y*h)+u[:,None]*(z*h)+x*h
                pol=[1,x,y,z,h]
            g=sum(3*(1-3*F)**j for j in range(R))
            return [g@(w*t) for t in pol]
    else:
        def loop(s,u,b=None):return kernel(s,u,b,n=n)
        def l12(a,b):return mom(a,b)[:2]
        log=np.log;rec=lambda t:1/t
    tri=loop(S,U)
    def partial(v,w,y,z,a,b):
        basis=looppack(S,U,a,b,tri,loop,l12,log,rec)
        return sum(polyval(P,[S,v,w,y,z,U])*basis[label]*rec(a)**i*rec(b)**j for label,i,j,P in blocks())/U**2
    H=partial(V,W,Y,Z,A,B)+partial(Y,Z,V,W,B,A)
    if trunc is not None:H=(H+partial(W,V,Z,Y,A,B)+partial(Z,Y,W,V,B,A))/2
    if trunc is None:born=sub.born(p)
    else:born=tree(p,N,1,K)*16/(1-(1-U)**N)**6
    H+=(16+3*(log(U)-log(S)))*born
    return H if trunc is None else (1-(1-U)**N)**6*H/16

def tree(p,N,L,K,regulated=True):
    n=p.shape[1]
    v=dict(zip(combinations(range(n),2),invariants(p)))
    u=v[2,3]
    def edge(i,j):return v.get(tuple(sorted((i,j))),0)
    a,b,g=[(edge(i,2)+edge(i,3))/2 for i in (0,1,4)]
    D=[(edge(i,2)-edge(i,3))/2 for i in (0,1,4)]+[0]
    x,y=edge(0,4),edge(1,4)
    s=v[0,1]
    def rec(t,k):return sum((1-t)**i for i in range(k)) if regulated else 1/t
    props={2:rec(x,L) if n==5 else 1,5:rec(y,L) if n==5 else 1,3:rec(2*a+u,K),4:rec(x+2*a+2*g+u,K),6:rec(2*b+u,K),7:rec(y+2*b+2*g+u,K)}
    den,mon,M=table('P' if n==5 else 'B')
    zero=u*0
    raw=np.array([s/2,zero+x/2,zero+y/2,a,b,g+zero,u,zero+1])
    prod=raw[mon[:,0]]*raw[mon[:,1]]*raw[mon[:,2]]
    f=np.array([u,-u]+[zero-D[i]*D[j] for i,j in TAU])
    T=M.reshape(-1,len(mon))@prod
    Q=np.einsum('ijk,jk->ik',T.reshape(len(den),12,-1),f)
    B=0
    for row,w in zip(den,Q):
        for j in row:
            if j not in (3,4,6,7):continue
            w=w*props[j]
        if n==5:
            w=w*props[2]*props[5]*x**(1.-list(row).count(2))*y**(1.-list(row).count(5))
        B+=w
    return B*2/(32 if n==5 else 16)/u**2*((1-(1-u)**N)**6 if regulated else 1)

def events(v,n):
    t=v[:,-1]
    if n==4:
        p,j,_=sub.four(v,t*t)
    else:
        p,_,j,jr=sub.kin(v,t*t)
        j=j*jr
    return p,j*2*t
def run():
    data={}
    rng=np.random.default_rng(822954)
    def cmp(key,a,b):
        err=float(np.max(abs(a-b)/(1+abs(b))))
        print(key,err,flush=True)
        data[key]=err
    for n in [4,5]:
        v=rng.uniform(.16,.78,(24,5 if n==4 else 8))
        p,j=events(v,n);e=invariants(p)
        if n==4:
            b,h=av.bdk(p)
            for k in (52,104,160):
                h1=direct(p,k)
                cmp('H_bdk_%d'%k,h1,h)
            cmp('Born',tree(p,1,1,1,False)*16,b)
            for par in [(1,1,2),(2,2,2),(1,3,4)]:
                cmp('regulated_H_%d%d%d'%par,polyval(polysH(*par),e),direct(p,trunc=par))
        else:
            x=v[:,4]*v[:,5];y=v[:,4]-x
            cmp('P',tree(p,1,1,1,False)*32,sub.p2(p,e[0]+e[3]+e[6],x,y,e[7]))
        for par in [(1,1,1),(1,1,2),(2,1,1)]:
            test=tree(p,*par)
            if n==4:test=test*sum(e[0]**i*float(rat(a)) for i,a in enumerate(antcoef(par[1])))
            cmp('regulated_%d_%d%d%d'%((n,)+par),polyval(polys(n,*par),e),test)
    (ROOT/'results/verify_poly3.json').write_text(json.dumps(data,indent=2)+'\n')
    assert max(data.values())<1e-7
if __name__=='__main__':run()
