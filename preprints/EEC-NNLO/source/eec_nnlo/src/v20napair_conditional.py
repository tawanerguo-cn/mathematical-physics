"""Conditional four-variable dz integrand. Only the primitive gg polynomials
are shared with the five-dimensional implementation; rho is integrated out."""
import math
from itertools import combinations, permutations
import numpy as np
from v20napair import ct,kernel
from v20napair_moment import moment

CUT=math.exp(-np.euler_gamma)

def beam(S,E,H,t,c):
    """t A_p where A_p is the sum over qqbar assignments with p among gluons."""
    A=np.zeros((4,2))
    for i,j in combinations(range(4),2):
        k,l=sorted({0,1,2,3}-{i,j})
        if not S[i,j]:continue
        a,b,d,e,f,g=(S[u,v]/H for u,v in [(i,j),(i,k),(i,l),(j,k),(j,l),(k,l)])
        spin=b*f-d*e if t else 2*c*np.prod(E)/H**2
        arg=np.array([a,b,d,e,f,g,spin,0 if t else E[0]*E[3]/H])
        val=np.zeros(2)
        kernel(True).napair_gluon(ct.c_void_p(arg.ctypes.data),ct.c_void_p(val.ctypes.data))
        A[[k,l]]+=val
    return A*(t or 1)*4/(6*H)

def terms(S,E,H,t,c,p,m):
    """Yield ((A,B), jet) multiplying exp(-A/x-B/(1-x)) before p_f and rho."""
    if m<0:
        yield (0.,0.),beam(S,E,H,t,c)[p]
        return
    V=sorted({0,1,2,3}-{m})
    for g in (V if p==m else [p]):
        a,b=sorted(set(V)-{g})
        s,w=S[g,a],S[g,b]
        T=(2*S[a,b]*H+s*s+w*w)/(s*w)
        tree=np.array([T,T+(s+w)**2/(s*w)])/3
        for i,j,sign in [(a,b,1),(g,a,-1),(g,b,-1)]:
            if t:
                W=t*S[i,j]/(S[i,m]*S[j,m])
            elif not S[i,m] or not S[j,m]:
                W=1/E[m]**2
            else:continue
            A=CUT*S[i,m]/S[i,j];B=CUT*S[j,m]/S[i,j]
            v=sign*tree*W*math.exp(-A)
            if i==g and g==p:
                yield (B,0.),v/2
                yield (0.,B),v/2
            else:
                yield (0.,0.),v*math.exp(-B)

def face(z,r,u,t,c,orient=1,n=96):
    h=1+t-2*math.sqrt(t)*c
    D=np.array([[0.,1,1,t],[1,0,1,h],[1,1,0,1],[t,h,1,0]])
    val=np.zeros((3,2));err=np.zeros_like(val)
    root=1.
    if t:
        d=min(t,h,1)
        if t>=2*d:return val,err
        gate=lambda y:0 if y>=2*d else (2-y/d)**2*(2*y/d-1)
        root=gate(t)/(gate(t)+gate(1)+gate(h))
    for i,j in combinations(range(4),2):
        if orient:i,j=j,i
        g=D[i,j]
        if not g:continue
        for k,l in permutations(sorted({0,1,2,3}-{i,j})):
            for m in (-1,k,l):
                if not t and m in (1,2):continue
                E=np.zeros(4);E[k]=1.;E[l]=r
                if m>=0:E[m]=0
                U,V=D[[i,j]]@E
                if not U or not V:continue
                C=z-g*D[k,l]*E[k]*E[l]/(U*V)
                if C<=0:continue
                if m>=0:E[m]=1 if m==k else r
                E[j]=u*U*C/((1-z)*g)
                E[i]=(1-u)*V*C/(g*(1-z+u*C))
                jac=C/(2*(1-z)*z*z*(1-z+u*C))
                S=E[None,:]*D*E[:,None]
                keep=np.arange(4)!=m
                H=S[keep,:][:,keep].sum()/2
                tri=np.array([h,t,t*h,1.])/E**2
                if max(tri)>=8*tri[3]:continue
                f=jac*root*np.prod(E)**2/H**3
                for idx,(p,w) in enumerate([(0,6),(1,12),(3,3)]):
                    L=math.log(4*(1-c*c)*(np.prod(E)*E[p])**2/H**5)-1
                    b={}
                    for key,a in terms(S,E,H,t,c,p,m):
                        b[key]=b.get(key,0)+a
                    for (A,B),(v,d) in b.items():
                        T=f*w*np.array([[v,0],[d+v*L,v]])
                        if not np.any(T):continue
                        I,tail,_=moment(tri,p,A,B,n)
                        val[idx]+=T@I
                        err[idx]+=abs(T)@tail
    return val,err

def conditional(z,r,u,q,v,orient=1,n=96):
    """Returns (value, analytic truncation diagnostic), same (3,4) shape and
    axes as integral of v20napair.unit over its first argument at unit powers."""
    if not all(0<a<1 for a in (z,r,u,q,v)):raise ValueError('open cube and angle required')
    t=2*q*q;c=math.cos(math.pi*v)
    L=math.log(t);B=math.log(2);M=np.array([2,1,2])
    a,da=face(z,r,u,t,c,orient,n)
    b,db=face(z,r,u,0,c,orient,n)
    y=(a-b)*(2/q)
    d=(da+db)*(2/q)
    y[:,1]+=L*M*y[:,0];d[:,1]+=abs(L)*M*d[:,0]
    y+=B*b;d+=B*db
    y[:,1]+=M*B**2*b[:,0]/2;d[:,1]+=M*B**2*db[:,0]/2
    return np.c_[y,b]/r,np.c_[d,db]/r
