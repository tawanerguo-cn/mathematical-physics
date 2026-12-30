"""FAA four-dimensional check with x eliminated before the outer integrations."""
from v20np5_moment import kernels,CUT
from v20napair_conditional import beam
from itertools import combinations,permutations
import numpy as np
import math

def convolve(a,b):
    return np.array([a[0]*b[0],a[0]*b[1]+a[1]*b[0]])

def local(E,D,t,c,m,n=72):
    """Unmeasured contributions on the three p charts, conditional on retained energy."""
    E=np.asarray(E,float)
    out=np.zeros((3,2))
    if not t and m in (1,2):return out
    h=D[1,3]
    root=1.
    if t:
        d=min(t,h,1)
        if t>=2*d:return out
        gate=lambda z:0 if z>=2*d else (2-z/d)**2*(2*z/d-1)
        root=gate(t)/(gate(t)+gate(1)+gate(h))
    S=D*E[:,None]*E[None,:]
    mask=np.arange(4)!=m;H=S[mask,:][:,mask].sum()/2
    tri=np.array([h,t,t*h,1.])/E**2
    R=np.prod(E)
    # If the omitted-parent candidate is enormous the x-kept branch may still
    # enter. Do not use the FAf merged-only support cut for this kernel.
    if m<0:Ag=beam(S,E,H,t,c)
    for j,(p,w) in enumerate(((0,6),(1,12),(3,3))):
        if max(a for i,a in enumerate(tri) if i!=p)>=8*tri[3]:continue
        hg=kernels(tri,p,0,n)[1]
        if m<0:
            val=convolve(Ag[p],hg)
        else:
            val=np.zeros(2)
            kept=sorted(set(range(4))-{m})
            for g in kept:
                a,b=sorted(set(kept)-{g})
                s,z=S[a,g],S[b,g];Q=(2*S[a,b]*H+s*s+z*z)/(s*z)
                tree=np.array([Q,Q+(s+z)**2/(s*z)])/3
                for i,l,sign in ((a,b,-1),(g,a,1),(g,b,1)):
                    if l==p:i,l=l,i
                    u,v,d=S[i,m],S[l,m],S[i,l]
                    if not t and u and v:continue
                    rat=t*d/(u*v) if t else 1/E[m]**2
                    if p==m or i!=p:
                        delta=-hg*math.exp(-CUT*(u+v)/d) if p in (m,g) else np.zeros(2)
                    else:
                        delta=kernels(tri,p,CUT*v/d,n)[3 if p==g else 4]*math.exp(-CUT*u/d)
                    val+=sign*rat*convolve(tree,delta)
        L=math.log(4*(1-c*c)*(R*E[p])**2/H**5)-1
        out[j]=root*w*R**2/H**3*convolve(val,[1,L])
    return out

def face(z,r,u,t,c,orient=1,n=72):
    h=1+t-2*math.sqrt(t)*c
    D=np.array([[0.,1,1,t],[1,0,1,h],[1,1,0,1],[t,h,1,0]])
    val=np.zeros((3,2))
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
                val+=jac*local(E,D,t,c,m,n)
    return val

def conditional(z,r,u,q,v,orient=1,n=72):
    if not all(0<t<1 for t in (z,r,u,q,v)):raise ValueError('open cube')
    t=2*q*q;c=math.cos(math.pi*v)
    L=math.log(t);B=math.log(2);M=np.array([2,1,2])
    a=face(z,r,u,t,c,orient,n)
    b=face(z,r,u,0,c,orient,n)
    y=(a-b)*(2/q)
    y[:,1]+=L*M*y[:,0]
    y+=B*b
    y[:,1]+=M*B**2*b[:,0]/2
    return np.c_[y,b]/r
