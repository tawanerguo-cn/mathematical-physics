"""Closed alpha-simplex reduction for (0,1) RV.
Keys in this file use signed powers P,1-P,f,1-f,X=1-Pf,Y=1-P(1-f),
and basis 1, A, J_U, J_V, J_W. The common B(b,b) is not included.
"""
from collections import defaultdict
from functools import lru_cache
from math import comb
from v20rvjet_rat import R,b,poch,beta
one=R(1)
def item(i=0,x=1,p=0,m=0,f=0,g=0,X=0,Y=0):
    return {(i,p,m,f,g,X,Y):R(x)}
def add(*a):
    z=defaultdict(R)
    for v in a:
        for k,t in v.items():z[k]+=t
    return {k:v for k,v in z.items()if v}
def mul(v,x=1,p=0,m=0,f=0,g=0,X=0,Y=0):
    if not x:return {}
    return {(i,j+p,k+m,h+f,l+g,u+X,w+Y):t*x for (i,j,k,h,l,u,w),t in v.items()}

@lru_cache(None)
def bn(l,r):
    return poch(l,1)*poch(r,1)*poch(0,2)/(poch(0,1)**2*poch(l+r,2))
@lru_cache(None)
def boundary(l,r,a,j):
    # B^-1 integral over L+R=1 of L^(l+b-1) R^(r+b-1)/D^j.
    if not j:return item(x=bn(l,r))
    if a==0:return item(x=bn(l,r-j))
    if a==1:return item(x=bn(l-j,r))
    if j<0:
        return add(*(item(x=bn(l,r+i)*comb(-j,i)*(-1)**i,p=i)for i in range(1-j)))
    if l:
        if j==1 and l==1 and not r:return item(1)
        return add(mul(boundary(l-1,r,a,j-1),p=-1),mul(boundary(l-1,r,a,j),-1,p=-1,m=1))
    if r:
        if j==1 and r==1:return add(item(m=-1),item(1,-1,m=-1))
        return add(mul(boundary(l,r-1,a,j),p=-1),mul(boundary(l,r-1,a,j-1),-1,p=-1))
    if j==1:return add(item(1),item(m=-1),item(1,-1,m=-1))
    # dlog P B_{j-1}=(j-1)(B_j-B_{j-1}).
    z=[]
    for (i,p,m,f,g,X,Y),v in boundary(0,0,a,j-1).items():
        z.extend((item(i,(j-1+p)*v/(j-1),p=p,m=m),item(i,-m*v/(j-1),p=p+1,m=m-1)))
        if i:
            z.extend((item(0,b*v/(j-1),p=p,m=m-1),item(1,-b*v/(j-1),p=p,m=m-1),item(1,-b*v/(j-1),p=p,m=m)))
    return add(*z)
def center(Z,a,i):
    # D at alpha_middle=1.
    return mul(Z,f=i)if a==0 else mul(Z,g=i)if a==1 else mul(Z,X=i)
@lru_cache(None)
def bulk(l,r,a,j):
    if not j:return item(x=bn(l,r)/(2*b+l+r))
    if j>1:
        return center(mul(add(boundary(l,r,a,j-1),mul(bulk(l,r,a,j-1),j-1-l-r-2*b)),one/(j-1)),a,-1)
    if not l and not r:
        return center(item(2+a,1/b),a,-1)
    # Integrate the derivative tangent to D=const.  One term is on L+R=1.
    left=bool(l)
    i=l-int(left);k=r-int(not left)
    alpha=b+(i if left else k)
    T=add(bulk(i,k,a,0),mul(center(bulk(i,k,a,1),a,1),-1))
    Z=boundary(i+1,k+1,a,1)
    # Delta_L,Delta_R with D=D0+Delta_L*L+Delta_R*R
    # U : -f,1-f ; V : f,-(1-f) ; W : P f, -P(1-f)
    p=int(a==2)
    s=(-1 if a==0 else 1)*(1 if left else -1)
    v=1/(2*b+i+k)
    return add(mul(T,s*v*alpha,p=-p,f=-int(left),g=-int(not left)),
               mul(Z,v,f=-int(left),g=-int(not left)))
@lru_cache(None)
def alpha(ni,l,r,u,v,w):
    if u and v:return add(alpha(ni,l,r,u-1,v,w),alpha(ni,l,r,u,v-1,w))
    if u and w:return add(alpha(ni,l,r,u,v,w-1),mul(alpha(ni,l,r,u-1,v,w),p=1))
    if v and w:return add(mul(alpha(ni,l,r,u,v,w-1),m=-1),mul(alpha(ni,l,r,u,v-1,w),-1,p=1,m=-1))
    a=0 if u else 1 if v else 2
    return (bulk if ni==3 else boundary)(l,r,a,u+v+w)
