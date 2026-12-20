"""Tensor evaluations of the normalized GS and SS Mellin coefficients."""
from v20nags_poly import coeffile,Fraction,folder,data,xscale
import numpy as np
from functools import lru_cache
from math import prod
from v20ab_fastmom import nodes,matrix
from v20ab_fastps import mother
import json,time
z=Fraction(1,2)

@lru_cache(5)
def tables(gs,br,z):
    file=coeffile(gs,z,br)
    if not file.exists():data(gs,z,br)
    with np.load(file,allow_pickle=False) as D:
        return {k:(D[k],json.loads(str(D[k+'_den'])))for k in D.keys() if ':' in k and not k.endswith('den')}
def powers(a,m):
    v=np.arange(m)
    return (a[...,None]**v)*((1-a[...,None])**(m-1-v))
def evalp(poly,T,p,q,h,gs,z):
    # T,h are independent 1-D node sets, p,q paired 2-D nodes.
    i,j,k,l=poly.shape
    Xinv=float(1/xscale(z))
    u=powers(T,i)@poly.reshape(i,-1)
    u=u.reshape(-1,l)@powers(h,l).T
    u=u.reshape(len(T),j*k,len(h)).transpose(1,0,2).reshape(j*k,-1)
    if not gs and p.shape[1]==1 and q.shape[0]==1:
        x=powers(p[:,0]*Xinv,j)
        y=powers(q[0,:],k)
        v=(x@u.reshape(j,-1)).reshape(len(x),k,-1)
        v=y@v
    else:
        a,b=np.broadcast_arrays(p if gs else p*Xinv,q)
        m=(powers(a.ravel(),j)[:,:,None]*powers(b.ravel(),k)[:,None,:]).reshape(a.size,-1)
        v=m@u
    return v.reshape(np.broadcast_shapes(p.shape,q.shape)+(len(T),len(h)))

def coeff(gs,br,T,p,q,h,G,W,z):
    shape=(...,None,None)
    t=T[None,None,:,None]
    r=h[None,None,None,:]
    g=G[shape];w=W[shape];S=(1-t)*(1-t*g)
    D=1-t*w
    y=r*S/D
    yy=(t,p[shape] if gs else g,q[shape] if gs else w,y)
    den={}
    out={}
    for k,(poly,(cp,yp,ds)) in tables(gs,br,z).items():
        key,idx=k.split(':')
        v=evalp(poly,T,p,q,h,gs,z)
        if cp:v/=((z.denominator-z.numerator*p[shape])**cp)
        if yp:v/=((D*(z.denominator if gs else 1))**yp)
        for terms,e in ds:
            tag=str(terms)
            if tag not in den:
                den[tag]=sum(c*prod(x**i for x,i in zip(yy,exp) if i)for *exp,c in terms)
            v/=den[tag]**e

        out[key]=out.get(key,0)+v
    return out

def density(gs,br,T,p,q,h,loglift=(5,1),diagnostics=False,z=z):
    z=Fraction(str(z))
    Z=float(z)
    if gs:
        G=p*q;W=p+Z*(1-p)*(1-q)
    else:
        Y=(1-p)/(1-Z*p)
        G=Z*p*Y
        width=[Z*p-G,1-Z*Y,Z*(Y-p)][br]
        W=[G,Z*Y,Z*p][br]+q*width
    c=coeff(gs,br,T,p,q,h,G,W,z)
    t=T[None,None,:,None];r=h[None,None,None,:]
    g=G[...,None,None];w=W[...,None,None]
    k=t*w;s=t*t*g;E=t*(1+g);S=(1-t)*(1-t*g)
    ymax=S/(1-k)
    y=r*ymax
    if gs:
        pre=t*t*(1-g)*y*y*ymax
    else:
        pre=t**5*(g/Z)**2/(1-Z*p[...,None,None])*width[...,None,None]*y*ymax
    for key in c:c[key]*=pre
    DA=(E-k*y)/2
    DB=(E+y)/2
    a=s*(1-y);b=s+k*y
    cs=(s+(1-y)*b)/2
    co=2*DA*DB-cs
    A=(s+k*(1-E))/(1-k)
    B=(E-s-k)/(1-k)
    F=c['const']
    rate=0
    beta=abs(F)
    def add(v):
        nonlocal F,beta
        F=F+v
        if diagnostics:beta=beta+abs(v)
    for j,d,n in [('L1713',a,A-k*y), ('L1714',a,B),('L1729',b,A),('L1730',b,B+y)]:
        add(c[j]*np.log(n*n/d))
        if gs and j in ('L1713','L1714'):rate=rate-2*c[j]
    for key,d,mu,depth in [('S13',a,DA,2),('S29',b,DB,2),('J131301',a*b,co,0)]:
        f,L=mother(d/mu**2,depth,loglift)
        v=c[key]/mu**(2*depth+1)
        add(v*f)
        if gs and key!='S29':rate=rate+2*v*L
    f0,l0=mother(a*b/cs**2,0,loglift)
    f1,l1=mother(a*b/cs**2,1,loglift)
    u=c['J131291']/cs
    v=c['J131292']*(DA-DB*a/cs)/cs**2
    add(u*f0+v*f1+c['J131292']*DB/(cs*b))
    if gs:rate=rate+2*(u*l0+v*l1)
    if diagnostics:return F,rate,s,k*y,beta
    return F,rate,s if gs else k*y

def test(gs,br):
    a,b,c,d=list(map(np.array,([.4],[[.24]],[[.35]],[.65])))
    print(gs,br,density(gs,br,a,b,c,d,diagnostics=True))
if __name__=='__main__':
    import sys
    for op in sys.argv[1:]:test(op[0]=='g',int(op[1]))


