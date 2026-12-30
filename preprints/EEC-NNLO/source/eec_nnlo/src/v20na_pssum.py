"""Ordered Mellin moments for PS. Integrated exponents are nu^-2,nu^-1,nu^0."""
from v20na_rings import *
from v20nasoft import ps,grid
from mpmath import mp
from scipy.special import roots_legendre
from time import perf_counter
import json,sys
@lru_cache(None)
def angular(n,p=1):
    if p==0:return np.cos(np.pi*(np.arange(n)+.5)/n),np.ones(n)/n
    x,w=grid(n,p)
    return np.cos(np.pi*x),w
def sampled(z,q,h,t,rule):
    S,A,B,s,poly,fs,weight=ps(z,q,h,t,raw=True)
    obj=0
    for c,w in zip(*rule):
        f=2*np.log(A*B/(S*s))
        for m,n,a,d,e in fs:
            p=np.hypot(d,a)+a*c
            r=np.hypot(e,a)-a*c
            f+=np.log(p*r)
        obj+=w*f*sum(v*c**i for i,v in enumerate(poly))
    return weight*obj
@lru_cache(None)
def hgrid(n=7,start='.002',end='.16',m=10):
    """Fit h^k and h^k log h near zero. Integrate polynomial and monomials exactly."""
    with mp.workdps(55):
        a,b=mp.mpf(start),mp.mpf(end)
        knots=[(a/b)**(mp.mpf(2*n-1-i)/(2*n-1))for i in range(2*n)]
        V=mp.matrix([[x**j*mp.log(x)**k for j in range(n)for k in range(2)]for x in knots])
        W=mp.matrix(3,2*n)
        W[0,1]=-mp.mpf(1)/4;W[1,0]=mp.mpf(1)/2
        for j in range(1,n):
            W[2,j*2]=1/mp.mpf(j);W[2,j*2+1]=-1/mp.mpf(j)**2
        M=np.array((W*V**-1).tolist(),float)
        x=np.array(knots,float)*float(b)

    t,w=grid(m,1)
    # Exponential mesh in the outer h. dt logarithmic.
    Y=np.exp((1-t)*np.log(float(b)))
    M=np.c_[M,np.array([0*w,0*w,-w*np.log(float(b))])]
    return np.r_[x,Y],M,float(b)
def shifted(x,W,L):
    f=np.einsum('ij,nj->ni',W,x,dtype=np.longdouble)
    f[:,2]+=L*(f[:,1]+L*f[:,0]/2)
    f[:,1]+=L*f[:,0]
    return f
def check(n=5):
    for a in [3,4,5,6,7]:
        u,w,b=hgrid(a)
        print(a,np.round(w[:,:2*a],3))
def points(z,nq,nt,p=1):
    q0,dq=grid(nq,p)
    q0=np.r_[q0*(1-z),1-z+q0*z]
    dq=np.r_[dq*(1-z),dq*z]
    t,dt=grid(nt,p)
    return np.repeat(q0,len(t)),np.tile(t,len(q0)),(dq[:,None]*dt).ravel()
def process(z,q,t,rule,nl,hdata,quad=False,lp=1,limit=1.e4):
    E=1-z
    xmax=np.minimum(E/q,z/(1-q))
    u,w,b=hdata
    h=xmax[:,None]*u
    L=np.log(q*(1-q)/(E*z)*(xmax*t*b)**2)
    q,t=q[:,None],t[:,None]
    A=soft(z,q,h,t)
    Q=sampled(z,q,h,t,rule)
    l,dl=grid(nl,lp)
    S=(1-t)*(1-t*q*(1-q)/(E*z)*h*h)
    vals=rings(z,q[:,:,None],h[:,:,None],t[:,:,None],l,quad=quad,rule=rule)
    bad=~np.isfinite(vals)|(abs(vals)>limit)

    if np.any(bad):
        i,j,k=np.where(bad)
        vals[i,j,k]=rings(z,q[i,0],h[i,j],t[i,0],l[k],quad=True,rule=rule)
    assert np.isfinite(vals).all()
    diff=vals-Q[:,:,None]
    R=np.sum(diff*(dl/l),axis=-1)+A*np.log(S)
    return shifted(A,w,L),shifted(R,w,L),np.max(abs(vals)),int(np.sum(bad))
def evaluate(z,nq,nt,nl,ng,nh=4,outer=11,qdeg=1,lp=1,ap=0,low='.003',high='.12',quad=False,raw=False):
    q,t,w=points(z,nq,nt,qdeg)
    st=perf_counter()
    rows=[]
    for sec in np.array_split(np.arange(len(q)),max(1,len(q)//65)):
        rows.append(process(z,q[sec],t[sec],angular(ng,ap),nl,hgrid(nh,low,high,outer),quad,lp))
    a,b=[np.vstack([v[i]for v in rows])for i in [0,1]]
    if raw:return q,t,w,a,b
    return dict(z=z,order=[nq,nt,nl,ng,nh,outer],settings=[qdeg,lp,ap,low,high,quad],
                seconds=perf_counter()-st,peak=max(r[2]for r in rows),retried=sum(r[3]for r in rows),
                pole=(w@a).astype(float).tolist(),finite=(w@b).astype(float).tolist())
if __name__=='__main__':
    for v in sys.argv[1:]:
        if v=='check':check();continue
        n=int(v)
        data=evaluate(.5,n,n,n,n+1)
        print(data,flush=True)
        (ROOT/f'results/v20na_pssum_{n}.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
