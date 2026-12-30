"""Check the full Abelian angular primitive against unintegrated five-body spins."""
import numpy as np
from scipy.special import roots_legendre
from flint import arb,ctx
from primary_sub import p2,born
import v20ab_kernel as ab

def direct(S,A,B,u,x,g,n,order=52):
    # Construct M -> c + r in its rest frame independently of the 2D reduction.
    # a,b frame.  K=(E,Kx,0,Kz), K^2=u. n is specified in K rest.
    s=np.sqrt(S)
    z=s/2
    a=np.array([z,0,0,z])
    b=np.array([z,0,0,-z])
    K=np.array([(A+B)/(2*s),np.sqrt(A*B/S-u),0,(B-A)/(2*s)])
    e=np.sqrt(u)
    v=K[1:]/K[0]
    G=K[0]/e
    N=np.r_[G*(v@n),n+v*(G**2/(G+1)*(v@n))]
    p3,p4=(K+e*N)/2,(K-e*N)/2
    dot=lambda p:p[0]*N[0]-p[1:]@N[1:]
    na,nb=dot(a),dot(b)
    base=np.array([1,na*na,na*nb,nb*nb,S*N[2]**2])
    T=born(np.array([[a,b,p3,p4]]))[0]*u/2
    assert abs(T-np.array(ab.born(S,A,B,u))@base)<1.e-10
    ts,ws=roots_legendre(order)
    ts=(ts+1)/2;ws=ws/2
    a1=2*np.pi*(np.arange(2*order)+.25)/(2*order)
    t,phi=[r.ravel() for r in np.meshgrid(ts,a1,indexing='ij')]
    l=1-x if g else x
    h=1-l
    a2=np.sqrt(S*l*t*(1-t))
    c=(l*(1-t))[:,None]*a+t[:,None]*b
    c[:,1]+=a2*np.cos(phi)
    c[:,2]+=a2*np.sin(phi)
    r=l*a+b-c
    m=np.tile(h*a,(len(phi),1))
    pol=np.stack([c if g else m,r,np.tile(p3,(len(t),1)),np.tile(p4,(len(t),1)),m if g else c],axis=1)
    W=p2(pol,np.full_like(t,S),h*t,h*(1-t) if g else l+0*t,np.full_like(t,u))*u/2
    P=(1+(1-x)**2)/x
    W-=2*T/S*P*(1/t+1/(1-t) if g else 1/t)/h
    return base,ws@W.reshape(order,-1).mean(axis=1)

def check():
    ctx.dps=60
    rows=[]
    for args in [(.4,.15,.4,.05,.3),(.13,.36,.31,.2,.5),(.1,.18,.6,.12,.85)]:
        for g in [0,1]:
            exact=np.array([float(t) for t in ab.mixed(*map(arb,args),g,arb.sqrt,arb.log)])
            for n in [(1.,0,0),(0.,1.,0),(0.,0.,1.),(.6,0.,.8)]:
                b,val=direct(*args,g,np.array(n))
                pred=b@exact
                err=abs(pred-val)/(1+abs(val))
                print(args,g,n,pred,val,err,flush=True)
                rows.append(err)
    assert max(rows)<5e-8
    return rows
if __name__=='__main__':check()
