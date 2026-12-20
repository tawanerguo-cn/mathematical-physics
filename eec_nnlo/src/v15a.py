"""Wide-angle first-soft coefficient at fixed antenna energy cut.
Two antenna kernels independent of the eventual measurement.
The derivative is one dimensional. Do NOT identify log xi with a ten-edge cut.
"""
import numpy as np
from scipy.special import roots_legendre,expit
from numpy.polynomial.legendre import legvander,legint,legval
from v7rv import ANG,angular,ROOT,json
from functools import lru_cache
@lru_cache(None)
def rule(n):
    x,w=roots_legendre(n)
    return (x+1)/2,w/2
def mesh(radius,width,n):
    p,w=rule(n)
    k=int(np.ceil(radius/width))
    return ((np.arange(k)[:,None]+p)*radius/k).ravel(),np.tile(w*radius/k,k)
def tail(q,s):
    """Both antenna X integrals above the exact threshold. Includes dt/dq."""
    r=expit(q);l=expit(-q);p=l*r
    Z=2*p*np.sinh(s/2)
    B=(np.hypot(1,2*Z)+1)/2
    X=1/B;d=(X*Z)**2
    U=2*(np.log(B)-d)
    U=np.where(d<2e-4,d*d*(1+2*d/3+d*d/2),U)
    f=d*(1+X)/2;g=d*(1+X+X*X)/3
    return np.stack([U+f*(1+p/2)-g*(r*r+p*l/2),U+f*(1-2*p)])
def axis(n=12,width=2,lim=48):
    # q and s integrations over the two exponential strips
    y,w=mesh(lim,width,n)
    z,a=rule(4*n)
    v=(y[:,None]*z)
    out=np.zeros((2,2))
    for sign in [1,-1]:
        q=sign*y[:,None]
        out[0]+=2*((tail(q,v)@a)@(y*w))
        out[1]+=4*((tail(q,y)@(w/np.expm1(y)))@w)
    return out
def slopes(H,s,w):
    """dF/dH for both antennas."""
    out=[]
    for h in np.array_split(np.asarray(H),max(1,int(len(H)/250))):
        o=2*((tail(s-h[:,None],s)-tail(-s-h[:,None],s))@w)
        out.append(o)
    return np.concatenate(out,axis=1)
@lru_cache(None)
def primitive_matrix(n):
    u,w=rule(n)
    V=legvander(2*u-1,n-1)
    coeff=V.T*w*(2*np.arange(n)[:,None]+1)
    anti=legint(coeff,lbnd=-1,axis=0)/2
    return legval(2*u-1,anti).T

def moment(h,n=16):
    p=expit(h[:,None]);q=expit(-h[:,None])
    t,w=mesh(75,6,n)
    t=np.r_[-t,t];w=np.tile(w,2)
    S=expit(t);L=expit(-t)
    a=L*p;b=L*q
    common=2*L*S*w/((a+S)*(b+S))
    D=(common*a*(S*S+b*b+2*a)).sum(1)
    A=(common*S*(a*a+b*b+2*S)).sum(1)
    return np.stack((D,A))
def integrate(n=12,width=2,lim=48,angles=ANG):
    base=axis(n,width,lim)
    z=np.asarray(angles)
    x=np.log(z/(1-z))
    cuts=np.unique(np.r_[0.,np.round(abs(x),13),lim])
    cuts=np.concatenate([np.linspace(a,b,1+int(np.ceil((b-a)/width)))[:-1] for a,b in zip(cuts,cuts[1:])]+[[lim]])
    a=cuts[:-1,None];d=np.diff(cuts)[:,None]
    u,w=rule(n)
    H=(a+d*u).ravel()
    weights=(d*w).ravel()*expit(H)*expit(-H)
    s,W=mesh(3*lim,width,n)
    out=np.zeros((2,len(z)+1));check=np.zeros_like(out)
    for sign in [1,-1]:
        h=sign*H
        slopes0=sign*slopes(h,s,W).reshape(2,-1,n)*d
        f=slopes0@primitive_matrix(n).T
        mass=slopes0@w
        f+=(np.cumsum(mass,axis=1)-mass)[:,:,None]
        F=base.sum(0)[:,None]+f.reshape(2,-1)
        A=angular(h,z,h[:,None]).transpose(1,0,2)
        M=moment(h,n)
        obs=np.concatenate([M[:,:,None],A],axis=2)
        out+=np.einsum('ij,ijk,j->ik',F,obs,weights)
        check+=obs.transpose(0,2,1)@weights
    return dict(base=base.tolist(),DA=out.tolist(),AB=np.stack([-out[0]/4+out[1]/8,out[1]/4]).tolist(),
        LO=check.tolist(),Cpar_su3=float(-18*out[0,0]+11*out[1,0]))
def independent(n=14,lim=48):
    # Fix measured pair first. F is globally smooth, so transport F' once.
    from scipy.interpolate import CubicSpline
    base=axis(n,2,lim).sum(0)
    H=np.linspace(-lim,lim,160*lim+1)
    s,W=mesh(3*lim,2,n)
    df=slopes(H,s,W)
    f=CubicSpline(H,df,axis=1).antiderivative()
    def kernel(x):
        assert np.max(abs(x))<lim
        return (base-f(0))[:,None]+f(x)
    v,wt=mesh(34,2,n)
    v=np.r_[-v,v];wt=np.tile(wt,2)
    t=expit(v);T=expit(-v)
    ans=[]
    for z in ANG:
        D=T+(1-z)*t
        a,b,c=z*t*T/D,t*(1-z)/D,T
        val=np.zeros(2)
        for A,B,C in [(a,b,c),(b,c,a),(c,a,b)]:
            tree=np.array([(A*A+C*C+2*B)/(A*C),(B*B+C*C+2*A)/(B*C)])
            val+=(kernel(np.log(B/C))*tree)@(wt*(t*T/D)**3/2)
        ans.append(val)
    return np.array(ans).T
def algebra():
    import sympy as s
    t,X=s.symbols('t X')
    p=t*(1-t);u=X*t;v=X*(1-t);k=1-X
    D=2*k/u/v+(k*v+v*v)/u+u*k/v+s.Rational(5,2)+v/2
    A=2*k/u/v+u/v+v/u
    for P,c,b in [(D,1+p/2,t*t+p*(1-t)/2),(A,1-2*p,0)]:
        assert s.cancel(X*p*P-2*k/X-X*c+X*X*b)==0
    R=s.symbols('R')
    M=(k*R+(1-t)*u*v)/(1-v)
    N=(k*R+t*u*v)/(1-u)
    from sympy import rem
    assert s.cancel(rem(s.together(M*N-k*R**2).as_numer_denom()[0],k*R*(R-1)-p*u*v,R))==0
    return True
def run():
    from lo import stripped
    algebra()
    low=integrate(14,2,42);hi=integrate(20,1.5,52)
    a=np.array(hi['DA'])
    alt=independent()
    def err(x,y):return float(np.max(abs(x-y)/(1+abs(y))))
    lo=np.r_[4*np.pi**2/3-11,[float(stripped(z))for z in ANG]]
    out=dict(scope='first upstream energy log only, true DAK axes, wtsoft. Not ten-edge cut or physical first moment.',
        observations=['I0']+list(ANG),low=low,high=hi,alt=alt.tolist(),change=err(np.array(low['DA']),a),
        LO_test=err(np.array(hi['LO']),lo),density_check=err(alt,a[:,1:]))
    print({k:out[k]for k in ['change','LO_test','density_check']},hi['Cpar_su3'])
    return out
if __name__=='__main__':
    (ROOT/'results/v15a.json').write_text(json.dumps(run(),indent=1)+'\n')
