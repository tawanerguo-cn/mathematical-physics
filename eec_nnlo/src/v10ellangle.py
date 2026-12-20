from v10ellharm import *
from scipy.special import gamma
def taper(z,level):
    # product of box windows, suppress angular modes away from the antipodal pole
    k=int(np.ceil(np.pi/np.sqrt(1-z)))
    w=np.ones(1)
    for _ in range(level):w=np.convolve(w,np.ones(k)/k)
    return np.r_[np.ones(k*2),np.cumsum(w)[::-1]]
def evalz(z,d,ns,nv,level):
    h=1+d
    s,ws=quad(ns)
    # S/(1-S)=(1-z) p/(1-p): T=z*p
    r=1-z*s
    S=np.r_[0.,(1-z)*s/r]
    L=1-S; M=1-z*L
    t=1-2*z*np.r_[0.,s]
    w=taper(z,level);n=len(w)-1
    f=angular(d,n,2*n+70,t,w)
    # v
    v,wv=quad(nv);V=1-v
    H=M[:,None]+z*L[:,None]*v
    a=L[:,None]*v;b=L[:,None]*M[:,None]*V/H;c=z*L[:,None]**2*v*V/H
    ext=np.zeros_like(H,dtype=complex)
    for row,(i,j,k,l) in zip(f,basis()[0]):
        ext+=(row*S**l)[:,None]*a**i*b**j*c**k
    D=(S[:,None]+a)*(S[:,None]+b)
    val=(np.exp((2*h-1)*np.log(v*V)-(2*h)*np.log(H))*ext/D@wv)*L**(4*h-1)/M
    coef=np.exp(-3*np.euler_gamma*d+3*(loggamma(h)-loggamma(2*h)))*(z*(1-z))**d/(2*h*beta(h,h))
    tail=ws@((val[1:]-val[0])*np.exp((2*d-1)*np.log(S[1:]))*(1-z)/r**2)
    return coef*(val[0]/2+d*tail)
def run(z,level=18,ns=24,nv=36,N=22,r=.085):
    points=np.exp(2j*np.pi*np.arange(N//2+1)/N)
    vals=np.array([evalz(z,r*w,ns,nv,level) for w in points])
    vals=np.r_[vals,np.conj(vals[1:-1][::-1])]
    return np.real(np.fft.fft(vals)[:6])/N/r**np.arange(6)*np.array([-1,1,-1,1,-1,1])
if __name__=='__main__':
    for z in [.5,.05,.90,.99]:
        for level,ns,nv,N,r in [(17,24,42,20,.08),(22,38,66,24,.105)]:
            now=time();print(z,level,run(z,level,ns,nv,N,r),time()-now,flush=True)
def table():
    out=dict(label='RRg E=(5,10,20,24,29,30), entire FFA numerator, measured 01 only, including N5. FFF=0 and FAA=-FFA/2. Unmatched.',powers=list(range(-5,1)),rows={})
    for z in [.5,.99,.01,.05,.1,.25,.75,.9,.95]:
        now=time()
        a=run(z,20,38,64,24,.079)
        b=run(z,26,56,96,28,.094)
        err=max(abs(a-b)/(1+abs(b)))
        print(z,b,err,time()-now,flush=True)
        out['rows'][str(z)]=dict(low=a.tolist(),high=b.tolist(),scaled_change=float(err))
        (root/'results/v10ellangle.json').write_text(json.dumps(out,indent=1)+'\n')
