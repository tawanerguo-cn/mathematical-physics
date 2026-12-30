"""A5,B5 finite conversion first energy cut -> all ten edges, wtsoft subset.
In the I+K frame use a uniform direction j. Integrate out spectator azimuth exactly.
Conditional angular density for C parameter, no global technical-cut extrapolation.
"""
from v15a import ROOT,np,json
from scipy.special import spence
from scipy.stats import qmc
from numpy import sqrt,log,pi
def cap(r,c):
    # x=1+r*r-2*r*cos(phi); return the sum/difference half averages
    # of log min(1,x/c), flat and with (1-r^2)/x. Use endpoint forms.
    r,c=np.broadcast_arrays(r,c)
    half=np.zeros_like(c);dif=np.zeros_like(c)
    full=c>=(1+r)**2
    dif[full]=-np.log1p(-r[full]**2)
    half[full]=-log(c[full])-dif[full]
    part=(~full)&(c>(1-r)**2)
    a=r[part];b=c[part]
    x=sqrt(b-(1-a)**2);y=sqrt((1+a)**2-b)
    phi=2*np.arctan2(x,y)
    psi=2*np.arctan2((1+a)*x,(1-a)*y)
    s=(-phi*log(b)-2*spence(1-a*np.exp(1j*phi)).imag)/pi
    w=(psi*(2*np.log1p(-a*a)-log(b))+2*spence(1+a*np.exp(1j*psi)).imag)/pi
    half[part]=(s+w)/2
    dif[part]=(s-w)/2
    return half,dif
def sample(x):
    # Invariant-mass variables and angular maps. Jacobians included.
    a,b,c,d,e,f=x.T
    # Resolve h endpoints, p=Z cone and H=0 with polynomial maps.
    c0=np.minimum(c,1-c)
    g=2*c0*c0
    e0=e
    e=e*(2-e)
    jac=(4*c0)*(2*(1-e0))*(2*f)
    f=f*f
    k=a*a
    y=np.sin(pi*b/2)**2;l=np.cos(pi*b/2)**2
    u=(1-k)*y;v=(1-k)*l
    R=(1+sqrt(1+4*y*l*u*v/k))/2
    m2=(k*R+l*u*v)/(u+k)
    n1=(k*R+y*u*v)/(v+k)
    m1=l*l*u*v/m2;n2=y*y*u*v/n1
    D=2*k/u/v+(k*v+v*v)/u+u*k/v+2.5+v/2
    A=2*k/u/v+u/v+v/u
    h=np.sin(pi*g/2)**2;j=np.cos(pi*g/2)**2
    h,j=np.where(c<=.5,h,j),np.where(c<=.5,j,h)
    L=k+(sqrt(u*j)-sqrt(v*h))**2;P=k+(sqrt(u*j)+sqrt(v*h))**2
    # The new azimuth absorbs 1/(M+N). N0 is the old cos(phi/2)^2.
    cf=np.cos(pi*d/2)**2;sf=np.sin(pi*d/2)**2
    den=P*cf+L*sf
    N0=P*cf/den;N1=L*sf/den
    M=(sqrt(m1*j)-sqrt(m2*h))**2+4*sqrt(m1*m2*j*h)*N1
    N=(sqrt(n1*j)-sqrt(n2*h))**2+4*sqrt(n1*n2*j*h)*N1
    G=(sqrt(u*j)-sqrt(v*h))**2+4*sqrt(u*j*v*h)*N1
    z=M/(M+N);w=N/(M+N)
    F=4*pi*pi*sqrt(u*v)*a*(1-k)*sqrt(y*l)*(N0-N1)/sqrt(L*P)
    H=f*f
    s=H*k*np.minimum(h,j)
    B=np.minimum(s,H*G)
    out=np.zeros((len(x),2,4))
    for swap,Z,W,beta,gamma in [(0,z,w,l,y),(1,w,z,y,l)]:
        p=Z*e*e
        q=W+Z*(1-e*e)
        r=sqrt(W*e*e/q)
        # cap denominator equals C*x_max_par where x_max_par=Z*q
        plus,minus=cap(r,B/((1-H)*(k+G)*Z*q))
        delta=beta*plus+gamma*(Z/W)*minus
        if swap:p,q=q,p
        U=(1-H)*p;V=(1-H)*q
        tree=2/((U+H)*(V+H))
        terms=np.stack([U*(H*H+V*V+2*U)*D,H*(U*U+V*V+2*H)*A],axis=1)
        tree=terms*(4*e*f*tree*F)[:,None]
        out+=tree[:,:,None]*np.stack([np.full(len(e),beta),beta*log(s),beta*log(B/s),delta],axis=1)[:,None,:]
    return out*jac[:,None,None]
def one(arg):
    seed,power=arg
    g=qmc.Sobol(6,bits=52,seed=seed)
    val=np.zeros((2,4));peak=0.
    for i in range(2**max(0,power-14)):
        x=g.random(2**min(14,power))
        u=sample(x);assert np.isfinite(u).all()
        val+=u.sum(0)/2**power
        peak=max(peak,np.abs(-18*u[:,0].sum(1)+11*u[:,1].sum(1)).max()/2**power)
    d,a=val
    print(seed,-18*d+11*a,peak,flush=True)
    return np.stack([d,a,-d/4+a/8,a/4,-18*d+11*a]),float(peak)
def run(power=19,count=24):
    from multiprocessing import Pool
    with Pool(2) as p:
        data=p.map(one,[(seed,power) for seed in range(16400,16400+count)])
    vals=np.stack([a for a,b in data])
    vals=np.concatenate([vals,vals[:,:,1:].sum(2,keepdims=True)],axis=2)
    out=dict(scope='wtsoft only, original ten-edge finite part minus independent first energy finite part',
        power=power,first_seed=16400,observations=['D','A','A5_I0','B5_I0','SU3_Cpar'],columns=['energy_log','IK','G','L','net_change'],
        max_point_per_replica=[b for a,b in data],values=vals.tolist(),mean=vals.mean(0).tolist(),se=(vals.std(0,ddof=1)/sqrt(count)).tolist())
    print('Mean',np.array(out['mean']),'se',np.array(out['se']))
    return out
if __name__=='__main__':
    out=run()
    (ROOT/'results/v16a.json').write_text(json.dumps(out,indent=1)+'\n')
