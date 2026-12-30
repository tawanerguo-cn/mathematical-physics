"""Common homothetic first-soft projector. 5D quadrature of a 7D moment.
Observables are projections or projection differences, not physical moments."""
from v15a import ROOT,np,json
from scipy.special import spence
from scipy.stats import qmc
from numpy import sqrt,log,pi
def boost(k,u,v,alpha,beta,p,q,H,psi):
    # all bare angles referenced to (m+n) frame
    def L(a,c):
        x=sqrt(a*q);y=sqrt(c*p)
        return (x-y)**2+4*x*y*np.sin(pi*psi/2)**2
    I=L(alpha,1-alpha);K=L(1-beta,beta)
    i=k+u;j=k+v
    ik=k/i/j
    l=i*I+j*K;m=i*alpha+j*(1-beta);n=i*(1-alpha)+j*beta
    edges=[1,ik,p,q,I,K]
    R=[k/m/n,1,k*p/m/l,k*q/n/l,i*I/l,j*K/l]
    def w(z):return H+(1-H)*z
    Q=[H/w(p)/w(q),H*ik/w(I)/w(K),p/w(p),q/w(q),I/w(I),K/w(K)]
    def d(x):return log(x)**2*.5+spence(x)
    def alt(e):return e[0]-e[1]-e[2]-e[3]+e[4]+e[5]
    C=2*alt(list(map(log,edges)))
    return C,alt([d(x)-d(y) for x,y in zip(R,Q)])+.5*C*log(H*k)

def sample(x):
    a,b,c,e,f=x.T
    k=a*a
    y=np.sin(pi*b/2)**2;l=np.cos(pi*b/2)**2
    u=(1-k)*y;v=(1-k)*l
    R=(1+sqrt(1+4*y*l*u*v/k))/2
    m2=(k*R+l*u*v)/(u+k)
    n1=(k*R+y*u*v)/(v+k)
    m1=l*l*u*v/m2;n2=y*y*u*v/n1
    alpha=m1/(k+u);beta=n2/(k+v)
    D=2*k/u/v+(k*v+v*v)/u+u*k/v+2.5+v/2
    A=2*k/u/v+u/v+v/u
    p=np.sin(pi*e/2)**2;q=np.cos(pi*e/2)**2
    H=f**4
    C,B=boost(k,u,v,alpha,beta,p,q,H,c)
    U=(1-H)*p;V=(1-H)*q
    jac=2*a*(1-k)*pi*pi*sqrt(y*l*p*q)*4*f**3
    tree=jac*2/((U+H)*(V+H))
    terms=np.stack([U*(H*H+V*V+2*U)*D,H*(U*U+V*V+2*H)*A],axis=1)
    return (terms*tree[:,None])[:,:,None]*np.stack([C,B],axis=1)[:,None,:]
def one(arg):
    seed,power=arg
    g=qmc.Sobol(5,bits=52,seed=seed)
    val=np.zeros((2,2));peak=0.
    for i in range(2**max(0,power-14)):
        x=g.random(2**min(14,power))
        u=sample(x);assert np.isfinite(u).all()
        val+=u.sum(0)/2**power
        peak=max(peak,np.abs(-18*u[:,0,1]+11*u[:,1,1]).max()/2**power)
    d,a=val
    print(seed,-18*d+11*a,peak,flush=True)
    return np.stack([d,a,-d/4+a/8,a/4,-18*d+11*a]),float(peak)
def run(power=19,count=24):
    from multiprocessing import Pool
    with Pool(2) as p:
        data=p.map(one,[(seed,power) for seed in range(17000,17000+count)])
    vals=np.stack([a for a,b in data])
    out=dict(scope='first soft counterterm transfer only. Columns log(1/delta) coefficient and angular boost integral',
        power=power,first_seed=17000,observations=['D','A','A5_I0','B5_I0','SU3_Cpar'],columns=['energy_log','boost'],
        max_point_per_replica=[b for a,b in data],values=vals.tolist(),mean=vals.mean(0).tolist(),se=(vals.std(0,ddof=1)/sqrt(count)).tolist())
    print('Mean',np.array(out['mean']),'se',np.array(out['se']))
    return out
if __name__=='__main__':
    out=run()
    (ROOT/'results/v17a.json').write_text(json.dumps(out,indent=1)+'\n')
