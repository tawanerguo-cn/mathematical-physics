"""Deterministic unprojected invariant check in a finite dimension. No use of mi3_project."""
from mi3_validate import *
from scipy.special import roots_jacobi

def grid(n,a=1.,b=1.):
    t,w=roots_jacobi(n,b-1,a-1)
    return (1+t)/2,w/2**(a+b-1)
def xgrid(z,D):
    # Gauss rule for x^(amin-1)(1-x)^(bmin-1)/(1-zx)^amax using high precision moments.
    with mp.workdps(50):
        e=(4-D)//2
        a=2-2*e;b=1-4*e;c=4-2*e
        def w(n):return mp.quad(lambda x:x**(n+a-1)*(1-x)**(b-1)/(1-z*x)**c,[0,.5,.9,.98,1])
        mu=list(map(w,range(6)))
        coef=mp.lu_solve(mp.matrix([[mu[i+j] for j in range(3)] for i in range(3)]),mp.matrix(mu[3:]))
        x=mp.polyroots([1]+[-v for v in reversed(list(coef))])
        wt=mp.lu_solve(mp.matrix([[r**j for r in x] for j in range(3)]),mp.matrix(mu[:3]))
        return np.array(list(map(float,x))),np.array([float(q*(1-z*r)**c/(r**(a-1)*(1-r)**(b-1))) for r,q in zip(x,wt)])

@lru_cache(None)
def maps(D):
    rows=load()
    mons=sorted(set(tuple(t) for x in rows.values() for _,t,_ in x))
    M=np.zeros((len(rows),len(mons)))
    for i,terms in enumerate(rows.values()):
        for p,t,h in terms:M[i,mons.index(tuple(t))]+=h*D**p
    return np.array(mons),M,list(rows)

def direct(S,D):
    mons,P,rows=maps(D)
    a,b,c,d=mons.T
    val=P@(S[a]*S[b]*S[c]*S[d])
    den=denoms(S)
    return val/np.array([den[name.split('_')[0]]*den[name.split('_')[1]] for name in rows])

def vectors(t,z,D):
    x,f,g,a,c,tau,rot=t
    e=(4-D)//2;b=1-e
    # two Duffy triangles for (v, beta)
    v=np.where(g<1,f,f*(g-1));q=np.where(g<1,f*g,f)
    y=(1-x)*v/(1-z*x);m=(1-x)*(1-v)
    K=np.sqrt(m)
    w=f*(x*y)**(2*b)*(1-x)/(1-z*x)*m**(2*b-1)
    w*=a**2*(1-a)**4*(tau*(1-tau))**2*(q*(1-q))**(b-1)
    w*=(z*(1-z))**(-e)/beta(b,b)**3
    w*=(np.exp(np.euler_gamma*e)*gam(b)/gam(2*b))**3/(64*b)
    I=x*(1-z*y);J=y*(1-z*x)
    Z=z*m/((1-z*x)*(1-z*y))
    u=np.ones_like(x);o=np.zeros_like(x)
    def A(*v):return np.array(v)
    M=A(K,o,o,o,o)
    j=A(u,o,o,u,o)*(J/(2*K))
    dr=np.sqrt(2/(D-2))
    s=2*np.sqrt(Z*(1-Z))
    i=A(u,s*dr*np.cos(rot),s*dr*np.sin(rot),1-2*Z,s*np.sqrt(1-dr*dr))*(I/(2*K))
    r=1-(1-a)*q
    k=A(r,2*np.sqrt(a*(r-a)),o,r-2*a,o)*(K/2)
    L=M-k
    s=(1-a)*q*m
    t=A(o,c,np.sqrt(1-c*c),o,o)-j*(2*k[1]*c/(J*(1-a)))
    l=tau*L+j*(s*(1-2*tau)/(J*(1-a)))+t*np.sqrt(s*tau*(1-tau))
    h=L-l
    S=np.array([2*(p[0]*q[0]-np.sum(p[1:]*q[1:],axis=0)) for p,q in combinations([i,k,l,h,j],2)])
    return S,w

def direct_z(z,D=8,n=15):
    b=(D-2)//2
    u,w=grid(n)
    c,wc=grid(3,b-.5,b-.5)
    x=xgrid(z,D)
    parts=[x,(u,w),(np.r_[u,1+u],np.r_[w,w]),grid(6,b-2,2*b-4),
           (2*c-1,wc/wc.sum()),grid(5,b-2,b-2),(2*np.pi*np.arange(3)/3,np.full(3,1/3))]
    dim=[len(a) for a,b in parts]
    sums=np.zeros(len(maps(D)[-1]))
    total=np.prod(dim)
    for j in range(0,total,1200):
        ix=np.unravel_index(np.arange(j,min(j+1200,total)),dim)
        t=[a[k] for (a,b),k in zip(parts,ix)]
        weights=np.prod([b[k] for (a,b),k in zip(parts,ix)],axis=0)
        S,f=vectors(t,z,D)
        sums+=direct(S,D)@(f*weights)
    name=maps(D)[-1]
    return dict(zip(name,sums))

def run():
    import time
    mp.mp.dps=38
    t=time.time()
    data=[]
    for D,z in [(8,.5),(8,.01),(8,.99)]:
        ref=exact((4-D)//2,z,'pairs')
        test=direct_z(z,D,16)
        err={k:float(abs(x-ref[k])/max(abs(ref[k]),mp.mpf('1e-5')*max(map(abs,ref.values())))) for k,x in test.items()}
        print(D,z,max(err,key=err.get),max(err.values()),time.time()-t,flush=True)
        data.append(dict(z=z,D=D,quad=test,ref={k:mp.nstr(v,25) for k,v in ref.items()},scaled_error=err))
        (ROOT/'results/mi3_direct.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':run()
