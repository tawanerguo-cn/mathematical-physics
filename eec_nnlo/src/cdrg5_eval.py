"""Apply the exact sparse CDR rows to pointwise invariants with original poles."""
from cdrg5 import *
import numpy as np
import pure5_bg as bg
from cdrg5_probe import batch,transverse,projection
from abel5 import compute as abelian

def numeric(s,D,J=None):
    """Batch of shape (n,10) or (10,). Return two arrays raw and ghosts.
    J=None retains every original denominator; not defined at a soft/collinear singularity.
    """
    s=np.asarray(s,dtype=np.longdouble)
    if s.ndim==1:s=s[None,:]
    data=s[:,maps()].transpose(2,0,1).reshape(10,-1)
    def G(m):
        t=sum(data[k] for k,(i,j) in enumerate(pairs) if m&(1<<i) and m&(1<<j))
        if J is None:
            if np.any(t<=0):raise ValueError('positive denominator required')
            return 1/t
        return sum((1-t)**j for j in range(J))
    props={m:G(m) for m in range(1,31) if m.bit_count()>=2}
    out={tag:np.zeros((3,data.shape[1]),np.longdouble) for tag in ('raw','ghost')}
    with gzip.open(PACK,'rt') as f:
        mono=np.array([prod(data[i]**e for i,e in enumerate(h) if e) for h in json.loads(next(f))])
        for line in f:
            tag,w,d,n,q=json.loads(line)
            idx,c=np.array(q,dtype=np.int64).T
            v=(c@mono[idx])*D**n*prod(props[m] for m in d)
            for i,h in enumerate(w):
                if h:out[tag][i]+=h*v
    return tuple(m.reshape(3,len(s),6).sum(axis=-1).T/NORM for m in out.values())

def exact(s,D=4,J=None):
    """All operations over Q including before summing diagrams. For small test inputs."""
    D=F(D)
    data=[tuple(F(s[i]) for i in pi) for pi in maps()]
    @lru_cache(None)
    def G(m,i):
        t=mass(m)(*data[i])
        if J is None:return 1/t
        return sum((1-t)**j for j in range(J))
    out={tag:[F(0) for _ in range(3)] for tag in ('raw','ghost')}
    for tag,w,d,n,q in packed():
        v=D**n*sum(q(*s0)*prod(G(m,i) for m in d) for i,s0 in enumerate(data))
        for i,h in enumerate(w):out[tag][i]+=h*v
    return tuple(tuple(x/NORM for x in o) for o in out.values())

def momenta(seed,D):
    if D==4:return bg.sample(seed)
    rng=np.random.default_rng(seed)
    p=rng.normal(size=(5,D))
    p[4,1:]=-p[:4,1:].sum(axis=0)
    p[:,0]=np.linalg.norm(p[:,1:],axis=1)
    return p/p[:,0].sum()
def sij(p):
    g=np.array([1]+[-1]*(p.shape[1]-1))
    return np.array([2*(p[i]*g)@p[j] for i,j in pairs])
def projected(p,J):
    x,y=batch(p,J)
    c=np.array([1,1,-1,-1])
    return x,-np.einsum('i,j,ijc->c',c,c,y)
def rel(a,b):
    return float(np.max(abs(a-b)/(1+abs(b))))
def col(a):return np.asarray(a,float).tolist()

def run():
    t=time.time();report={}
    for D,seeds in [(4,range(10,22)),(6,[10,12,20]),(8,[12])]:
        ps=[momenta(i,D) for i in seeds]
        inv=np.array([sij(p) for p in ps])
        eval0=numeric(inv,D)
        raw1,g1=regulated(D,1)
        tests=[]
        for i,(seed,p) in enumerate(zip(seeds,ps)):
            def val(q):
                c=q(*(F(int(s*10**18),10**18) for s in inv[i]))
                return int(c.p)/int(c.q)
            u,v=eval0[0][i],eval0[1][i]
            r,h=projected(p,None)
            s,w=projected(p,1)
            J1=np.array([val(q) for q in raw1+g1])
            physical=projection(bg.gram(p,ward=False)[0]) if D==4 else transverse(p)
            check=abelian(list(map(np.longdouble,inv[i])),D)/192
            errors=dict(physical=rel(u+v,physical),raw=rel(u,r),ghost=rel(v,h),J1=rel(J1,np.r_[s,w]),
                        FFF=rel(u[0]+v[0],check))
            tests.append(dict(seed=seed,s=col(inv[i]),raw=col(u),ghost=col(v),physical=col(physical),
                              J1_raw=col(J1[:3]),J1_ghost=col(J1[3:]),errors=errors))
        summary={k:max(t['errors'][k] for t in tests) for k in errors}
        print('dimension',D,'dt',time.time()-t,'max',summary,flush=True)
        report[str(D)]=dict(max_scaled_error=summary,tests=tests)
        (BASE/'cdrg5_eval.json').write_text(json.dumps(report,indent=2)+'\n')
        assert max(summary.values())<1.e-9

if __name__=='__main__':run()
