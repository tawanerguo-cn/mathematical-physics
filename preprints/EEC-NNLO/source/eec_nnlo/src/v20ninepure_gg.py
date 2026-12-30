"""Second GG calculation with UV-adapted coordinates on the hard sectors."""
import v20rfseven_guard as guard
if __name__=='__main__':guard.install(930)
import ctypes as ct
from v20ninepure import ROOT,WORK,stage,get,name,np,qmc,lru_cache,sys,pgg,subprocess,put
@lru_cache(None)
def bind(wide):
    dll=WORK/f'v20ninepure_gg_{int(wide)}.dll'
    deps=[ROOT/'src'/s for s in ('v20ninepure_gg.cpp','v20puregg.cpp','v20puregg_boost.hpp','v20purespin.hpp')]
    if not dll.exists()or max(p.stat().st_mtime for p in deps)>dll.stat().st_mtime:
        subprocess.run(['g++','-O3','-std=c++17','-shared','-fno-math-errno','-fno-trapping-math',
                        '-march=native','-static',str(deps[0]),'-o',str(dll)]+([]if wide else['-DGG_FAST']),
                       check=True,cwd=WORK)
    f=ct.CDLL(str(dll)).gglog
    dp=np.ctypeslib.ndpointer(dtype='float64',flags='C_CONTIGUOUS')
    f.argtypes=[ct.c_double,ct.c_int,dp,dp,ct.c_double]
    f.restype=None
    return f
def gglog(z,x,wide=False):
    y=np.empty((len(x),4,4))
    bind(wide)(z,len(x),x,y,1.e-40)
    if not np.isfinite(y).all():
        if wide:raise ArithmeticError(('gglog',z))
        return gglog(z,x,True)
    return y
def check(z):
    rng=np.random.default_rng(357118)
    x=rng.uniform(.009,.991,(121,7))
    y=gglog(z,x,True)
    b=(1-z)/5
    L=-np.log(b)
    u=np.exp(-L*(1-x[:,2]))
    v=np.exp(-L*x[:,2]*(1-x[:,3]))
    q=x.copy()
    q[:,2]=(u-b)/(1-b)
    q[:,3]=(v-b)/(1-b)
    b0=pgg.batch(x,tiny=1.e-40,power=2,mode=10,z=z)[:,:2]
    b1=pgg.batch(q,tiny=1.e-40,power=2,mode=10,z=z)[:,2:4]
    b1*=(L**2*x[:,2]*u*v/(1-b)**2)[:,None,None]
    delta=abs(y-np.concatenate([b0,b1],axis=1))/(1+abs(y))
    assert delta.max()<1.e-8,delta.max()
    return float(delta.max())
def replica(z,p,seed):
    def compute():
        x=qmc.Sobol(7,scramble=True,seed=seed)
        S=np.zeros((4,4),np.longdouble)
        row=[];peak=np.zeros((4,4))
        for j in range(0,2**p,2**14):
            data=x.random(2**14)
            data[data==0]=2**-31
            f=gglog(z,data)
            S+=np.sum(f,axis=0,dtype=np.longdouble)
            peak=np.maximum(peak,abs(f).max(axis=0))
            if j+2**14 in (2**(p-2),2**(p-1),2**p):
                row.append((S/(j+2**14)).astype(float).tolist())
        return dict(m=p,seed=seed,rows=row[-1],nested=row,peak=peak.tolist())
    return stage(z,f'gglog_{p}_{seed}',compute)
def combined(z,p,n,seed):
    def compute():
        delta=check(z)
        vals=[replica(z,p,j+seed) for j in range(n)]
        q=np.array([d['nested'] for d in vals])
        t=q.sum(2)
        er=t.std(0,ddof=1)/n**.5
        a=t.mean(0)
        print('gglog',z,'check',delta,'means',a,'se',er,flush=True)
        return dict(m=p,seeds=[d['seed'] for d in vals],mode='gglog',check=delta,local=t.tolist(),
                    nested=a.tolist(),stderr=er.tolist(),estimate=a[-1].tolist())
    return stage(z,f'gglogset_{p}_{n}_{seed}',compute)
if __name__=='__main__':
    for arg in sys.argv[1:]:
        z,p,n,s=arg.split(',')
        combined(float(z),int(p),int(n),int(s))
