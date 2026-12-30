from v20cmpure import *
from scipy.stats import qmc
@lru_cache(None)
def bind():
    DIR.mkdir(exist_ok=True,parents=True)
    h=[ROOT/'src'/f for f in ('v20cmpure_conn.cpp','v20cmpure.cpp','v20purespin.hpp','v20purespin_reference.hpp')]
    stamp=sha256(b''.join(f.read_bytes()for f in h)).hexdigest()[:12]
    dll=DIR/(stamp+('.dll'if os.name=='nt'else'.so'))
    if not dll.exists():
        subprocess.run(['g++','-O3','-std=c++17','-march=native','-fno-math-errno','-fno-trapping-math',
            '-shared',str(h[0]),'-o',str(dll)]+(['-static-libgcc','-static-libstdc++']if os.name=='nt'else['-fPIC']),check=True,cwd=DIR)
    t=ct.CDLL(str(dll))
    dp=np.ctypeslib.ndpointer(dtype='float64',flags='C_CONTIGUOUS')
    t.batch.argtypes=[ct.c_int,dp,dp,ct.c_int,ct.c_double,ct.c_double,ct.c_int]
    t.check.argtypes=[ct.c_int,dp,dp,ct.c_int]
    t.batch.restype=t.check.restype=None
    return t
def point(x,prec=0):
    x=np.ascontiguousarray(x,dtype=float).reshape(-1,8)
    v=np.zeros((len(x),4))
    bind().check(len(x),x,v,prec)
    return v
def batch(x,mode=0,p=2,q=2,prec=0):
    x=np.ascontiguousarray(x,dtype=float).reshape(-1,8)
    v=np.empty((len(x),6))
    bind().batch(len(x),x,v,mode,p,q,prec)
    assert np.isfinite(v).all()
    return v
def diagnose():
    a=np.array([.18,.12,.27,.13,.18,.41,.37,1.73])
    for i in [[0],[0,1],[0,4],[0,3],[0,1,4],[0,1,3,4],[0,1,2]]:
        x=np.tile(a,(5,1))
        x[:,i]*=np.logspace(0,-24,5)[:,None]
        print(i,point(x,1)[-1],np.round(np.log10(1e-30+abs(point(x,1)[:,-1])),3))
def pilot(m=12,seed=9173,mode=0,p=2,q=2):
    x=qmc.Sobol(8,scramble=True,seed=seed).random_base2(m)
    t=time.monotonic();y=batch(x,mode,p,q);v=y.sum(1)
    j=np.argmax(abs(v))
    print('run',m,seed,mode,p,q,round(time.monotonic()-t,2))
    print(y.mean(0),v.mean(),v.std()/len(v)**.5,np.mean(abs(v)),v[j],x[j],flush=True)
def reps(m,rep=8,start=9173,mode=3,p=2.,q=2.,batch_m=13):
    name=f'raw_{mode}_{p}_{q}_{m}_{start}'
    H=[];bench=time.monotonic()
    for seed in range(start,start+rep):
        seq=qmc.Sobol(8,scramble=True,seed=seed)
        k=min(m,batch_m)
        b=np.zeros(6);z=0;a=0;peak=0;spot=[]
        for j in range(1<<(m-k)):
            x=seq.random(1<<k)
            y=batch(x,mode,p,q)
            b+=y.sum(0);s=y.sum(1)
            z+=s@s;a+=abs(s).sum()
            i=np.argmax(abs(s))
            if abs(s[i])>peak:peak=abs(s[i]);spot=x[i].tolist()
        vals=b/2**m
        H.append(dict(seed=seed,mean=vals.tolist(),total=float(vals.sum()),second=float(z/2**m),
                      absolute=float(a/2**m),peak=peak,spot=spot))
        R=np.array([h['total']for h in H])
        meta=dict(m=m,mode=mode,p=p,q=q,replicas=H,average=float(R.mean()),se=float(np.std(R,ddof=1)/len(R)**.5)if len(R)>1 else None,seconds=time.monotonic()-bench)
        save(name,meta)
        print(name,seed,round(R[-1],5),meta['average'],meta['se'],round(meta['seconds'],2),flush=True)
    return meta
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
    diagnose()
    for m in range(4):pilot(mode=m)

