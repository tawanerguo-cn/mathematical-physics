"""Replicated, cut-free two-angle remainder and checks of the C projector."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(910)
from v20cmlc import *
from scipy.stats import qmc
from v20np5fa_real import cells
from math import factorial
from itertools import combinations
@lru_cache(None)
def charts(fold=True):
    rows=[]
    for c in cells(False,False):
        m,n,k,i,j,t,side=map(int,c[:7])
        if not m<n<k or (t and side):continue
        a=(m,n,k);b=(4-k,4-n,4-m)
        if fold and a>b:continue
        d=c.copy();d[9]=2 if fold and a<b else 1
        rows.append(d)
    return np.array(rows,np.int32)
def trace(c,x,extended=False):
    v=np.empty(15)
    c=np.ascontiguousarray(c,np.int32);x=np.ascontiguousarray(x,float)
    lib(extended).ctrace(c.ctypes.data,x.ctypes.data,v.ctypes.data)
    return v
def check():
    charts0=charts(False)
    points=np.random.default_rng(47667).uniform(.05,.95,(len(charts0),8))
    err=[];tot=[];ref=[];angles=[];gram=[]
    for c,x in zip(charts0,points):
        a=trace(c,x)
        S=np.zeros((5,5));S[np.triu_indices(5,1)]=a[:10]
        S+=S.T
        e=S.sum(1)
        def weight(t,full=True):
            q=S[np.ix_(t,t)]
            y=np.linalg.det(q)/np.prod(e[list(t)])
            if not full:return y
            return 3*y-.75*sum(weight(t+(i,),False)for i in range(5)if i not in t)
        T=tuple(map(int,c[:3]))
        err.append(abs(a[11]-weight(T)))
        tot.append(sum(weight(q)for q in combinations(range(5),3)))
        ref.append(1.5*np.sum(S*(1-S/np.outer(e,e))))
        gram.append(np.linalg.norm(S.diagonal()))
        angles.append(abs(a[14]-np.log(np.prod(S.diagonal(1))/S[0,4])))
    obj=dict(scope='Triplet Gram projection at generic positive invariants',samples=len(err),charts=len(charts()),
             gram=max(err),pair_sum=float(np.max(abs(np.array(tot)-ref))),ln=max(angles))
    print(obj,flush=True)
    assert max(obj['gram'],obj['pair_sum'],obj['ln'])<1e-12
    save('check',obj)
def density(x,mode=0,pr=2.3,px=2.4,tail=1.6,tiny=1e-26,extended=False,d=None):
    d=charts()if d is None else np.ascontiguousarray(d,np.int32)
    x=np.ascontiguousarray(x,float)
    y=np.zeros((len(x),16,5))
    assert x.shape[1]==8
    lib(extended).cbulk(d.ctypes.data,len(d),len(x),x.ctypes.data,y.ctypes.data,tiny,pr,px,tail,mode)
    return y
def mult(d):return np.array([d**k/factorial(k)for k in range(4,-1,-1)])
def base(key='16_18_14_0_0'):
    return np.array(load('v20cmlc_four_'+key)['sum'])
def sample(n,seed,mode=0,**kw):
    x=qmc.Sobol(8,scramble=True,seed=seed).random_base2(n)
    start=time.perf_counter()
    y=density(x,mode=mode,**kw)
    assert np.isfinite(y).all()
    w=y.sum(1)
    total=w.mean(0)
    if mode&32:
        assert mode&12
        total[3:]+=load('v20cmlc_soft')['grids'][-1]['sum']
    p=total+base()
    M=w@mult(18)
    idx=np.unique(np.r_[abs(w).argmax(0),abs(M).argmax(),abs(y[:,:,4]).argmax(0)])
    row=dict(n=n,seed=seed,mode=mode,params=kw,seconds=time.perf_counter()-start,bulk=total.tolist(),
             split=y.mean(0).tolist(),cov=np.cov(w.T).tolist(),prefix=[w[:len(w)//2**k].mean(0).tolist()for k in range(1,4)],
             scale18=float(p@mult(18)),peak=(w[idx]/len(w)).tolist(),points=x[idx].tolist())
    print('nodes',2**n,'seed',seed,'mode',mode,'sec',round(row['seconds'],2),'series',p[2:].round(3),
          'std',w.std(0)[2:].round(2),'max',np.round(abs(w).max(0)[2:]/len(w),3),
          'shift18',np.round([p@mult(18),M.std(),abs(M).max()/len(M)],2),flush=True)
    save(f'bulk_{mode}_{seed}',row)
    return row
if __name__=='__main__':
    for cmd in sys.argv[1:]:
        if cmd=='check':check()
        else:
            n,seed,m,count=map(int,cmd.split(','))
            for j in range(count):sample(n,seed+j,m)

