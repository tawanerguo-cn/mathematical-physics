"""Interior at nu=0 after all C-weighted faces have been removed."""
from v20cmmix_real import *
def direct(x,p=(2.2,)*4+(2,)*8,mode=0,tiny=1e-26,prec=False):
    x=np.ascontiguousarray(x,dtype=np.float64).reshape(-1,8)
    p=np.ascontiguousarray(p,dtype=np.float64).reshape(12)
    y=np.empty(len(x))
    lib(prec).interior(len(x),x,y,p,tiny,mode)
    if not np.isfinite(y).all():raise ArithmeticError(x[~np.isfinite(y)])
    return y
def test(n=9):
    x=qmc.Sobol(8,scramble=True,seed=17231).random_base2(n)
    v=x.copy();v[:,7]*=.5
    for prec in [False,True]:
        b=batch(v,power=2.2,mode=1,prec=prec)[:,2,-1]
        a=direct(x,prec=prec)
        err=abs(a-b)/(1+abs(b))
        print(np.quantile(err,[.5,.95,.999,1]),a[np.argmax(err)],b[np.argmax(err)],flush=True)
def compute(n,k,seed,mode,p,tiny=1e-26,prec=False):
    label=f'v20cmmix_I_{n}_{seed}_{mode}'
    cfg=dict(n=n,seed=seed,p=list(p),mode=mode,tiny=tiny,prec=prec)
    tab=read(label)if (ROOT/'results'/(label+'.json')).is_file()else dict(config=cfg,rows=[])
    assert tab['config']==cfg
    for j in range(len(tab['rows']),k):
        start=time.perf_counter()
        g=qmc.Sobol(8,scramble=True,seed=seed+j)
        total=0;peak=0;sm2=0;sm=0
        for s in range(1<<max(0,n-13)):
            x=g.random(1<<min(n,13));x[x==0]=2.**-31

            y=direct(x,p,mode,tiny,prec)/(1<<n)
            total+=y.sum();sm2+=y@y;sm+=np.sum(abs(y))
            h=np.argmax(abs(y))
            if abs(y[h])>abs(peak):peak=y[h];worst=x[h]
        v=direct([worst],p,mode,1e-34,True)[0]/(1<<n)
        d=dict(seed=seed+j,value=total,peak=peak,worst=worst.tolist(),peak_recheck=v,
               naive_error=np.sqrt(sm2-total*total/(1<<n)),l1=sm,seconds=time.perf_counter()-start)
        tab['rows'].append(d)
        a=np.array([e['value']for e in tab['rows']])
        tab['mean']=a.mean();tab['se']=a.std(ddof=1)/np.sqrt(j+1)if j else None
        print(n,j,round(d['seconds'],2),np.round([total,peak,sm,d['naive_error'],a.mean(),tab['se']or 0],4),np.round(worst,3),flush=True)
        save(label,tab)
    return tab
p0=[2,2,3,1.8,2.5,2.5,1.5,1.5,1.4,1.7,1.3,1.3]
if __name__=='__main__':
    if len(sys.argv)==1:test()
    else:compute(*map(int,sys.argv[1:5]),p=list(map(float,sys.argv[5:]))or p0)
