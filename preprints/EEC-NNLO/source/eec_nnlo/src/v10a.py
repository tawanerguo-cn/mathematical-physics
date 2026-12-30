from v10a_build import ROOT,WORK
from v9a import np,ct,time,sys,json,gzip,draws
from functools import lru_cache
@lru_cache(None)
def lib(mode,tag):
    return ct.CDLL(str(WORK/f'a{mode}_{tag}_0.so'))
def sample(x,mode,tag,cut=1.e-10):
    x=np.ascontiguousarray(x)
    y=np.zeros((len(x),18))
    lib(mode,tag).run(len(x),ct.c_void_p(x.ctypes.data),ct.c_void_p(y.ctypes.data),ct.c_double(cut))
    return y
if __name__=='__main__' and sys.argv[1]=='test':
    for j in (0,3):
        x=draws(10100+j,14)
        t=time.monotonic()
        y=sample(x,10,j)
        print(time.monotonic()-t,np.nanmax(abs(y[:,[6,9,10,11]]),axis=0)/len(x),np.nanmean(y,axis=0),np.flatnonzero(y[:,12]),flush=True)

def fallback(x,y,tag):
    from v9a_density import density
    from mpmath import mp
    bad=np.flatnonzero(~np.isfinite(y).all(1))
    for i in bad:
        point=x[i]
        p=np.zeros((4,5,4),np.longdouble);w=np.zeros((4,2),np.longdouble)
        n=lib(16,tag).replay_legs(*[ct.c_void_p(a.ctypes.data) for a in [point,p,w]])
        with mp.workdps(65):
            d=np.array([density(v,tag) for v in p[:n]])
        from v9a import lib as oldlib
        p0=p.copy();w0=w.copy()
        oldlib(16,tag).replay_legs(*[ct.c_void_p(a.ctypes.data) for a in [point,p0,w0]])
        assert y[i,12]==0 and np.max(abs(p0-p))<1.e-12
        y[i,2:12]=[1/d[0],w[0,0]/d[0],d[0],w[0,1]/d[0],w[:n,0].sum()/d.sum(),n,n/d.sum(),0,(w[:,0]-w0[:,0]).sum()/d.sum(),0]
    return bad

def run(desc):
    tag,seed,power=desc
    path=WORK/f's{seed}.json'
    if path.exists():return
    t=time.monotonic()
    x=draws(seed,power);N=len(x)
    y=sample(x,8,tag)
    hi=lambda a,k:np.argpartition(-abs(a),k)[:k]
    ok=np.isfinite(y).all(1)
    mask=(~ok)|(abs(y[:,6])>.02*N)|(y[:,12]>0)
    for j in [5,3,10,11]:mask[hi(y[:,j],32)]=True
    for j in [6,7,8,9,10]:mask[hi(y[:,6]*(y[:,0]<=10.**(1-j)),12)]=True
    ii=np.flatnonzero(mask);z=sample(x[ii],10,tag)
    bad=fallback(x[ii],z,tag)
    assert np.isfinite(z).all(),(seed,ii[~np.isfinite(z).all(1)])
    delta=(z[:,6]-np.nan_to_num(y[ii,6],nan=0.,posinf=0.,neginf=0.))/N
    y[ii]=z
    jj=np.unique(np.r_[hi(delta,6),hi(z[:,6],12),hi(z[:,5],4),hi(z[:,9],4),hi(z[:,10],4),hi(z[:,11],4)])
    q=sample(x[ii[jj]],16,tag)
    fallback(x[ii[jj]],q,tag)
    assert np.isfinite(q).all()
    diff=(q[:,6]-z[jj,6])/N
    y[ii[jj]]=q
    a=y[:,6]/N;u=y[:,9]/N;v=y[:,10]/N
    def stats(o):return [float(o.sum()),float(np.linalg.norm(o)),float(abs(o).max()),int(abs(o).argmax())]
    rec=dict(seed=seed,tag=tag,power=power,ext=len(ii),quad=len(jj),nonfinite=int((~ok).sum()),
       l1_delta=float(abs(delta).sum()),l1_quad=float(abs(diff).sum()),phase=float(y[:,8].mean()),
       nsoft=int(y[:,12].sum()),nspin=int(np.sum(y[:,10]!=0)),check=float(y[:,11].mean()),
       corrected=stats(a),old=stats(a-u-v),spin=stats(v),soft=stats(u),broad=stats(a-u),baseline=stats(y[:,3]/N))
    if len(bad):rec['density_replay']=ii[bad].tolist()
    path.write_text(json.dumps(rec,allow_nan=False)+'\n')
    print(seed,round(time.monotonic()-t,2),len(ii),len(jj),round(a.sum(),4),round(np.linalg.norm(a),3),np.round([abs(u).max(),abs(v).max(),abs(diff).sum()],6),rec['check'],flush=True)
if __name__=='__main__' and sys.argv[1]=='run':
    from multiprocessing import Pool
    count=int(sys.argv[2]);threads=int(sys.argv[3])
    with Pool(threads) as pool:
        pool.map(run,[(tag,10100+100*tag+i,16) for i in range(count)for tag in (0,3)],chunksize=1)
