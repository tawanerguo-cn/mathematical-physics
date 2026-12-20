from v9a_build import ROOT,WORK
import numpy as np,ctypes as ct,time,sys,json,gzip
from scipy.stats import qmc
def lib(mode,tag,win=0):return ct.CDLL(str(WORK/f'a{mode}_{tag}_{win}.so'))
def sample(x,mode,tag,win=0,cut=1.e-10):
    y=np.zeros((len(x),18))
    lib(mode,tag,win).run(len(x),ct.c_void_p(x.ctypes.data),ct.c_void_p(y.ctypes.data),ct.c_double(cut))
    return y
def draws(seed,power):return qmc.Sobol(9,seed=seed,bits=52).random_base2(power)
def test(mode,tag,power,count,win=0):
    for seed in range(9010,9010+count):
        t=time.monotonic();x=draws(seed,power);y=sample(x,mode,tag,win)
        print(mode,tag,seed,'time',round(time.monotonic()-t,2),'vol',y[:,8].mean(),'frac',np.mean(y[:,6]!=0),'cnt',np.mean(y[:,7]),flush=True)
        for m in (y[:,0]>1.e-6,y[:,0]<=1.e-6):
            a=y[m,6]/len(y);print('avg',round(a.sum(),4),'err',round(np.linalg.norm(a),4),'peak',round(abs(a).max(),4),'origin err',round(np.linalg.norm(y[m,3]/len(y)),4),flush=True)
if __name__=='__main__' and sys.argv[1]=='test':test(*map(int,sys.argv[2:]))
def guard(x,y,tag):
    from v9a_density import correct
    for u in np.flatnonzero(~np.isfinite(y).all(1)):
        correct(x[u],y[u],lib(16,tag),tag)
    return y
def run(tag,seed,power=16):
    t=time.monotonic()
    x=draws(seed,power);N=len(x)
    y=sample(x,8,tag)
    ok=np.isfinite(y).all(1)
    hi=lambda v,k:np.argsort(-abs(v))[:k]
    mask=(~ok)|(abs(y[:,6])>.02*N)
    mask[hi(y[:,5],32)]=True
    mask[hi(y[:,3],32)]=True
    for j in [6,7,8,9,10]:
        mask[hi(y[:,6]*(y[:,0]<=10.**(1-j)),12)]=True
    ii=np.flatnonzero(mask)
    z=sample(x[ii],10,tag)
    extra=ii[np.flatnonzero(~np.isfinite(z).all(1))].tolist()
    guard(x[ii],z,tag)
    assert np.isfinite(z).all()
    delta=(z[:,6]-np.nan_to_num(y[ii,6],nan=0.,posinf=0.,neginf=0.))/N
    y[ii]=z
    jj=np.unique(np.r_[hi(delta,5),hi(z[:,6],6),hi(z[:,5],3),hi(z[:,3],3)])
    q=sample(x[ii[jj]],16,tag)
    guard(x[ii[jj]],q,tag)
    assert np.isfinite(q).all()
    diff=(q[:,6]-z[jj,6])/N
    y[ii[jj]]=q
    a=y[:,6]/N;v=y[:,3]/N
    ms=[y[:,0]>1.e-6]+[(y[:,0]>10.**(-j))&(y[:,0]<=10.**(1-j))for j in [7,8,9,10]]+[np.ones(N,bool)]
    def stats(u,m):
        return list(map(float,[u[m].sum(),(u[m]**2).sum(),np.max(abs(u[m])),np.abs(u[m]).sum()]))
    rec=dict(seed=seed,tag=tag,power=power,ext=len(ii),quad=len(jj),nonfinite=int((~ok).sum()),
       l1_delta=float(abs(delta).sum()),l1_quad=float(abs(diff).sum()),peak_index=int(np.argmax(abs(a))),
       orbit=[stats(a,m)for m in ms],original=[stats(v,m)for m in ms],
       phase=[float(y[m,8].sum()/N) for m in ms],
       count=np.bincount(y[:,7].astype(int),minlength=5).tolist())
    if extra:rec["density_replay"]=extra
    (WORK/f's{seed}.json').write_text(json.dumps(rec,allow_nan=False)+'\n')
    print(seed,round(time.monotonic()-t,2),len(ii),len(jj),round(a.sum(),4),round(np.linalg.norm(a),3),np.round([abs(a).max(),abs(delta).sum(),abs(diff).sum()],6),flush=True)
if __name__=='__main__' and sys.argv[1]=='run':
    tag,start,count,power=map(int,sys.argv[2:])
    for seed in range(start,start+count):run(tag,seed,power)
