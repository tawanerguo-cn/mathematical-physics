"""Paired precision sampling. No use of external physical targets."""
from v8b_build import ROOT, WORK
from scipy.stats import qmc
import numpy as np,ctypes as ct,time,sys,json,gzip,csv
def points(n,seed,power):
    return qmc.Sobol(d=3*n-6,seed=seed,bits=52).random_base2(power)
def run(n,mode,x,lo=6,hi=8):
    f=ct.CDLL(str(WORK/f'k{n}_{mode}.so')).run
    y=np.zeros((len(x),13))
    f(ct.c_int(len(x)),ct.c_void_p(x.ctypes.data),ct.c_void_p(y.ctypes.data),ct.c_int(lo),ct.c_int(hi))
    return y
def test(n,power,seed):
    x=points(n,seed,power)
    for mode in (10,16):
        t=time.monotonic()
        y=run(n,mode,x)
        print(n,power,seed,mode,round(time.monotonic()-t,2),y[:,3].mean(),abs(y[:,3]).max()/len(y),np.count_nonzero(y[:,3]),flush=True)
        if mode==10:r=y
    d=(y-r)[:,3:]/len(x)
    print('diff in 1',np.abs(d).sum(0),'std',np.linalg.norm(d,axis=0),flush=True)
if __name__=='__main__':
    if sys.argv[1]=='test':test(*map(int,sys.argv[2:]))
scale=np.r_[1.,[v*(1-v) for v in (.01,.05,.10,.25,.50,.75,.90,.95,.99)]]
def sim(n,seed,power):
    t=time.monotonic()
    x=points(n,seed,power);N=len(x)
    y=run(n,10,x);a=y[:,3:]/N
    assert np.isfinite(a).all()
    mask=[y[:,0]>1.e-7,y[:,0]<=1.e-7,np.ones(N,bool)]
    score=np.max(abs(a*scale),axis=1)
    if n==4:
        p=np.zeros(N)
        for pair in [0,1,2]:
            for j,m in enumerate(mask[:2]):
                k=np.flatnonzero(m&(y[:,1]==pair)&(y[:,2]!=0))
                p[k]=([5,2,4] if j==0 else [14,3,10])[pair]/len(k)
                p[k[score[k].argsort()[-4:]]]=1
                p[k[abs(a[k,0]).argsort()[-3:]]]=1
        p[score>.03]=1.
    else:
        p=np.zeros(N)
        for m in mask[:2]:
            k=np.flatnonzero(m&(y[:,2]!=0))
            p[k]=5/len(k)
            p[k[score[k].argsort()[-4:]]]=1
            p[k[abs(a[k,0]).argsort()[-4:]]]=1
    r=np.random.default_rng(seed+15983)
    index=np.flatnonzero(r.random(N)<p)
    z=run(n,16,x[index])
    assert np.isfinite(z).all()
    delta=np.zeros_like(a)
    delta[index]=(z[:,3:]-y[index,3:])/N/p[index,None]
    w=a+delta
    rec=dict(seed=seed,power=power,n=n,quad=len(index))
    for label,u in [('raw',a),('delta',delta),('absdelta',abs(delta)),('value',w)]:
        rec[label]=[u[m].sum(0).tolist() for m in mask]
    rec['peak']=[np.max(abs(w[m]),axis=0).tolist() for m in mask]
    rec['volume']=[float(y[m,2].sum()/N) for m in mask]
    if n==4:
        rec['pairs']=[[float(w[m&(y[:,1]==i),0].sum()) for i in range(3)] for m in mask]
    print(n,seed,'time',round(time.monotonic()-t,2),'quad',len(index),'mean',np.array(rec['value'])[:,0],'max',abs(w[:,0]).max(),'delta',abs(delta[:,0]).sum(),flush=True)
    (WORK/f'b{n}_{seed}.json').write_text(json.dumps(rec,allow_nan=False)+'\n')
if __name__=='__main__' and sys.argv[1]=='run':
    n,start,count,power=map(int,sys.argv[2:])
    for seed in range(start,start+count):sim(n,seed,power)
