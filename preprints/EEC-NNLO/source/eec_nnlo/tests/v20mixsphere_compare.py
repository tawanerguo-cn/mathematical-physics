"""Compare equal-size angular blocks on fixed external data. No exterior-error claim."""
from v20mixsphere import *
from scipy.stats import qmc
def qblock(a,n,seed):
    hlist=[*np.flatnonzero(a[3:]<a[0]),3]
    s=qmc.Sobol(3,seed=seed).random_base2(n)
    t=s[:,0]
    p=0.
    for h in hlist:
        x=np.c_[np.full(len(s),h),s]
        x[:,1]=t*t
        b=local(a,x)
        x[:,1]=0
        c=local(a,x)
        p+=np.mean(4*(b[:,0]-c[:,0])/t+c[:,0]*c[:,1])
    return p
def finite(a,n,mode):
    t=integral(a,n,2*n,method=mode)
    return float(t[:,1:].sum())
def run():
    out=[]
    for z,Z,u in examples()[:4]:
        a=arg(z,Z,u)
        raw=[qblock(a,10,15708+j)for j in range(8)]
        fine=finite(a,28,1);alt=finite(a,31,2);coarse=finite(a,8,1)
        rms=np.sqrt(np.mean((np.asarray(raw)-fine)**2))
        d=dict(z=z,Z=Z,u=u,scrambles=raw,qmc_rms=rms,grid8=coarse,grid28=fine,grid31=alt,
               discrepancy8=coarse-fine,discrepancy31=alt-fine,calls_per_ring=[2048,2304])
        print(z,Z,rms,coarse-fine,alt-fine,flush=True)
        out.append(d)
    (ROOT/'results/v20mixsphere_compare.json').write_text(json.dumps(out,indent=1,allow_nan=False)+'\n',encoding='utf8')
if __name__=='__main__': run()
