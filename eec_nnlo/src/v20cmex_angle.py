"""Test the angle-dependent variable transformation against the direct moment."""
if __name__=='__main__':
    import v20rfseven_guard as guard
    guard.install(930)
    assert guard.keep
from v20cmex_run import *


def test(seed=333120,n=16,m=6,mode=7304,mix=.625):
    data=[]
    for j in range(m):
        f=WORK/f'angle_{seed+j}_{n}_{mode}_{mix}.json'
        if not f.exists():
            rng=qmc.Sobol(9,scramble=True,bits=50,seed=seed+j)
            start=time.time()
            sums=np.zeros((2,3),dtype=np.longdouble)
            high=np.zeros((2,3));rep=np.zeros((2,2),dtype=np.int64)
            for _ in range(1<<(n-11)):
                x=rng.random(2048)
                for h,pts in enumerate((x[:,:8],x)):
                    a,r,cnt=points(pts,mode,mix=mix)
                    sums[h]+=a.sum(axis=0,dtype=np.longdouble)
                    high[h]=np.maximum(high[h],np.max(abs(a),axis=0))
                    rep[h]+=cnt
            row=dict(seed=seed+j,means=(sums/2**n).astype(float).tolist(),peak=high.tolist(),
                     replays=rep.tolist(),seconds=time.time()-start)
            save(f,row)
            print(seed+j,row['means'],row['seconds'],flush=True)
        data.append(read(f))
    e=project(32,17)
    E=sum(it.matching(e['four'],e['tree'],mode))
    h=np.array([r['means']for r in data])+E
    d=h[:,1,:]-h[:,0,:]
    out=dict(seed=seed,power=n,count=m,mode=mode,mix=mix,order=['direct','angular_projection'],
             replicas=data,with_transfer=h.mean(0).tolist(),se=(h.std(0,ddof=1)/m**.5).tolist(),
             difference=d.mean(0).tolist(),difference_se=(d.std(0,ddof=1)/m**.5).tolist())
    save(RESULTS/f'v20cmex_angle_{seed}_{n}_{m}.json',out)
    print('moments',out['with_transfer'],out['difference'],out['difference_se'],flush=True)
    return out


if __name__=='__main__':test(*map(int,sys.argv[1:]))
