"""Independent scrambled replicates with untrimmed tails and normalization checks."""
if __name__=='__main__':
    import v20rfseven_guard as guard
    guard.install(930)
    assert guard.keep
from v20cmex import *
from v20cmex_transfer import exact3,project


def run(seed,n,mode,mix):
    name=WORK/f'v20cmex_{seed}_{n}_{mode}_{mix}.json'
    if name.exists():return read(name)
    start=time.time()
    sob=qmc.Sobol(8,scramble=True,bits=50,seed=seed)
    sums=np.zeros(5,dtype=np.longdouble)
    absolute=np.zeros(3,dtype=np.longdouble)
    sq=np.zeros(3,dtype=np.longdouble)
    tall=np.zeros(3,dtype=np.int64)
    cnt=np.zeros(2,dtype=np.int64)
    replay=[];prefix=[]
    for k in range(0,1<<n,4096):
        x=sob.random(4096)
        a,r,b=points(x,mode,precision=0,mix=mix)
        cnt+=b
        sums[:3]+=np.sum(a,axis=0,dtype=np.longdouble)
        sums[3:]+=np.sum(r[:,8:],axis=0,dtype=np.longdouble)
        absolute+=np.sum(abs(a),axis=0,dtype=np.longdouble)
        sq+=np.sum(a*a,axis=0,dtype=np.longdouble)
        tall+=(abs(a)>10000).sum(0)
        h=np.argmax(np.max(abs(a),axis=1))
        replay.append((float(max(abs(a[h]))),x[h].tolist(),a[h].tolist()))
        size=k+len(x)
        if size>=1<<(n-3)and size&(size-1)==0:prefix.append((sums/size).astype(float).tolist())
    peak,node,value=max(replay)
    checked=points(np.array([node]),mode,precision=2,mix=mix)[0][0]
    diff=float(max(abs(checked-value)))
    row=dict(seed=seed,power=n,mode=mode,mix=mix,prefix=prefix,abs_mean=(absolute/size).astype(float).tolist(),
             rms=np.sqrt(sq/size).astype(float).tolist(),peak=peak,tail_node=node,tail=value,quad=checked.tolist(),
             difference=diff,replays=cnt.tolist(),above_1e4=tall.tolist(),seconds=round(time.time()-start,2))
    save(name,row)
    print(seed,n,mode,np.round(prefix[-1],6),'peak',round(peak),'diff',diff,'replays',cnt,row['seconds'],flush=True)
    return row


def replicates(seed,n,m,mode,mix):
    data=[run(seed+j,n,mode,mix)for j in range(m)]
    y=np.array([x['prefix']for x in data])
    cov=np.cov(y[:,-1,:],rowvar=False,ddof=1)/m
    t=project(32,17)
    E4,E3=it.matching(t['four'],t['tree'],mode)
    means=y.mean(0)
    totals=means[:,:3]+E4+E3
    out=dict(seed=seed,power=n,repetitions=m,mode=mode,mix=mix,results=data,
             columns=['FFF','FFA','FAA','volume','C_volume'],E3=E3.tolist(),E4=E4.tolist(),
             powers=list(range(n-3,n+1)),local_means=means.tolist(),with_transfer=totals.tolist(),
             covariance=cov.tolist(),standard_error=(y.std(0,ddof=1)/np.sqrt(m)).tolist(),
             volume_exact=[1/144,1187/576-5*np.pi**2/24])
    save(RESULTS/f'v20cmex_{seed}_{n}_{m}.json',out)
    print('total',seed,totals[-1],'se',np.sqrt(cov.diagonal()),'volume',means[-1,3:],flush=True)
    return out


if __name__=='__main__':
    for item in sys.argv[1:]:
        seed,n,m,mode,mix=item.split(',')
        replicates(int(seed),int(n),int(m),int(mode),float(mix))
