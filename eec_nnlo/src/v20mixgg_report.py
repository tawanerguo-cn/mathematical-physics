"""Per-shift checkpoints and independent-scramble standard errors for mixed GG."""
from v20mixgg import batch,soft_base,qmc,ROOT,np,json,time

def summary(Tab):
    arr=np.array([r['raw']for r in Tab['runs']])
    soft,g=soft_base(Tab['config']['z'])
    def stats(x):
        avg=x.mean(0).tolist()
        sem=(x.std(0,ddof=1)/(len(x)**.5)).tolist()if len(x)>1 else None
        return {'mean':avg,'stderr':sem}
    ga=arr[:,:4].sum(1)
    ij=np.tile(soft,(len(arr),1))
    ij[:,3]+=arr[:,4,3]
    return {'gamma_i':stats(ga),'ij':stats(ij),'total':stats(ga+ij),
            'ij_soft':soft.tolist(),'ij_soft_crosscheck':dict(stats(arr[:,4,:3]),expected=g.tolist())}

def run(m=18,n=8,seed=542671,mode=443,z=.5,tiny=1e-30,power=2,order=(2,1,5,0,3,6,4)):
    config=dict(m=m,seed=seed,mode=mode,z=z,tiny=tiny,power=power,order=list(order))
    f=ROOT/'results'/f'v20mixgg_{z}_{m}_{seed}_{mode}.json'
    tab=json.loads(f.read_text(encoding='utf8'))if f.exists()else dict(config=config,runs=[])
    assert tab['config']==config
    for j in range(len(tab['runs']),n):
        begin=time.perf_counter()
        q=qmc.Sobol(7,scramble=True,seed=seed+j)
        r=np.zeros((5,4))
        worst=np.zeros(2)
        for _ in range(1<<max(0,m-14)):
            u=q.random(1<<min(m,14))[:,order]
            # The 30-bit Sobol generator can return zero with probability 2^-30.
            # In the first cell use the midpoint to keep the log coordinates open.
            u[u==0]=2.**-31
            y=batch(u,z,tiny,power,mode)
            r+=y.sum(0)
            worst=np.maximum(worst,[np.abs(y[:,:4,3].sum(1)).max(),np.abs(y[:,4,3]).max()])
        tab['runs'].append(dict(seed=seed+j,raw=(r/(1<<m)).tolist(),max_node=worst.tolist(),seconds=time.perf_counter()-begin))
        tab['estimate']=summary(tab)
        tmp=f.with_suffix('.part')
        tmp.write_text(json.dumps(tab,indent=1,allow_nan=False)+'\n',encoding='utf8')
        tmp.replace(f)
        print(j+1,tab['estimate']['total'],round(tab['runs'][-1]['seconds'],2),flush=True)
    return tab
if __name__=='__main__':
    import sys
    run(*[float(x)if '.'in x else int(x)for x in sys.argv[1:]])
