"""Precision replay and per-replica shell decomposition. No sample is dropped."""
from v7a_scan import WORK,ROOT,ct,np,qmc
import sys,json,csv
def replay(mode,x):
    lib=ct.CDLL(str(WORK/('a'+str(mode%100)+['','_tail','_soft'][mode//100]+'.so')))
    y=np.zeros((len(x),12))
    lib.run(len(x),ct.c_void_p(x.ctypes.data),ct.c_void_p(y.ctypes.data),ct.c_double(1e-10))
    return y
def one(mode,seed,pow2=16):
    y=np.load(WORK/f'y{mode}_{seed}_{pow2}.npy')
    N=len(y);w=y[:,2]/N
    bad=~np.isfinite(y).all(axis=1)
    # Includes every nonfinite point and weighted peaks, plus an independent
    # check on the largest real amplitudes and the extreme low-cut tail.
    ids=np.unique(np.r_[np.where(bad|(abs(w)>.035))[0], np.argsort(-abs(y[:,5]))[:15],
              np.argsort(-abs(w)*(y[:,0]<1e-9))[:10]])
    x=qmc.Sobol(d=9,seed=seed).random_base2(pow2)[ids]
    mid=replay(mode+2,x)
    hi=replay(mode+8,x)
    assert np.isfinite(hi).all()
    d=np.nan_to_num((hi[:,2]-y[ids,2])/N,nan=0.)
    j=np.argmax(abs(d))
    item=dict(mode=mode,seed=seed,power=pow2,quad=len(ids),nonfinite=int(bad.sum()),max_change=float(d[j]),
              index=int(ids[j]),max_change10=float(np.max(abs(hi[:,2]-mid[:,2]))/N),
              correction_l1=float(abs(d).sum()),correction_l1_10=float(abs(hi[:,2]-mid[:,2]).sum()/N))
    y[ids]=hi
    assert np.isfinite(y).all()
    m,w,old,eg,edge,z=y[:,[0,2,4,7,9,10]].T
    w=w/N;old=old/N
    item.update(volume=float(y[:,1].mean()),peak=float(abs(w).max()),rows=[])
    for k in range(2,11):
        a=(m>10.**-k)&(m<=10.**(1-k) if k>2 else m<=1.)
        def total(f):return float(w[a&f].sum())
        item['rows'].append([k,float(w[a].sum()),float(old[a].sum()),float(np.max(abs(w[a]),initial=0)),
                             total((edge>=30)&(eg<.01)),total((edge>=30)&(eg>=.01)),total(edge<30)])
    return item
def batch(mode,start,count):
    with (WORK/f'table_{mode}_{start}.jsonl').open('w') as f:
        rows=[]
        for seed in range(start,start+count):
            item=one(mode,seed)
            f.write(json.dumps(item)+'\n');f.flush()
            rows.append(np.asarray(item['rows'])[:,1])
            a=np.array(rows).cumsum(1)
            print(seed,item['quad'],round(item['max_change'],4),'avg',a.mean(0).round(3),'se',(a.std(0)/max(1,len(rows)-1)**.5).round(3),flush=True)
if __name__=='__main__':batch(*map(int,sys.argv[1:]))
