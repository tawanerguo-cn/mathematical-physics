"""Replay peaks of joint windows and archive within-seed covariance."""
from v7a_windows import *
def replay(group,seed,pow2=16):
    y=np.load(WORK/f'windows_{group}_{seed}_{pow2}.npy')
    N=len(y);w=y[:,2:]/N
    mask=~np.isfinite(y).all(1)
    # Real-amplitude diagnostic peaks, the top 24 points per observable
    # and all entries above the scalar replay threshold.
    ids=np.unique(np.r_[np.flatnonzero(mask|(abs(w[:,0])>.035)),
                np.argsort(-abs(y[:,1]))[:15],
                np.argsort(-abs(w),axis=0)[:24].ravel(),
                np.argsort(-abs(w[:,0])*(y[:,0]<1e-9))[:10]])
    xs=draws(seed,pow2)[ids]
    mid=measure(10,xs,group);hi=measure(16,xs,group)
    assert np.isfinite(hi).all()
    corr=np.nan_to_num(hi[:,2:]-y[ids,2:])/N
    corr10=(hi[:,2:]-mid[:,2:])/N
    y[ids]=hi
    assert np.isfinite(y).all()
    w=y[:,2:]/N;m=y[:,0]
    shells=[w[(m>10.**-k)&(m<=10.**(1-k))].sum(0).tolist() for k in range(7,11)]
    return dict(group=group,seed=seed,power=pow2,quad=len(ids),nonfinite=int(mask.sum()),
             peak=np.max(abs(w),axis=0).tolist(),l1=np.sum(abs(corr),axis=0).tolist(),
             l1ext=np.sum(abs(corr10),axis=0).tolist(),shells=shells)
def run_replay(group,start,n):
    rows=[]
    with (WORK/f'wtable_{group}_{start}.jsonl').open('w') as f:
        for seed in range(start,start+n):
            t=time.monotonic()
            item=replay(group,seed)
            f.write(json.dumps(item)+'\n');f.flush()
            rows.append(np.asarray(item['shells']).sum(0))
            print(seed,item['quad'],round(time.monotonic()-t,2),np.mean(rows,0).round(3),
                  (np.std(rows,0)/max(1,len(rows)-1)**.5).round(3),flush=True)
if __name__=='__main__':run_replay(*map(int,sys.argv[1:]))
