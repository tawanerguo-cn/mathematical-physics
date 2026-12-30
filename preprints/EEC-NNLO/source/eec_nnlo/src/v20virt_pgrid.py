"""Full six-colour fixed-angle quadrature. One 80-bit pass, 128-bit outlier checks."""
from v20virt_full import *
def scan(z,n,m,ex=(1,1,1),cut=.04,engine=None,parts=range(6)):
    from v20virt_gpl import evaluate
    ext=library(False) if engine is None else engine
    quad=library(True)
    ans=[];stats=[]
    for part in parts:
        tic=time.perf_counter()
        arr,wt=grids(z,part,n,m,ex)
        S,W,ct=full_box(z,part,*arr)
        r=ext(S)
        H=wt[...,None]*(r*W[...,None]+ct)
        vals=np.sum(H,axis=-2)
        ref=np.sum(vals,axis=(0,1,2))
        top=np.max(abs(vals),axis=-1)
        peak=np.unravel_index(np.nanargmax(top),top.shape)
        bad=(~np.isfinite(top))|(top>max(0.01,cut*1000*(10/n)**3))
        nb=int(bad.sum())
        if nb:
            if nb>150:raise RuntimeError((part,nb))
            H[bad]=wt[bad][...,None]*(quad(S[bad])*W[bad][...,None]+ct[bad])
        vals=np.sum(H,axis=-2)
        new=np.sum(vals,axis=(0,1,2))
        print(part,'time',round(time.perf_counter()-tic,1),'peak',np.round(top[peak],3),list(map(int,peak)),nb,'final',new,flush=True)
        assert np.isfinite(new).all()
        ans.append(new)
        stats.append(dict(peak=float(top[peak]),index=list(map(int,peak)),nfix=nb,correction=[float(v)if np.isfinite(v)else None for v in new-ref]))
    ct=evaluate(z)
    final=np.sum(ans,axis=0)-np.sum(ct,axis=0)
    print(n,m,final,flush=True)
    return dict(z=z,n=n,m=m,ex=ex,cells=np.array(ans).tolist(),checks=stats,ct=ct.tolist(),H4=final.tolist())
def output(n,m,ex,engine=None,label='pg'):
    v=scan(.5,n,m,ex,engine=engine)
    (root/f'results/v20virt_{label}_{n}_{m}.json').write_text(json.dumps(v,indent=1,allow_nan=False)+'\n',encoding='utf8')
    return v
if __name__=='__main__':
    for n,m in [(7,4),(9,5)]:
        output(n,m,(1.12,1.03,1.5))
