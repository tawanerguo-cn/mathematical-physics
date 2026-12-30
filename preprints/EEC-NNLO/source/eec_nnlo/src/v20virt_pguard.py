"""Full-colour checks of corners, small measured energies and tagged peaks."""
from v20virt_full import *
def apply(n,m,all_cells=False):
    p=root/'results'
    r=json.loads((p/f'v20virt_pg_{n}_{m}.json').read_text(encoding='utf8'))
    ext=library(False);quad=library(True)
    notes=[]
    out=[]
    for part in range(6):
        if not all_cells and part in (2,3,5):
            out.append(r['cells'][part])
            continue
        arr,wt=grids(.5,part,n,m,r['ex'])
        S,W=angular_data(.5,part,*arr,'hard')
        assert not r['checks'][part]['nfix']
        blocks=[]
        for i in range(n):
            for j in range(n):
                for k in range(n):
                    # Only groups close to a double face and the measured
                    # energy endpoint require an entire quadruple azimuth.
                    if (i==0 and (j==0 or k==0))or (k==0 and j==0 and part==1):
                        blocks.append((i,j,k))
        ix=tuple(np.array(blocks).T)
        a=ext(S[ix]);b=quad(S[ix])
        delta=(b-a)*(W[ix]*wt[ix])[...,None]
        assert np.isfinite(delta).all()
        corr=delta.sum(axis=(0,1))
        notes.append(dict(part=part,nodal_groups=blocks,correct=corr.tolist(),sumabs=np.sum(abs(delta),axis=(0,1)).tolist(),maxabs=np.max(abs(delta),axis=(0,1)).tolist()))
        print('rechecked',n,part,len(blocks),corr,np.max(abs(delta),axis=(0,1)),flush=True)
        out.append((np.array(r['cells'][part])+corr).tolist())
    H=np.sum(out,axis=0)-np.sum(r['ct'],axis=0)
    data=dict(scope='Full H4; see v20virt_pg table for the corresponding pre-check grid.',z=.5,n=n,m=m,colors=['FFF','FFA','FAA','FFf','FAf','Fff'],before=r['H4'],audit=notes,cells=out,ct=r['ct'],H4=H.tolist())
    (p/f'v20virt_pguard_{n}.json').write_text(json.dumps(data,indent=1,allow_nan=False)+'\n',encoding='utf8')
    print(n,H,flush=True)
    return data
if __name__=='__main__':
    for n,m in [(7,4),(9,5)]:apply(n,m)
