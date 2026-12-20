"""Read the archived older FAA side-angle cubatures. No resampling or refitting."""
from v20np5fa_kernels import root,save
from v20pure import read
import numpy as np
def one(seed):
    with np.load(root/f'build/v20np5b/colors_2_{seed}.npz')as d:
        x,y,v=(d[k]for k in ('x','y','v'))
    raw=v[:,10]
    T=x[:,8]<1;U=x[:,9]<1
    weights=np.column_stack((np.ones(len(v)),-U.astype(int),-T.astype(int),T*U))
    terms=y[:,:12].reshape(-1,4,3)*weights[:,:,None]*x[:,-1,None,None]
    assert np.max(abs(terms.sum((1,2))-raw)/(1+abs(raw)))<2e-5
    g=x[:,0].astype(int)
    heavy=np.max(x[:,6:8],axis=1)>.95
    soft=np.minimum(x[:,12],1-x[:,12])<.02
    h=2*heavy+soft
    parts=[np.where(g==j,raw,0).mean()for j in range(3)]
    classes=[np.where(h==j,raw,0).mean()for j in range(4)]
    k=np.argmax(abs(v[:,0]))
    return dict(seed=seed,n=len(v),groups=parts,classes=classes,class_n=np.bincount(h,minlength=4).tolist(),
                estimate=v[:,0].mean(),raw=raw.mean(),endpoint_changes=(v[:,0]-raw).mean(),
                top=dict(idx=int(k),chart=int(g[k]),det=x[k,1:3].astype(int).tolist(),
                    variables=x[k,[6,7,8,9,12]].tolist(),four_rows=(terms[k]/len(v)).tolist(),
                    Bnew=raw[k]/len(v),B=v[k,0]/len(v)))
def run():
    out=dict(z=.75,warning='Observed conditional contributions only. The two proposals use different weights and variables.',
      classes=['none','soft detector','large unmeasured coordinate','both'],
      rule='min(a,1-a)<0.02, max(v3,v4)>0.95',
      rows=['interior','minus_u_face','minus_t_face','corner'],components=['R','minus_S','O_minus_D'])
    for tag in ('main','other'):
        A=read('v20np5b_c2_0.75_%s_10'%tag)
        V=[one(h['seed'])for h in A['replicas']]
        assert max(abs(r['estimate']-s['mean'][0])for r,s in zip(V,A['replicas']))<1e-7
        fields={k:[np.mean([v[k]for v in V],axis=0).tolist(),(np.std([v[k]for v in V],axis=0)/np.sqrt(len(V)-1)).tolist()]
                for k in ('groups','classes','estimate','raw','endpoint_changes')}
        out[tag]=dict(summary=fields,replicas=V)
        print(tag,fields,flush=True)
    save('oldtails',out)
if __name__=='__main__':run()
