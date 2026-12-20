"""Unbiased partition replacement at the same technical cutoff, independent seeds."""
import numpy as np,json
from v5join import raw,read,R,meanerr
from v5d5_tail import load,DEST
def make():
    old=load(DEST)[:,::-1,:,:]
    j=[0,3,4,5];k=[27,9,13,17]
    def arr(tag):return np.array([r['mean'] for r in raw(tag)])[:,:2,j]
    a=arr('soft_130126_14_1_0')
    b=arr('overlap_161623_14_1_0')
    assert a.shape==(20,2,4) and b.shape==(24,2,4)
    original=old[:,:,:2].sum(2)
    gated=np.array([r['avg'] for r in raw('d5_gate')])[:,:128].reshape(42,4,32)
    gated+=np.array([r['avg'] for r in raw('d5_delta')])[:,:128].reshape(42,4,32)
    shell=np.array([r['avg'] for r in raw('d5_shell')])[:,k]
    np.testing.assert_allclose(original[:,1],shell,atol=2e-10)
    np.testing.assert_allclose(original[:,0],gated[:,0,k]-gated[:,1,k],atol=2e-10)
    rest=original-old[:,:,3]-old[:,:,4]
    base=gated[:,1,k]
    out={'columns':['I0','z.01','z.5','z.99'],'weight':'D5, 2z(1-z) and h=1; independently resample two disjoint subdomains.', 'rows':[]}
    def combine(x,y,t):
        avg=x.mean(0)+y.mean(0)+t.mean(0)
        cov=sum(np.cov(v.T)/len(v) for v in (x,y,t))
        return dict(mean=avg.tolist(),se=np.sqrt(np.diag(cov)).tolist(),cov=cov.tolist())
    for l in [0,1]:
        o=original[:,:l+1].sum(1)
        p=rest[:,:l+1].sum(1);q=a[:,:l+1].sum(1);t=b[:,:l+1].sum(1)
        est=combine(base+p,q,t)
        out['rows'].append(dict(cut=10.**(-7-l),original=[v.tolist() for v in meanerr(base+o)],
           shift=combine(p-o,q,t),bin_only=combine(rest[:,l],a[:,l],b[:,l]),estimate=est))
    m=read('joined')['moments'][0]
    r=out['rows'][1]['estimate']
    d=m['D3']+m['D4']+r['mean'][0];s=r['se'][0]
    out['check_1em8']=dict(I0_D=d,se=s,C_parameter_layer_D=120*d,stat=120*s)
    return out
if __name__=='__main__':
    t=make()
    for r in t['rows']:
        print(r['cut'],np.array(r['original'])[:,0],r['estimate']['mean'],r['estimate']['se'],r['bin_only']['mean'],r['bin_only']['se'])
    print(t['check_1em8'])
    (R/'v5strata.json').write_text(json.dumps(t,indent=1)+'\n')
