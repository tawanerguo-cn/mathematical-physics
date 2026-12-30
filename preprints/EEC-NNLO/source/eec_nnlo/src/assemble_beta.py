"""CF^2 Tf nf smooth angular probes. Weight 6 z (1-z)*9*B_{8,k}(z)."""
from assemble_primary import *
def run():
    raw=read('primary_beta_GL')
    sam=np.array(read('primary_beta_mc')['samples'])
    ref=readcsv('EEC_CF2Tnf_moments')
    x=np.arange(9)/8
    weights=np.vstack([np.ones(9),x,x*(8*x-1)/7])/9
    out={}
    nu=readcsv('nsref_CF2Tnf_cut')[5:]
    assert len(nu)==9 and all(t['mode']=='beta' for t in nu)
    def inputs(g):
        r={}
        for k,label,f in [('D3','D3',1),('V','V',1),('X','minus2X',-.5),('F0','F0',1)]:
            d=np.array(g[k])
            m=np.array([float(row[label])*f for row in ref])
            d[-1]=9*m[1]-x[1:-1]@d[1:-1]
            d[0]=9*m[0]-d[1:].sum()
            r[k]=d
            print(g['n'],k,'held out',weights[2]@d-m[2],flush=True)
            assert np.allclose(weights[:2]@d,m[:2])
            assert abs(weights[2]@d-m[2])<.01
        return r
    def combine(g):
        d=inputs(g)
        R=sam[:,9:18]+6*(sam[:,:9]-d['F0'])
        y=d['D3']+d['V']-2*d['X']-10*d['F0']/9+R+sam[:,18:]
        return y,y-R+sam[:,9:18],d
    y0,u,d0=combine(raw[0])
    y,x0,d=combine(raw[1])
    assert len(y)==24
    cov=np.cov(y.T)/len(y)
    out=dict(weight='6 z(1-z)*9*binomial(8,k)*z^k*(1-z)^(8-k), k=0..8, CF^2 TF nf removed',
        covariance=cov.tolist(),inputs={k:v.tolist() for k,v in d.items()},replicates=y.tolist())
    rows=[]
    for k in range(9):
        r=dict(k=k,CF2Tnf_probe=y[:,k].mean(),mc_se=np.sqrt(cov[k,k]),raw=x0[:,k].mean(),
          raw_se=x0[:,k].std(ddof=1)/np.sqrt(len(y)),grid_change=abs((y-y0)[:,k].mean()))
        for j in (6,7):
            a=float(nu[k][f'cut{j}_total']);err=float(nu[k][f'cut{j}_err'])
            r.update({f'ref_cut{j}':a,f'ref_cut{j}_se':err,f'pull{j}':(r['CF2Tnf_probe']-a)/np.hypot(err,r['mc_se'])})
        rows.append(r)
        print(k,r['CF2Tnf_probe'],r['mc_se'],r['pull6'],r['pull7'])
    out['moment_means']=(weights@y.mean(0)).tolist()
    out['moment_se']=np.sqrt(np.diag(weights@cov@weights.T)).tolist()
    print('moments',out['moment_means'],out['moment_se'])
    (OUT/'primary_beta_cov.json').write_text(json.dumps(out,indent=2)+'\n')
    save('EEC_CF2Tnf_probes',rows)
if __name__=='__main__':run()
