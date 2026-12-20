"""Numerical checks for the C_F^2 T_F n_f dual projection."""
import sys, json, csv
import numpy as np
from scipy.special import roots_legendre
from v6ff import weight,probe,mc,deterministic,D,Z,T,direct,integrate_lp
from primary_local import kin, correlated
from scipy.stats import qmc

def checks():
    t,w=roots_legendre(384)
    t=t*24
    w=w*24
    ker=probe(t)*Z*(1-Z)
    norms=[abs(w@(ker*(t[:,None]-T)**k)-(k==0)).max() for k in range(6)]
    assert max(norms)<1.e-10
    assert np.max(abs(weight(np.array([0.,1.]))))==0
    rng=qmc.Sobol(8,seed=194755).random_base2(9)
    u,proj=mc.rotate_chart(rng,1.75)
    v4,v5,K,*others=kin(u,u[:,7]**2)
    prev=mc.weight
    try:
        mc.weight=weight
        a,b=mc.cross(v5[:,[0,1,4]],K,v5[:,2])
        x,y=correlated(v5[:,[0,1,4]],K,v5[:,2])
        delta=max(np.max(abs(p[:,-1]-q[:,0]/3)) for p,q in [(a,x),(b,y)])
        assert delta<1e-11
    finally:
        mc.weight=prev
    L=max(np.max(abs(integrate_lp(k,384)-integrate_lp(k,512))) for k in ('V','D3','F0','minus2X'))
    assert L<1e-8
    reference=next(csv.DictReader((D/'EEC_CF2Tnf_moments.csv').open()))
    old=np.array([float(reference[k]) for k in ['V','D3','F0','minus2X']])/3
    new=deterministic(216)[:,-1]
    assert np.max(abs(old-new))<5e-6
    print('norm errors',max(norms),'I0 event match',delta,'LP quadrature max difference',L,'deterministic I0 new-old',new-old)
    if '--long' in sys.argv:
        ctl=json.loads((D/'audit3_mc_dual.json').read_text())
        row=direct(0,ctl['seed'],ctl['rn'],ctl['hn'])
        err=row[:,-1]+2*np.array(ctl['rows'][0])[:,1,0]
        print('I0 vs shared dual seed residuals',err)
        assert np.max(abs(err))<1.e-6
    if (D/'v6ff.csv').exists():
        g=list(csv.DictReader((D/'v6ff.csv').open()))
        assert np.array_equal([float(h['obs']) for h in g[:-1]],Z)
        assert g[-1]['obs']=='I0'
        summary=json.loads((D/'audit3_summary.json').read_text())['dual']
        oldval,se=np.array([summary[k][0] for k in ('mean','se')])/3
        pull=(float(g[-1]['FFf'])-oldval)/np.hypot(se,float(g[-1]['FFf_se']))
        assert abs(pull)<5
        vals=np.array([[float(row[n]) for row in g] for n in ('FFf','FFf_se','F0check','F0check_se','Bcheck','Bcheck_se')])
        assert np.all(np.isfinite(vals))
        assert np.all(vals[1::2]>0)
        cfg=json.loads((D/'v6ff_cov.json').read_text())
        cov=np.array(cfg['covariance'])
        replicates=[json.loads(line) for tag in cfg['tags'] for line in (D/('v6ff_'+tag+'.jsonl')).read_text().splitlines()]
        assert len(replicates)==cfg['streams']==32
        assert [(d['i'],d['rn'],d['hn'],d['seed'],d['shape']) for d in replicates]==[(i,16,13,186225,-1.75) for i in range(32)]
        mcdata=np.array([row['rows'] for row in replicates])
        det=deterministic(216)
        ans=np.einsum('irk,r->ik',mcdata,[6,1,1,1]) + np.array([1,1,-64/9,1])@det
        assert np.allclose(ans.mean(0),vals[0],atol=2e-12,rtol=2e-12)
        assert np.allclose(np.cov(ans.T)/len(ans),cov,atol=1.e-10,rtol=1.e-10)
        assert np.allclose(vals[2],mcdata[:,0].mean(0)-det[2])
        assert np.allclose(vals[4],mcdata[:,2].mean(0)-cfg['onepointfive_B'])
        assert np.allclose(vals[1]**2,np.diag(cov),atol=1.e-15,rtol=2.e-12)
        print('Dual I0 pull',pull,'F0 and 1.5B max pulls',np.max(abs(vals[2::2]/vals[3::2]),axis=1))
if __name__=='__main__':checks()
