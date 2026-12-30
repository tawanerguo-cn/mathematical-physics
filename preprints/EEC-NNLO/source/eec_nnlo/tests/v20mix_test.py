"""Archived end-to-end normalization, pole and independent-map diagnostics."""
from v20mix import read,array,stored,np,ROOT,json
def run():
    out={}
    for z in [.25,.5,.75]:
        d=stored(z,True,legacy=True)
        assert abs(d['H3']+d['H4']+d['H5_exchange']+d['H5_3g']-stored(z,legacy=True))<1e-10
        raw=array(d['raw'])
        assert np.max(abs(raw-sum(map(array,d['raw_parts'].values()))))<1e-9
        c=d['counter']
        assert np.max(abs(array(c['sum'])-sum(array(v)for k,v in c.items()if k!='sum')))<1e-9
        s=d['stability']
        a=array(s['no_pole_control'])[:-1]
        b=array(s['no_pole_control_se'])[:-1]
        w=abs(a)/(b+1e-9)
        assert np.max(w)<6,(z,w)
        p=s['P_reference_minus_primary'][-1]
        diff=abs(p)/np.hypot(s['P_reference_se'][-1],d['scramble_se']['P'][-1])
        assert diff<5
        m=d['H5_np5b']
        external=abs(m['difference'])/np.hypot(m['scramble_se'],d['scramble_se']['combined'])
        assert external<5
        out[z]=dict(pole_over_scramble=w.tolist(),alternative_over_combined=float(diff),independent_over_combined=float(external))
    return out
if __name__=='__main__':
    out=run();print(out)
    (ROOT/'results/v20mix_test.json').write_text(json.dumps(out,indent=1,allow_nan=False)+'\n',encoding='utf8')
