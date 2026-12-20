"""Combine the resolved angular remainder with the pre-residual subtotal. No color sum."""
from pathlib import Path
import numpy as np
import json,csv,math
ROOT=Path(__file__).resolve().parents[1]
D=ROOT/'results'
def summarize(x):
    m=np.mean(x)
    s=np.std(x,ddof=1)/np.sqrt(len(x))
    if not np.isfinite([m,s]).all():raise ValueError("nonfinite sample")
    return m,s
def rows(key):
    obj=json.loads((D/('flow_prod_'+key+'.json')).read_text())
    assert len(obj['rows'])==9
    return {r['z']:r for r in obj['rows']}
def run():
    q=rows('main')
    pilot=rows('first')
    mirrors={r['z']:r for r in json.loads((D/'flow_mirror.json').read_text())['rows']}
    assert set(mirrors)=={.01,.1,.5}
    out=[]
    with (D/'EEC_CF2Tnf_decomposition.csv').open() as f:
        for item in csv.DictReader(f):
            z=float(item['z']);a=q[z];b=pilot[z]
            x=float(item['F0']);s=float(item['subtotal_before_residual'])
            assert abs(x-a['F0'])<1.e-7
            raw=np.array(a['all']['samples'])
            assert raw.shape==(24,4)
            np.testing.assert_allclose(raw[:,3],raw[:,1]+raw[:,2],rtol=1e-8,atol=1e-8)
            v=raw[:,3]+6*(raw[:,0]-x)
            m,d=summarize(v)
            t=math.hypot(d,float(item['subtotal_se']))
            c=b['cv6']
            info=dict(z=z,pre_R=s,R_cv6=m,R_cv6_se=d,CF2Tnf_estimate=s+m,mc_se=t,
                       grid_change_before_R=float(item['subtotal_grid_change']),
                       SU3_nf5_CF2Tnf=(s+m)*40/9,SU3_nf5_mc_se=t*40/9,
                       R_raw=a['all']['mean'][3],R_raw_se=a['all']['se'][3],
                       F0_MC=a['all']['mean'][0],F0_MC_se=a['all']['se'][0],F0_ref=x,
                       F0_pull=(a['all']['mean'][0]-x)/a['all']['se'][0],
                       R_pilot=c['mean'],R_pilot_se=c['se'],R_pilot_pull=(m-c['mean'])/math.hypot(d,c['se']))
            for name,sel in [('a2',np.arange(24)%2==0),('a3',np.arange(24)%2==1),('uniform',np.arange(24)%4<2),('adapted',np.arange(24)%4>=2)]:
                info[name],info[name+'_se']=summarize(v[sel])
            if z in mirrors:
                v=mirrors[z]['cv6']
                info.update(mirror_estimate=s+v['mean'],mirror_mc_se=math.hypot(v['se'],float(item['subtotal_se'])),mirror_R=v['mean'],mirror_R_se=v['se'])
            else:
                info.update(mirror_estimate=None,mirror_mc_se=None,mirror_R=None,mirror_R_se=None)
            info.update(CF2Tnf_status='numerical_unbounded_systematics',C_total_status='incomplete')
            out.append(info)
            print(z,*[round(info[n],4) for n in ('CF2Tnf_estimate','mc_se','F0_pull','R_pilot_pull')])
    assert len(out)==9
    with (D/'EEC_CF2Tnf_points.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
if __name__=='__main__':run()
