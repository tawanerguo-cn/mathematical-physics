"""Project common samples on the three accepted smooth moments, keep their correlations."""
import numpy as np
import json,csv
from audit3_lp import D,read
def run():
    out={}
    previous=list(csv.DictReader((D/'EEC_CF2Tnf_moments.csv').open()))
    for t in ['main','dual']:
        d=read('audit3_cov_'+t)
        assert d['N'][:3]==[2,3,4]
        y=np.array(d['replicates'])[:,1,:3]
        x=-6*np.diff(y,axis=1,prepend=0.)
        mu=x.mean(0)
        cov=np.cov(x.T)/len(x)
        se=np.sqrt(np.diag(cov))
        old=np.array([float(r['CF2Tnf_estimate']) for r in previous])
        err=np.array([float(r['mc_se']) for r in previous])
        pulls=(mu-old)/np.hypot(se,err)
        out[t]=dict(mean=mu.tolist(),se=se.tolist(),covariance=cov.tolist(),pull_vs_legacy=pulls.tolist())
        print(t,mu,se,'pulls',pulls)
    old,err=85.48*9/5,.07*9/5
    out['external']=dict(source='0903.4658v2 table for NF/N, n=1, C parameter. Statistics only.',
       value=old,se=err,pull_legacy=(float(previous[0]['CF2Tnf_estimate'])-old)/np.hypot(err,float(previous[0]['mc_se'])),
       pull_dual=(out['dual']['mean'][0]-old)/np.hypot(err,out['dual']['se'][0]))
    print(out['external'])
    a,b=[list(csv.DictReader((D/('audit3_endpoint_'+t+'.csv')).open())) for t in ['main','dual']]
    out['max_main_dual_pull']=max(abs(float(x['W'])-float(y['W']))/np.hypot(float(x['W_se']),float(y['W_se'])) for x,y in zip(a,b))
    print('max main/dual pull',out['max_main_dual_pull'])
    (D/'audit3_summary.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':run()
