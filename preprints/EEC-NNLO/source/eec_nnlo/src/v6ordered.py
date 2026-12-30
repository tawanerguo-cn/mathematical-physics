"""Apply the ordered real overlap to the actual signed measurements and their mirror difference."""
import numpy as np,math,json
from v6join import get,put,base,zs
from scipy.special import roots_hermitenorm
def run():
    lo,hi=1e-8,1e-7
    area=lambda x:math.sqrt(x)*math.log(1/x)**2
    nodes,w=roots_hermitenorm(40)
    rows=[]
    for t in get('v5d5_shell'):
        if not t['h'] and t['k']!='0':continue
        assert float(t['cut'])==lo
        if t['h']:
            z=float(t['z']);h=float(t['h']);q=h*h/8
            ratio=math.exp(q)*(1-q+q*q/2)
            check=w@(np.exp(nodes*h/2)*(nodes**4-10*nodes**2+15)/8)/math.sqrt(2*math.pi)
            assert abs(check-ratio)<1e-13
            factor=ratio/(z*(1-z))**1.5
        else:
            z='I0';h='';factor=2*math.pi
        a=-5*math.pi**2/256*factor
        rows.append(dict(obs=z,h=h,ordered_coeff=a,leading_shell=a*(area(hi)-area(lo)),
                         all_regions_shell=float(t['delta_1em7']),all_regions_se=float(t['SE_delta_1em7'])))
    put('v6ordered',rows)
    inp=[json.loads(k) for k in (base/'data/v5d5_shell.jsonl').read_text().splitlines()]
    print('rows',len(rows),'replicas',len(inp))
    d=np.array([r['avg'] for r in inp])[:,9:18]
    r=[x for x in rows if x['h']==1]
    np.testing.assert_allclose(d.mean(0),[x['all_regions_shell'] for x in r])
    a=(d-d[:,::-1])/2
    out=[dict(z=z,odd_shell=a[:,i].mean(),SE=a[:,i].std(ddof=1)/len(d)**.5,ordered_odd=0.) for i,z in enumerate(zs[:4])]
    put('v6odd',out)
    print(out)
if __name__=='__main__':run()
